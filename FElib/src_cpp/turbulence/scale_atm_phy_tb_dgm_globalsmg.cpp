#include "scale_atm_phy_tb_dgm_globalsmg.hpp"

#include <cmath>
#include <cstddef>

#include "utility/device.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace turbulence {

namespace {

using utility::DeviceView;

Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }

//! The components of the fluxes: f[v][d] is the component d of variable v (/ density for RHOT).
struct Flux {
    const Real* f[kTbTendNum1][3];
    //! The component of the flux of variable v along (nx, ny, nz) at node i (a member function, because nvc++
    //! compiles lambdas with reference captures in the kernels incorrectly).
    Real Normal(std::size_t v, std::size_t i, Real nx, Real ny, Real nz) const
    {
        return f[v][0][i] * nx + f[v][1][i] * ny + f[v][2][i] * nz;
    }
};

}  // namespace

AtmPhyTbDgmGlobalSmg::AtmPhyTbDgmGlobalSmg(const mesh::MeshCubedSphereDom3D& mesh, const TbSmgParams& params)
    : mesh_(&mesh), params_(params)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lc = mesh.LocalMesh(n);
        lambda_.push_back(CalcLambda(lc, params.Cs, params.filter_fac));

        const auto pos = lc.LcMesh2D()->pos_en();
        const std::size_t np = pos.extent(0), ne = pos.extent(1);
        utility::DualArray<Real> xy(np * 2 * ne);
        const auto v = xy.HostView<3>(np, std::size_t{2}, ne);
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t d = 0; d < 2; ++d) {
                for (std::size_t p = 0; p < np; ++p) v(p, d, ke) = std::tan(pos(p, ke, d));
            }
        }
        xy.UpdateDevice();
        xy_.push_back(std::move(xy));
    }
}

void AtmPhyTbDgmGlobalSmg::CalStressFlux(const AtmPhyTbDgmCommon&, int n, TbVars& tb, const TbInput& in) const
{
    struct Ptrs {
        Real *aux[kTbAuxNum], *diag[kTbDiagNum];
    } v;
    for (std::size_t i = 0; i < kTbAuxNum; ++i) v.aux[i] = Val(*tb.aux[i], n);
    for (std::size_t i = 0; i < kTbDiagNum; ++i) v.diag[i] = Val(*tb.diag[i], n);
    const auto& lc = mesh_->LocalMesh(n);
    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();
    const std::size_t np = static_cast<std::size_t>(e.Np), ne = m.Ne;
    const auto xy = xy_[static_cast<std::size_t>(n)].DeviceView<3>(m.GIJ.extent(0), std::size_t{2}, m.GIJ.extent(1));
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    const Real *const momx = Val(in.prg.MOMX, n), *const momy = Val(in.prg.MOMY, n), *const momz = Val(in.prg.MOMZ, n);
    const Real* const ptv = Val(in.PT, n);
    const SmgEddyCoef coef(params_, lambda_[static_cast<std::size_t>(n)].DeviceView().data(), ptv);

    utility::ParallelFor(np, ne, [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const std::size_t h = static_cast<std::size_t>(e.IndexH2Dto3D(p));
        const std::size_t ke2D = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const Real G11 = m.GIJ(h, ke2D, 0, 0), G12 = m.GIJ(h, ke2D, 0, 1), G22 = m.GIJ(h, ke2D, 1, 1);
        const Real g11 = m.G_ij(h, ke2D, 0, 0), g12 = m.G_ij(h, ke2D, 1, 0), g22 = m.G_ij(h, ke2D, 1, 1);
        const Real X = xy(h, 0, ke2D), Y = xy(h, 1, ke2D), X2p1 = 1.0 + X * X, Y2p1 = 1.0 + Y * Y;
        const Real rdel2 = 1.0 / (1.0 + X * X + Y * Y);

        const Real dens = dens_hyd[i] + ddens[i], r = 1.0 / dens;
        const Real rx = v.diag[0][i], ry = v.diag[1][i], rz = v.diag[2][i];
        const Real mx = momx[i], my = momy[i], mz = momz[i];
        const Real u = mx * r, vv = my * r, w = mz * r, pt = ptv[i];

        // the covariant derivatives: a1 = D_1 a and a2 = D_2 a, with the Christoffel symbols
        const Real u1 = (v.aux[kT11][i] - u * rx + rdel2 * Y * (2.0 * X * Y * mx - Y2p1 * my)) * r;
        const Real u2 = (v.aux[kT12][i] - u * ry - rdel2 * Y * Y2p1 * mx) * r;
        const Real u3 = (v.aux[kT13][i] - u * rz) * r;
        const Real v1 = (v.aux[kT21][i] - vv * rx - rdel2 * X * X2p1 * my) * r;
        const Real v2 = (v.aux[kT22][i] - vv * ry + rdel2 * X * (2.0 * X * Y * my - X2p1 * mx)) * r;
        const Real v3 = (v.aux[kT23][i] - vv * rz) * r;
        const Real w1 = (v.aux[kT31][i] - w * rx) * r;
        const Real w2 = (v.aux[kT32][i] - w * ry) * r;
        const Real w3 = (v.aux[kT33][i] - w * rz) * r;
        const Real pt1 = (v.aux[kDF1][i] - pt * rx) * r;
        const Real pt2 = (v.aux[kDF2][i] - pt * ry) * r;
        const Real pt3 = (v.aux[kDF3][i] - pt * rz) * r;

        // the strain rate tensor (contravariant)
        const Real S11 = G11 * u1 + G12 * u2, S22 = G12 * v1 + G22 * v2, S33 = w3;
        const Real S12 = 0.5 * (G11 * v1 + G12 * v2 + G12 * u1 + G22 * u2);
        const Real S23 = 0.5 * (G12 * w1 + G22 * w2 + v3), S31 = 0.5 * (G11 * w1 + G12 * w2 + u3);
        // 2 S^ij S_ij, with the mixed components P^i_j of the horizontal part
        const Real P11 = S11 * g11 + S12 * g12, P12 = S11 * g12 + S12 * g22;
        const Real P21 = S12 * g11 + S22 * g12, P22 = S12 * g12 + S22 * g22;
        const Real S2 = 2.0 * (P11 * P11 + 2.0 * P12 * P21 + P22 * P22 + S33 * S33) +
                        4.0 * (g11 * S31 * S31 + 2.0 * g12 * S31 * S23 + g22 * S23 * S23);
        const EddyCoef c = coef(i, S2, pt3);
        v.diag[kTKE][i] = c.TKE;
        v.diag[kNu][i] = c.Nu;
        v.diag[kKh][i] = c.Kh;

        // the isotropic part is q G^ij
        const Real cf = 2.0 * c.Nu, q = cf * (u1 + v2 + w3) * (1.0 / 3.0) + c.tke_stress;
        const Real t12 = dens * (cf * S12 - q * G12), t23 = dens * cf * S23, t31 = dens * cf * S31;
        v.aux[kT11][i] = dens * (cf * S11 - q * G11);
        v.aux[kT12][i] = t12;
        v.aux[kT13][i] = t31;
        v.aux[kT21][i] = t12;
        v.aux[kT22][i] = dens * (cf * S22 - q * G22);
        v.aux[kT23][i] = t23;
        v.aux[kT31][i] = t31;
        v.aux[kT32][i] = t23;
        v.aux[kT33][i] = dens * (cf * S33 - q);
        v.aux[kDF1][i] = c.Kh * (G11 * pt1 + G12 * pt2);
        v.aux[kDF2][i] = c.Kh * (G12 * pt1 + G22 * pt2);
        v.aux[kDF3][i] = c.Kh * pt3;
    });
    utility::Fence();
}

template <typename ElemOp>
void AtmPhyTbDgmGlobalSmg::CalTend(AtmPhyTbDgmCommon& common, const ElemOp& op, int n,
                                   const std::array<MeshField3D*, kTbTendNum1>& tend, const TbVars& tb,
                                   const TbInput& in) const
{
    const auto& lc = mesh_->LocalMesh(n);
    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    const Real* const gsqrt = m.Gsqrt.data();
    Flux t;
    constexpr int kID[kTbTendNum1][3] = {
        {kT11, kT12, kT13}, {kT21, kT22, kT23}, {kT31, kT32, kT33}, {kDF1, kDF2, kDF3}};
    for (std::size_t v = 0; v < kTbTendNum1; ++v) {
        for (std::size_t d = 0; d < 3; ++d) t.f[v][d] = Val(*tb.aux[static_cast<std::size_t>(kID[v][d])], n);
    }
    const auto del = common.FaceWork(nfptot, kTbTendNum1, ne);
    const auto inner = common.Inner(n);
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        // (fP - fM) / 2 or, at a wall, -fM, except for MOMZ
        const Real b = 0.5 * inner(fp, ke), Fscale = m.Fscale(fp, ke);
        const Real cP = Fscale * gsqrt[iP], cM = Fscale * gsqrt[iM], wP = b * cP, wM = (1.0 - b) * cM;
        const Real densP = ddens[iP] + dens_hyd[iP], densM = ddens[iM] + dens_hyd[iM];
        del(fp, kMOMX_t, ke) = wP * t.Normal(kMOMX_t, iP, nx, ny, nz) - wM * t.Normal(kMOMX_t, iM, nx, ny, nz);
        del(fp, kMOMY_t, ke) = wP * t.Normal(kMOMY_t, iP, nx, ny, nz) - wM * t.Normal(kMOMY_t, iM, nx, ny, nz);
        del(fp, kMOMZ_t, ke) = 0.5 * (cP * t.Normal(kMOMZ_t, iP, nx, ny, nz) - cM * t.Normal(kMOMZ_t, iM, nx, ny, nz));
        del(fp, kRHOT_t, ke) = wP * densP * t.Normal(kRHOT_t, iP, nx, ny, nz) -
                               wM * densM * t.Normal(kRHOT_t, iM, nx, ny, nz);
    });
    Real *const mx = Val(*tend[kMOMX_t], n), *const my = Val(*tend[kMOMY_t], n);
    Real *const mz = Val(*tend[kMOMZ_t], n), *const rt = Val(*tend[kRHOT_t], n);
    const auto xy = xy_[static_cast<std::size_t>(n)].DeviceView<3>(m.GIJ.extent(0), std::size_t{2}, m.GIJ.extent(1));
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][kTbTendNum1]) {
        const std::size_t i = nd.n + np * nd.ke;
        const Real g = gsqrt[i], gdens = g * (dens_hyd[i] + ddens[i]);
        for (int d = 0; d < 3; ++d) {
            F[d][kMOMX_t] = g * t.f[kMOMX_t][d][i];
            F[d][kMOMY_t] = g * t.f[kMOMY_t][d][i];
            F[d][kMOMZ_t] = g * t.f[kMOMZ_t][d][i];
            F[d][kRHOT_t] = gdens * t.f[kRHOT_t][d][i];
        }
    };
    const auto out = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[kTbTendNum1]) {
        const std::size_t i = nd.n + np * nd.ke;
        const std::size_t h = static_cast<std::size_t>(e.IndexH2Dto3D(nd.n));
        const std::size_t ke2D = static_cast<std::size_t>(m.EMap3Dto2D(nd.ke));
        const Real X = xy(h, 0, ke2D), Y = xy(h, 1, ke2D);
        const Real c = 2.0 / (1.0 + X * X + Y * Y);
        const Real T11 = t.f[0][0][i], T12 = t.f[0][1][i], T22 = t.f[1][1][i];
        mx[i] = div[kMOMX_t] + c * Y * (X * Y * T11 - (1.0 + Y * Y) * T12);
        my[i] = div[kMOMY_t] + c * X * (X * Y * T22 - (1.0 + X * X) * T12);
        mz[i] = div[kMOMZ_t];
        rt[i] = div[kRHOT_t];
    };
    element::FusedDiv<kTbTendNum1>(o, ne, flux, del, common.Metric(n), out, common.NodeWork(np, kTbTendNum1, ne));
}

void AtmPhyTbDgmGlobalSmg::RaiseIndex(int n, const std::array<MeshField3D*, 3>& DFQ) const
{
    const auto& lc = mesh_->LocalMesh(n);
    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();
    const std::size_t np = static_cast<std::size_t>(e.Np);
    Real *const fx = Val(*DFQ[0], n), *const fy = Val(*DFQ[1], n);
    utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const std::size_t h = static_cast<std::size_t>(e.IndexH2Dto3D(p));
        const std::size_t ke2D = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const Real a = fx[i], b = fy[i], G12 = m.GIJ(h, ke2D, 0, 1);
        fx[i] = m.GIJ(h, ke2D, 0, 0) * a + G12 * b;
        fy[i] = G12 * a + m.GIJ(h, ke2D, 1, 1) * b;
    });
}

template <typename ElemOp>
void AtmPhyTbDgmGlobalSmg::CalTendQtrc(AtmPhyTbDgmCommon& common, const ElemOp& op, int n, MeshField3D& RHOQ_t,
                                       const std::array<MeshField3D*, 3>& DFQ, const TbInput& in) const
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    const Real *const fx = Val(*DFQ[0], n), *const fy = Val(*DFQ[1], n), *const fz = Val(*DFQ[2], n);
    const Real* const gsqrt = m.Gsqrt.data();
    const auto del = common.FaceWork(nfptot, 1, ne);
    const auto inner = common.Inner(n);
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real fM = gsqrt[iM] * (ddens[iM] + dens_hyd[iM]) * (fx[iM] * nx + fy[iM] * ny + fz[iM] * nz);
        const Real fP = gsqrt[iP] * (ddens[iP] + dens_hyd[iP]) * (fx[iP] * nx + fy[iP] * ny + fz[iP] * nz);
        // (fP - fM) / 2 or, at a wall, -fM
        const Real b = 0.5 * inner(fp, ke);
        del(fp, 0, ke) = m.Fscale(fp, ke) * (b * fP - (1.0 - b) * fM);
    });
    Real* const rq = Val(RHOQ_t, n);
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][1]) {
        const std::size_t i = nd.n + np * nd.ke;
        const Real gdens = gsqrt[i] * (dens_hyd[i] + ddens[i]);
        F[0][0] = gdens * fx[i];
        F[1][0] = gdens * fy[i];
        F[2][0] = gdens * fz[i];
    };
    const auto out = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[1]) {
        rq[nd.n + np * nd.ke] = div[0];
    };
    element::FusedDiv<1>(o, ne, flux, del, common.Metric(n), out, common.NodeWork(np, 1, ne));
}

#define FELIB_TB_INSTANTIATE(OP)                                                                                    \
    template void AtmPhyTbDgmGlobalSmg::CalTend<OP>(AtmPhyTbDgmCommon&, const OP&, int,                             \
                                                    const std::array<MeshField3D*, kTbTendNum1>&, const TbVars&,    \
                                                    const TbInput&) const;                                          \
    template void AtmPhyTbDgmGlobalSmg::CalTendQtrc<OP>(AtmPhyTbDgmCommon&, const OP&, int, MeshField3D&,           \
                                                        const std::array<MeshField3D*, 3>&, const TbInput&) const;
FELIB_TB_INSTANTIATE(element::ElementOperationTensorProd3D)
FELIB_TB_INSTANTIATE(element::ElementOperationGeneral)
#undef FELIB_TB_INSTANTIATE

}  // namespace turbulence
}  // namespace FElib
