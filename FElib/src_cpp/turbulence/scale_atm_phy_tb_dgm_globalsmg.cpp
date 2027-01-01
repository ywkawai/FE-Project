#include "scale_atm_phy_tb_dgm_globalsmg.hpp"

#include <cmath>
#include <cstddef>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_kernel.hpp"
#include "utility/device.hpp"
#include "utility/simd_math.hpp"

// GCC does not inline the long kernel of the face terms in CalTend by itself, and then does not vectorize it.
#if defined(__GNUC__) && !defined(__NVCOMPILER)
#define FELIB_TB_INLINE_KERNEL __attribute__((always_inline))
#else
#define FELIB_TB_INLINE_KERNEL
#endif

namespace FElib {
namespace turbulence {

using namespace kernel;
using fluid_dyn_solver::nonhydro3d::GetDivMetric;
using std::size_t;

namespace {

//! The horizontal part of the metric tensor: G^ij or G_ij.
struct HorizMetric {
    Real x11, x12, x22;
};

//! The contravariant components of a vector from the covariant ones, with G^ij. G^33 is 1.
inline Vec3 RaiseIndexOf(HorizMetric GIJ, Vec3 v)
{
    return {GIJ.x11 * v.x1 + GIJ.x12 * v.x2, GIJ.x12 * v.x1 + GIJ.x22 * v.x2, v.x3};
}

//! The position of a node on the panel, X = tan(alpha) and Y = tan(beta).
struct PanelPos {
    Real X, Y;
};

//! The arrays of the horizontal coordinates and metrics.
struct HorizGeometry {
    utility::DeviceView<const int, 1> IndexH2Dto3D, EMap3Dto2D;
    utility::DeviceView<const Real, 3> XY;
    utility::DeviceView<const Real, 4> GIJ, G_ij;

    PanelPos GetPos(size_t p2D, size_t ke2D) const { return {XY(p2D, ke2D, 0), XY(p2D, ke2D, 1)}; }
    HorizMetric GetGIJ(size_t p2D, size_t ke2D) const
    {
        return {GIJ(p2D, ke2D, 0, 0), GIJ(p2D, ke2D, 0, 1), GIJ(p2D, ke2D, 1, 1)};
    }
    HorizMetric GetG_ij(size_t p2D, size_t ke2D) const
    {
        return {G_ij(p2D, ke2D, 0, 0), G_ij(p2D, ke2D, 1, 0), G_ij(p2D, ke2D, 1, 1)};
    }
};

//! The terms of the Christoffel symbols in the covariant derivatives of the horizontal momentum, u^r Gam^i_jr.
struct ChristoffelTerms {
    Real DuDx1, DuDx2, DvDx1, DvDx2;
};
inline ChristoffelTerms CalcChristoffelTerms(PanelPos pos, Real MOMX, Real MOMY)
{
    const Real X = pos.X, Y = pos.Y;
    const Real Rdel2 = 1.0 / (1.0 + X * X + Y * Y);
    const Real OnePlusX2 = 1.0 + X * X, OnePlusY2 = 1.0 + Y * Y;
    ChristoffelTerms c;
    c.DuDx1 = Rdel2 * Y * (2.0 * X * Y * MOMX - OnePlusY2 * MOMY);
    c.DuDx2 = -(Rdel2 * Y * OnePlusY2 * MOMX);
    c.DvDx1 = -(Rdel2 * X * OnePlusX2 * MOMY);
    c.DvDx2 = Rdel2 * X * (2.0 * X * Y * MOMY - OnePlusX2 * MOMX);
    return c;
}

//! The covariant derivative D_j u^i = (d(rho u^i)/dx_j - u^i drho/dx_j + (the Christoffel term for j)) / rho; the
//! term for j = 3 is zero.
inline Vec3 CalcCovariantGrad(Vec3 DrhouDxi, Real u, Vec3 DdensDxi, Real christoffel1, Real christoffel2, Real RDENS)
{
    return {(DrhouDxi.x1 - u * DdensDxi.x1 + christoffel1) * RDENS,
            (DrhouDxi.x2 - u * DdensDxi.x2 + christoffel2) * RDENS, (DrhouDxi.x3 - u * DdensDxi.x3) * RDENS};
}

//! 2 S^ij S_ij, with the mixed components of the horizontal part, S^i_j = S^im G_mj.
inline Real CalcS2(SymTensor S, HorizMetric G_ij)
{
    const Real S1_1 = S.x11 * G_ij.x11 + S.x12 * G_ij.x12, S1_2 = S.x11 * G_ij.x12 + S.x12 * G_ij.x22;
    const Real S2_1 = S.x12 * G_ij.x11 + S.x22 * G_ij.x12, S2_2 = S.x12 * G_ij.x12 + S.x22 * G_ij.x22;
    return 2.0 * (S1_1 * S1_1 + 2.0 * S1_2 * S2_1 + S2_2 * S2_2 + S.x33 * S.x33) +
           4.0 * (G_ij.x11 * S.x31 * S.x31 + 2.0 * G_ij.x12 * S.x31 * S.x23 + G_ij.x22 * S.x23 * S.x23);
}

//! The stress tensor T^ij = rho (2 Nu (S^ij - G^ij Div / 3) - 2/3 TKE G^ij).
inline SymTensor CalcGlobalStress(SymTensor S, HorizMetric GIJ, Real Div, EddyCoef c, Real DENS)
{
    const Real coef = 2.0 * c.Nu;
    const Real isotropic = coef * Div * (1.0 / 3.0) + c.TKEMulTwoOvThree;
    SymTensor T;
    T.x11 = DENS * (coef * S.x11 - isotropic * GIJ.x11);
    T.x12 = DENS * (coef * S.x12 - isotropic * GIJ.x12);
    T.x22 = DENS * (coef * S.x22 - isotropic * GIJ.x22);
    T.x23 = DENS * coef * S.x23;
    T.x31 = DENS * coef * S.x31;
    T.x33 = DENS * (coef * S.x33 - isotropic);
    return T;
}

HorizGeometry GetHorizGeometry(const mesh::LocalMesh3D& lmesh, const utility::DualArray<Real>& XY)
{
    const auto m = lmesh.DeviceData();
    return {lmesh.RefElem3D().DeviceData().IndexH2Dto3D, m.EMap3Dto2D,
            XY.DeviceView<3>(m.GIJ.extent(0), m.GIJ.extent(1), 2), m.GIJ, m.G_ij};
}

}  // namespace

AtmPhyTbDgmGlobalSmg::AtmPhyTbDgmGlobalSmg(const mesh::MeshCubedSphereDom3D& mesh, const TbSmgParams& params)
    : mesh_(&mesh), params_(params)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lmesh = mesh.LocalMesh(n);
        lambda_.push_back(CalcLambda(lmesh, params.Cs, params.filter_fac));

        const auto pos_en = lmesh.LcMesh2D()->pos_en();
        const size_t Np2D = pos_en.extent(0), Ne2D = pos_en.extent(1);
        utility::DualArray<Real> XY(Np2D * Ne2D * 2);
        const auto XY_host = XY.HostView<3>(Np2D, Ne2D, 2);
        for (size_t d = 0; d < 2; ++d) {
            for (size_t ke2D = 0; ke2D < Ne2D; ++ke2D) {
                for (size_t p = 0; p < Np2D; ++p) XY_host(p, ke2D, d) = std::tan(pos_en(p, ke2D, d));
            }
        }
        XY.UpdateDevice();
        XY_.push_back(std::move(XY));
    }
}

void AtmPhyTbDgmGlobalSmg::CalStressFlux(int n, TbVars& tb, const TbInput& in) const
{
    const mesh::LocalMesh3D& lmesh = mesh_->LocalMesh(n);
    const size_t Np = lmesh.RefElem3D().Np();
    const AtmosViews atm = GetAtmosViews(in, n);
    const TbViews v = GetTbViews(tb, n);
    const HorizGeometry geom = GetHorizGeometry(lmesh, XY_[n]);
    const SmgEddyCoef calc_coef(params_, lambda_[n].DeviceData(), atm.PT);

    utility::ParallelFor(Np, lmesh.Ne(), [=](size_t p, size_t ke) {
        const size_t i = p + Np * ke;
        const size_t p2D = geom.IndexH2Dto3D(p), ke2D = geom.EMap3Dto2D(ke);
        const HorizMetric GIJ = geom.GetGIJ(p2D, ke2D), G_ij = geom.GetG_ij(p2D, ke2D);

        // The covariant derivatives, whose index is raised below
        const Real DENS = atm.DENS(i), RDENS = 1.0 / DENS;
        const Real MOMX = atm.MOMX[i], MOMY = atm.MOMY[i], MOMZ = atm.MOMZ[i];
        const Vec3 DdensDxi = v.GetGradDens(i);
        const ChristoffelTerms gam = CalcChristoffelTerms(geom.GetPos(p2D, ke2D), MOMX, MOMY);
        const Vec3 DuDxi = CalcCovariantGrad(v.T1.Get(i), MOMX * RDENS, DdensDxi, gam.DuDx1, gam.DuDx2, RDENS);
        const Vec3 DvDxi = CalcCovariantGrad(v.T2.Get(i), MOMY * RDENS, DdensDxi, gam.DvDx1, gam.DvDx2, RDENS);
        const Vec3 DwDxi = CalcGradQ(v.T3.Get(i), MOMZ * RDENS, DdensDxi, RDENS);
        const Vec3 DptDxi = CalcGradQ(v.DF.Get(i), atm.PT[i], DdensDxi, RDENS);

        const SymTensor S =
            CalcStrain(RaiseIndexOf(GIJ, DuDxi), RaiseIndexOf(GIJ, DvDxi), RaiseIndexOf(GIJ, DwDxi));
        const EddyCoef coef = calc_coef(i, CalcS2(S, G_ij), DptDxi.x3);

        v.SetCoef(i, coef);
        v.SetStress(i, CalcGlobalStress(S, GIJ, DuDxi.x1 + DvDxi.x2 + DwDxi.x3, coef, DENS));
        const Vec3 grad_pt = RaiseIndexOf(GIJ, DptDxi);
        v.DF.Set(i, {coef.Kh * grad_pt.x1, coef.Kh * grad_pt.x2, coef.Kh * grad_pt.x3});
    });
    utility::Fence();
}

template <typename ElemOp>
void AtmPhyTbDgmGlobalSmg::CalTend(AtmPhyTbDgmCommon& common, const ElemOp& op, int n, const TendFields& tend,
                                   const TbVars& tb, const TbInput& in) const
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const auto elem_op = op.DeviceOp();
    const size_t Np = elem_op.Np(), NfpTot = elem_op.NfpTot(), Ne = lmesh.Ne;
    if (Ne == 0) return;
    const Density DENS = GetDensity(in, n);
    const TendFluxViews f = GetTendFluxViews(tb, n);
    const Real* const Gsqrt = lmesh.Gsqrt.data();

    const auto del_flux = common.DelFluxWork(n, kTbTendNum1);
    const auto is_bound = common.IsBound(n);
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) FELIB_TB_INLINE_KERNEL {
        const size_t iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Vec3 nvec{lmesh.normal_fn(fp, ke, 0), lmesh.normal_fn(fp, ke, 1), lmesh.normal_fn(fp, ke, 2)};
        const Real facM = lmesh.Fscale(fp, ke) * Gsqrt[iM], facP = lmesh.Fscale(fp, ke) * Gsqrt[iP];
        const Real wall = is_bound(fp, ke);
        for (int v : {kMOMX_t, kMOMY_t}) {
            del_flux(fp, v, ke) = CalcDelFlux(facM * f.Normal(v, iM, nvec), facP * f.Normal(v, iP, nvec), wall);
        }
        del_flux(fp, kMOMZ_t, ke) = 0.5 * (facP * f.Normal(kMOMZ_t, iP, nvec) - facM * f.Normal(kMOMZ_t, iM, nvec));
        del_flux(fp, kRHOT_t, ke) = CalcDelFlux(facM * DENS(iM) * f.Normal(kRHOT_t, iM, nvec),
                                                facP * DENS(iP) * f.Normal(kRHOT_t, iP, nvec), wall);
    });

    const auto get_flux = [=](const auto&, const element::NodeIndex& node, Real(&flux)[3][kTbTendNum1]) {
        const size_t i = node.n + Np * node.ke;
        const Real G = Gsqrt[i], GsqrtDENS = G * DENS(i);
        for (int d = 0; d < 3; ++d) {
            flux[d][kMOMX_t] = G * f.flux[kMOMX_t][d][i];
            flux[d][kMOMY_t] = G * f.flux[kMOMY_t][d][i];
            flux[d][kMOMZ_t] = G * f.flux[kMOMZ_t][d][i];
            flux[d][kRHOT_t] = GsqrtDENS * f.flux[kRHOT_t][d][i];
        }
    };
    Real *const MOMX_t = Val(*tend[kMOMX_t], n), *const MOMY_t = Val(*tend[kMOMY_t], n);
    Real *const MOMZ_t = Val(*tend[kMOMZ_t], n), *const RHOT_t = Val(*tend[kRHOT_t], n);
    const HorizGeometry geom = GetHorizGeometry(mesh_->LocalMesh(n), XY_[n]);
    const auto set_tend = [=](const auto&, const element::NodeIndex& node, const Real(&div)[kTbTendNum1]) {
        const size_t i = node.n + Np * node.ke;
        const PanelPos pos = geom.GetPos(geom.IndexH2Dto3D(node.n), geom.EMap3Dto2D(node.ke));
        const Real X = pos.X, Y = pos.Y;
        const Real TwoRdel2 = 2.0 / (1.0 + X * X + Y * Y);
        const Real T11 = f.flux[kMOMX_t][0][i], T12 = f.flux[kMOMX_t][1][i], T22 = f.flux[kMOMY_t][1][i];
        // the terms of the Christoffel symbols
        MOMX_t[i] = div[kMOMX_t] + TwoRdel2 * Y * (X * Y * T11 - (1.0 + Y * Y) * T12);
        MOMY_t[i] = div[kMOMY_t] + TwoRdel2 * X * (X * Y * T22 - (1.0 + X * X) * T12);
        MOMZ_t[i] = div[kMOMZ_t];
        RHOT_t[i] = div[kRHOT_t];
    };
    element::FusedDiv<kTbTendNum1>(elem_op, Ne, get_flux, del_flux, GetDivMetric(lmesh), set_tend,
                                   common.FusedDivWork(n, kTbTendNum1));
}

void AtmPhyTbDgmGlobalSmg::RaiseIndex(int n, const Vec3Fields& DFQ) const
{
    const mesh::LocalMesh3D& lmesh = mesh_->LocalMesh(n);
    const size_t Np = lmesh.RefElem3D().Np();
    const Vec3Views dfq = GetVec3Views(DFQ, n);
    const HorizGeometry geom = GetHorizGeometry(lmesh, XY_[n]);
    utility::ParallelFor(Np, lmesh.Ne(), [=](size_t p, size_t ke) {
        const size_t i = p + Np * ke;
        const HorizMetric GIJ = geom.GetGIJ(geom.IndexH2Dto3D(p), geom.EMap3Dto2D(ke));
        dfq.Set(i, RaiseIndexOf(GIJ, dfq.Get(i)));
    });
}

template <typename ElemOp>
void AtmPhyTbDgmGlobalSmg::CalTendQtrc(AtmPhyTbDgmCommon& common, const ElemOp& op, int n, MeshField3D& RHOQ_t,
                                       const Vec3Fields& DFQ, const TbInput& in) const
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const auto elem_op = op.DeviceOp();
    const size_t Np = elem_op.Np(), NfpTot = elem_op.NfpTot(), Ne = lmesh.Ne;
    if (Ne == 0) return;
    const Density DENS = GetDensity(in, n);
    const Vec3Views dfq = GetVec3Views(DFQ, n);
    const Real* const Gsqrt = lmesh.Gsqrt.data();

    const auto del_flux = common.DelFluxWork(n, 1);
    const auto is_bound = common.IsBound(n);
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) {
        const size_t iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Vec3 nvec{lmesh.normal_fn(fp, ke, 0), lmesh.normal_fn(fp, ke, 1), lmesh.normal_fn(fp, ke, 2)};
        const Real fluxM = Gsqrt[iM] * DENS(iM) * dfq.Normal(iM, nvec);
        const Real fluxP = Gsqrt[iP] * DENS(iP) * dfq.Normal(iP, nvec);
        del_flux(fp, 0, ke) = lmesh.Fscale(fp, ke) * CalcDelFlux(fluxM, fluxP, is_bound(fp, ke));
    });

    const auto get_flux = [=](const auto&, const element::NodeIndex& node, Real(&flux)[3][1]) {
        const size_t i = node.n + Np * node.ke;
        const Real GsqrtDENS = Gsqrt[i] * DENS(i);
        flux[0][0] = GsqrtDENS * dfq.x1[i];
        flux[1][0] = GsqrtDENS * dfq.x2[i];
        flux[2][0] = GsqrtDENS * dfq.x3[i];
    };
    Real* const tend = Val(RHOQ_t, n);
    const auto set_tend = [=](const auto&, const element::NodeIndex& node, const Real(&div)[1]) {
        tend[node.n + Np * node.ke] = div[0];
    };
    element::FusedDiv<1>(elem_op, Ne, get_flux, del_flux, GetDivMetric(lmesh), set_tend, common.FusedDivWork(n, 1));
}

#define FELIB_TB_INSTANTIATE(OP)                                                                                 \
    template void AtmPhyTbDgmGlobalSmg::CalTend(AtmPhyTbDgmCommon&, const OP&, int, const TendFields&,           \
                                                const TbVars&, const TbInput&) const;                            \
    template void AtmPhyTbDgmGlobalSmg::CalTendQtrc(AtmPhyTbDgmCommon&, const OP&, int, MeshField3D&,            \
                                                    const Vec3Fields&, const TbInput&) const;
FELIB_TB_INSTANTIATE(element::ElementOperationTensorProd3D)
FELIB_TB_INSTANTIATE(element::ElementOperationGeneral)
#undef FELIB_TB_INSTANTIATE

}  // namespace turbulence
}  // namespace FElib
