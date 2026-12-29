#include "scale_atm_phy_tb_dgm_common.hpp"

#include <algorithm>
#include <cmath>

#include "common/scale_const.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/device.hpp"

namespace FElib {
namespace turbulence {

namespace {

using utility::DeviceView;

Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }

//! View of the shape ext on the first elements of a work array, which is as large as the largest use of it.
template <typename... Ext>
DeviceView<Real, sizeof...(Ext)> Head(const utility::DualArray<Real>& a, Ext... ext)
{
    return DeviceView<Real, sizeof...(Ext)>(a.DeviceView().data(), static_cast<std::size_t>(ext)...);
}

// The factor of the aspect ratio of the grid (Scotti et al. 1993)
Real P2(Real z) { return 0.986 * z + 0.073 * z * z - 0.418 * z * z * z + 0.120 * z * z * z * z; }
Real P1(Real z) { return 2.5 * P2(z) - 1.5 * std::sin(z) * std::pow(std::cos(z), 2.0 / 3.0); }
Real P3(Real z)
{
    return 0.976 * z + 0.188 * z * z - 1.169 * z * z * z + 0.755 * z * z * z * z - 0.151 * z * z * z * z * z;
}
Real AspectFactor(Real dz, Real dx, Real dy)
{
    constexpr Real oot = -1.0 / 3.0, fot = 5.0 / 3.0, eot = 11.0 / 3.0, tof = -3.0 / 4.0;
    // single precision in Fortran (0.077 without _RP)
    constexpr Real c3 = static_cast<Real>(0.077f);
    const Real dmax = std::max({dz, dx, dy});
    Real a1, a2;
    if (dz == dmax) {
        a1 = dx / dmax;
        a2 = dy / dmax;
    } else if (dx == dmax) {
        a1 = dz / dmax;
        a2 = dy / dmax;
    } else {
        a1 = dz / dmax;
        a2 = dx / dmax;
    }
    const Real b1 = std::atan(a1 / a2), b2 = std::atan(a2 / a1);
    return 1.736 * std::pow(a1 * a2, oot) *
           std::pow(4.0 * P1(b1) * std::pow(a1, oot) + 0.222 * P2(b1) * std::pow(a1, fot) +
                        c3 * P3(b1) * std::pow(a1, eot) - 3.0 * b1 + 4.0 * P1(b2) * std::pow(a2, oot) +
                        0.222 * P2(b2) * std::pow(a2, fot) + c3 * P3(b2) * std::pow(a2, eot) - 3.0 * b2,
                    tof);
}

}  // namespace

std::vector<data::VariableInfo> TbAuxInfo()
{
    const char* const t = "kg.m-3.m2.s-2";
    const char* const d = "m2/s.K/m";
    return {{kT13, "TB_T13", "stress tensor (T13)", t, 3, "XYZ", ""},
            {kT23, "TB_T23", "stress tensor (T23)", t, 3, "XYZ", ""},
            {kT33, "TB_T33", "stress tensor (T33)", t, 3, "XYZ", ""},
            {kDF3, "DIFF_FLX3", "diffusive heat flux (z) / density", d, 3, "XYZ", ""},
            {kT31, "TB_T31", "stress tensor (T31)", t, 3, "XYZ", ""},
            {kT32, "TB_T32", "stress tensor (T32)", t, 3, "XYZ", ""},
            {kDF1, "DIFF_FLX1", "diffusive heat flux (x) / density", d, 3, "XYZ", ""},
            {kDF2, "DIFF_FLX2", "diffusive heat flux (y) / density", d, 3, "XYZ", ""},
            {kT11, "TB_T11", "stress tensor (T11)", t, 3, "XYZ", ""},
            {kT12, "TB_T12", "stress tensor (T12)", t, 3, "XYZ", ""},
            {kT21, "TB_T21", "stress tensor (T21)", t, 3, "XYZ", ""},
            {kT22, "TB_T22", "stress tensor (T22)", t, 3, "XYZ", ""}};
}

std::vector<data::VariableInfo> TbDiagInfo()
{
    return {{kTKE, "TKE", "SGS turbulence kinetic energy", "m2/s2", 3, "XYZ", ""},
            {kNu, "NU", "eddy viscosity", "m2/s", 3, "XYZ", ""},
            {kKh, "KH", "eddy diffusion", "m2/s", 3, "XYZ", ""}};
}

std::vector<data::VariableInfo> TbTendInfo(const std::vector<data::VariableInfo>& tracers)
{
    std::vector<data::VariableInfo> l = {
        {kMOMX_t, "TB_MOMX_t", "tendency of x-momentum in TB process", "kg/m2/s2", 3, "XYZ", ""},
        {kMOMY_t, "TB_MOMY_t", "tendency of y-momentum in TB process", "kg/m2/s2", 3, "XYZ", ""},
        {kMOMZ_t, "TB_MOMZ_t", "tendency of z-momentum in TB process", "kg/m2/s2", 3, "XYZ", ""},
        {kRHOT_t, "TB_RHOT_t", "tendency of rho*PT in TB process", "kg/m3.K/s", 3, "XYZ", ""}};
    for (const auto& q : tracers) {
        l.push_back({static_cast<int>(l.size()), "TB_" + q.NAME + "_t", "tendency of " + q.DESC + " in TB process",
                     q.UNIT + "/s", 3, "XYZ", ""});
    }
    return l;
}

utility::DualArray<Real> CalcLambda(const mesh::LocalMesh3D& lcmesh, Real Cs, Real filter_fac)
{
    const auto& elem = lcmesh.RefElem3D();
    const std::size_t np = static_cast<std::size_t>(elem.Np()), ne = static_cast<std::size_t>(lcmesh.Ne());
    const std::size_t nh2 = static_cast<std::size_t>(elem.Nfp_v());
    const Real nh = static_cast<Real>(elem.PolyOrder_h() + 1), nv = static_cast<Real>(elem.PolyOrder_v() + 1);
    const Real karman = common::Const().KARMAN;
    const auto w = elem.IntWeightLgl();
    const auto J = lcmesh.J();
    const auto G = lcmesh.Gsqrt();
    const auto zlev = lcmesh.zlev();
    const auto to2D = lcmesh.EMap3Dto2D();
    const auto h2D = elem.IndexH2Dto3D();

    utility::DualArray<Real> lambda(np * ne);
    const auto l = lambda.HostView<2>(np, ne);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        Real vol = 0.0;
        for (std::size_t p = 0; p < np; ++p) vol += w(p) * J(p, ke) * G(p, ke);
        const Real he = std::pow(vol / (nh * nh * nv), 1.0 / 3.0);
        const Real FZ = zlev(np - nh2, ke) - zlev(0, ke);
        const Real dh = std::sqrt(vol / FZ) / nh;
        const Real lambda0 = AspectFactor(FZ / nv, dh, dh) * Cs * filter_fac * he;
        const std::size_t ke_btm = static_cast<std::size_t>(to2D(ke));  // the element at the surface
        for (std::size_t p = 0; p < np; ++p) {
            const Real dz = std::max(zlev(p, ke) - zlev(static_cast<std::size_t>(h2D(p)), ke_btm), he);
            const Real lw = karman * (dz + 1.0e-4);
            l(p, ke) = std::sqrt(1.0 / (1.0 / (lambda0 * lambda0) + 1.0 / (lw * lw)));
        }
    }
    lambda.UpdateDevice();
    return lambda;
}

AtmPhyTbDgmCommon::AtmPhyTbDgmCommon(const mesh::MeshBase3D& mesh, const fluid_dyn_solver::AtmDynBnd& bnd)
    : mesh_(&mesh)
{
    const std::size_t np = static_cast<std::size_t>(mesh.RefElem3D().Np());
    const std::size_t nfptot = static_cast<std::size_t>(mesh.RefElem3D().NfpTot());
    std::size_t ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto flag = bnd.InquireBoundFlag(n);
        utility::DualArray<Real> a(flag.size());
        for (std::size_t i = 0; i < flag.size(); ++i) a.HostView()(i) = flag[i] ? 0.0 : 1.0;
        a.UpdateDevice();
        inner_.push_back(std::move(a));
        ne_max = std::max(ne_max, static_cast<std::size_t>(mesh.LocalMesh(n).Ne()));
    }
    face_ = utility::DualArray<Real>(nfptot * kTbTendNum1 * ne_max);
    // FusedGrad (Np, 2, Ne) and FusedDiv (Np, 3, NVar, Ne) use the work array on the device only.
    if (utility::kHasDevice) node_ = utility::DualArray<Real>(np * 3 * kTbTendNum1 * ne_max);
}

element::DivMetric AtmPhyTbDgmCommon::Metric(int n) const
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const std::size_t np = m.Escale.extent(0), ne = m.Ne;
    using CV2 = DeviceView<const Real, 2>;
    return {CV2(&m.Escale(0, 0, 0, 0), np, ne), CV2(&m.Escale(0, 0, 1, 1), np, ne), CV2(&m.Escale(0, 0, 2, 2), np, ne),
            CV2(m.Gsqrt.data(), np, ne)};
}

DeviceView<const Real, 2> AtmPhyTbDgmCommon::Inner(int n) const
{
    return inner_[static_cast<std::size_t>(n)].DeviceView<2>(static_cast<std::size_t>(mesh_->RefElem3D().NfpTot()),
                                                             static_cast<std::size_t>(mesh_->LocalMesh(n).Ne()));
}

DeviceView<Real, 3> AtmPhyTbDgmCommon::FaceWork(std::size_t nfptot, std::size_t nvar, std::size_t ne) const
{
    return Head(face_, nfptot, nvar, ne);
}

DeviceView<Real, 4> AtmPhyTbDgmCommon::NodeWork(std::size_t np, std::size_t nvar, std::size_t ne) const
{
    return utility::kHasDevice ? Head(node_, np, 3, nvar, ne) : DeviceView<Real, 4>();
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::GradDensity(const ElemOp& op, int n, const std::array<MeshField3D*, 3>& g,
                                    const MeshField3D* q, bool with_dens, const TbInput& in, bool mirror)
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    // rho q, q or rho, as (c1 rho + c0) (b1 q + b0)
    const Real* const qv = q != nullptr ? Val(*q, n) : ddens;
    const Real c1 = with_dens ? 1.0 : 0.0, c0 = with_dens ? 0.0 : 1.0;
    const Real b1 = q != nullptr ? 1.0 : 0.0, b0 = q != nullptr ? 0.0 : 1.0;
    const auto value = [=](std::size_t i) { return (c1 * (ddens[i] + dens_hyd[i]) + c0) * (b1 * qv[i] + b0); };

    const auto del = FaceWork(nfptot, 3, ne);
    const auto inner = Inner(n);
    const Real cw = mirror ? 1.0 : 0.0;
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real w = cw * (1.0 - inner(fp, ke)), vM = value(iM);  // w = 1 at the walls with mirror, otherwise 0
        const Real d = 0.5 * ((1.0 - w) * value(iP) - w * vM - vM) * m.Fscale(fp, ke);
        del(fp, 0, ke) = d * m.normal_fn(fp, ke, 0);
        del(fp, 1, ke) = d * m.normal_fn(fp, ke, 1);
        del(fp, 2, ke) = d * m.normal_fn(fp, ke, 2);
    });
    Real *const gx = Val(*g[0], n), *const gy = Val(*g[1], n), *const gz = Val(*g[2], n);
    const auto val = [=](const auto&, const element::NodeIndex& nd, Real(&a)[2]) {
        a[0] = value(nd.n + np * nd.ke);
        a[1] = a[0];
    };
    const auto out = [=](const auto&, const element::NodeIndex& nd, const Real(&a)[3]) {
        const std::size_t i = nd.n + np * nd.ke;
        gx[i] = a[0];
        gy[i] = a[1];
        gz[i] = a[2];
    };
    const auto work = utility::kHasDevice ? Head(node_, np, 2, ne) : DeviceView<Real, 3>();
    element::FusedGrad(o, ne, val, del, Metric(n), out, work);
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalGrad(const ElemOp& op, int n, TbVars& tb, const TbInput& in, bool mirror_momz)
{
    const auto& a = tb.aux;
    GradDensity(op, n, tb.diag, nullptr, true, in);
    GradDensity(op, n, {a[kT11], a[kT12], a[kT13]}, &in.prg.MOMX, false, in);
    GradDensity(op, n, {a[kT21], a[kT22], a[kT23]}, &in.prg.MOMY, false, in);
    GradDensity(op, n, {a[kT31], a[kT32], a[kT33]}, &in.prg.MOMZ, false, in, mirror_momz);
    GradDensity(op, n, {a[kDF1], a[kDF2], a[kDF3]}, &in.PT, true, in);
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalTend(const ElemOp& op, int n, const std::array<MeshField3D*, kTbTendNum1>& tend,
                                const TbVars& tb, const TbInput& in)
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    // f[v][d]: the component d of the flux of variable v (/ density for RHOT)
    struct Flux {
        const Real* f[kTbTendNum1][3];
    } t;
    constexpr int kID[kTbTendNum1][3] = {
        {kT11, kT12, kT13}, {kT21, kT22, kT23}, {kT31, kT32, kT33}, {kDF1, kDF2, kDF3}};
    for (std::size_t v = 0; v < kTbTendNum1; ++v) {
        for (std::size_t d = 0; d < 3; ++d) t.f[v][d] = Val(*tb.aux[static_cast<std::size_t>(kID[v][d])], n);
    }
    const auto del = FaceWork(nfptot, kTbTendNum1, ne);
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real hf = 0.5 * m.Fscale(fp, ke);
        const auto fn = [&](std::size_t v, std::size_t i) {
            return t.f[v][0][i] * nx + t.f[v][1][i] * ny + t.f[v][2][i] * nz;
        };
        del(fp, kMOMX_t, ke) = hf * (fn(kMOMX_t, iP) - fn(kMOMX_t, iM));
        del(fp, kMOMY_t, ke) = hf * (fn(kMOMY_t, iP) - fn(kMOMY_t, iM));
        del(fp, kMOMZ_t, ke) = hf * (fn(kMOMZ_t, iP) - fn(kMOMZ_t, iM));
        del(fp, kRHOT_t, ke) = hf * ((ddens[iP] + dens_hyd[iP]) * fn(kRHOT_t, iP) -
                                     (ddens[iM] + dens_hyd[iM]) * fn(kRHOT_t, iM));
    });
    Real *const mx = Val(*tend[kMOMX_t], n), *const my = Val(*tend[kMOMY_t], n);
    Real *const mz = Val(*tend[kMOMZ_t], n), *const rt = Val(*tend[kRHOT_t], n);
    const Real* const gsqrt = m.Gsqrt.data();
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][kTbTendNum1]) {
        const std::size_t i = nd.n + np * nd.ke;
        const Real dens = dens_hyd[i] + ddens[i];
        for (int d = 0; d < 3; ++d) {
            F[d][kMOMX_t] = t.f[kMOMX_t][d][i];
            F[d][kMOMY_t] = t.f[kMOMY_t][d][i];
            F[d][kMOMZ_t] = t.f[kMOMZ_t][d][i];
            F[d][kRHOT_t] = dens * t.f[kRHOT_t][d][i];
        }
    };
    const auto out = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[kTbTendNum1]) {
        const std::size_t i = nd.n + np * nd.ke;
        mx[i] = div[kMOMX_t] * gsqrt[i];
        my[i] = div[kMOMY_t] * gsqrt[i];
        mz[i] = div[kMOMZ_t] * gsqrt[i];
        rt[i] = div[kRHOT_t];
    };
    element::FusedDiv<kTbTendNum1>(o, ne, flux, del, Metric(n), out, NodeWork(np, kTbTendNum1, ne));
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalGradDens(const ElemOp& op, int n, const std::array<MeshField3D*, 3>& grad_dens,
                                    const TbInput& in)
{
    GradDensity(op, n, grad_dens, nullptr, true, in);
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalGradQtrc(const ElemOp& op, int n, const std::array<MeshField3D*, 3>& DFQ,
                                    const std::array<MeshField3D*, 3>& grad_dens, const MeshField3D& Kh,
                                    const MeshField3D& QTRC, const TbInput& in)
{
    GradDensity(op, n, DFQ, &QTRC, true, in);
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    const Real *const kh = Val(Kh, n), *const q = Val(QTRC, n);
    const Real *const rx = Val(*grad_dens[0], n), *const ry = Val(*grad_dens[1], n), *const rz = Val(*grad_dens[2], n);
    Real *const fx = Val(*DFQ[0], n), *const fy = Val(*DFQ[1], n), *const fz = Val(*DFQ[2], n);
    const std::size_t len =
        static_cast<std::size_t>(mesh_->RefElem3D().Np()) * static_cast<std::size_t>(mesh_->LocalMesh(n).Ne());
    utility::ParallelFor(len, [=](std::size_t i) {
        const Real c = kh[i] / (dens_hyd[i] + ddens[i]);
        fx[i] = c * (fx[i] - q[i] * rx[i]);
        fy[i] = c * (fy[i] - q[i] * ry[i]);
        fz[i] = c * (fz[i] - q[i] * rz[i]);
    });
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalTendQtrc(const ElemOp& op, int n, MeshField3D& RHOQ_t,
                                    const std::array<MeshField3D*, 3>& DFQ, const TbInput& in)
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const ddens = Val(in.prg.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
    const Real *const fx = Val(*DFQ[0], n), *const fy = Val(*DFQ[1], n), *const fz = Val(*DFQ[2], n);
    const auto del = FaceWork(nfptot, 1, ne);
    const auto inner = Inner(n);
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real fM = (ddens[iM] + dens_hyd[iM]) * (fx[iM] * nx + fy[iM] * ny + fz[iM] * nz);
        const Real fP = (ddens[iP] + dens_hyd[iP]) * (fx[iP] * nx + fy[iP] * ny + fz[iP] * nz);
        // (fP - fM) / 2 or, at a wall, -fM
        const Real b = 0.5 * inner(fp, ke);
        del(fp, 0, ke) = m.Fscale(fp, ke) * (b * fP - (1.0 - b) * fM);
    });
    Real* const rq = Val(RHOQ_t, n);
    const Real* const gsqrt = m.Gsqrt.data();
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][1]) {
        const std::size_t i = nd.n + np * nd.ke;
        const Real dens = dens_hyd[i] + ddens[i];
        F[0][0] = dens * fx[i];
        F[1][0] = dens * fy[i];
        F[2][0] = dens * fz[i];
    };
    const auto out = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[1]) {
        const std::size_t i = nd.n + np * nd.ke;
        rq[i] = div[0] * gsqrt[i];
    };
    element::FusedDiv<1>(o, ne, flux, del, Metric(n), out, NodeWork(np, 1, ne));
}

#define FELIB_TB_INSTANTIATE(OP)                                                                                       \
    template void AtmPhyTbDgmCommon::CalGrad<OP>(const OP&, int, TbVars&, const TbInput&, bool);                       \
    template void AtmPhyTbDgmCommon::CalTend<OP>(const OP&, int, const std::array<MeshField3D*, kTbTendNum1>&,         \
                                                 const TbVars&, const TbInput&);                                       \
    template void AtmPhyTbDgmCommon::CalGradDens<OP>(const OP&, int, const std::array<MeshField3D*, 3>&,               \
                                                     const TbInput&);                                                  \
    template void AtmPhyTbDgmCommon::CalGradQtrc<OP>(const OP&, int, const std::array<MeshField3D*, 3>&,               \
                                                     const std::array<MeshField3D*, 3>&, const MeshField3D&,           \
                                                     const MeshField3D&, const TbInput&);                              \
    template void AtmPhyTbDgmCommon::CalTendQtrc<OP>(const OP&, int, MeshField3D&, const std::array<MeshField3D*, 3>&, \
                                                     const TbInput&);
FELIB_TB_INSTANTIATE(element::ElementOperationTensorProd3D)
FELIB_TB_INSTANTIATE(element::ElementOperationGeneral)
#undef FELIB_TB_INSTANTIATE

}  // namespace turbulence
}  // namespace FElib
