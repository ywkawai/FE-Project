#include "scale_atm_phy_tb_dgm_common.hpp"

#include <algorithm>
#include <cmath>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_kernel.hpp"
#include "utility/device.hpp"

namespace FElib {
namespace turbulence {

using namespace kernel;
using fluid_dyn_solver::nonhydro3d::GetDivMetric;
using std::size_t;
using utility::DeviceView;

namespace {

// ---------------------------------------------------------------------------
// The mixing length
// ---------------------------------------------------------------------------

// The factor of the aspect ratio of the grid (Scotti et al. 1993; Fortran fact).
Real P2(Real z) { return 0.986 * z + 0.073 * z * z - 0.418 * z * z * z + 0.120 * z * z * z * z; }
Real P1(Real z) { return 2.5 * P2(z) - 1.5 * std::sin(z) * std::pow(std::cos(z), 2.0 / 3.0); }
Real P3(Real z)
{
    return 0.976 * z + 0.188 * z * z - 1.169 * z * z * z + 0.755 * z * z * z * z - 0.151 * z * z * z * z * z;
}
Real AspectFactor(Real dz, Real dx, Real dy)
{
    constexpr Real oot = -1.0 / 3.0, fot = 5.0 / 3.0, eot = 11.0 / 3.0, tof = -3.0 / 4.0;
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
                        0.077 * P3(b1) * std::pow(a1, eot) - 3.0 * b1 + 4.0 * P1(b2) * std::pow(a2, oot) +
                        0.222 * P2(b2) * std::pow(a2, fot) + 0.077 * P3(b2) * std::pow(a2, eot) - 3.0 * b2,
                    tof);
}

// ---------------------------------------------------------------------------
// The variables whose gradients are calculated, at node i
// ---------------------------------------------------------------------------

struct VarAt {
    const Real* var;
    Real operator()(size_t i) const { return var[i]; }
};
//! rho q
struct RhoQAt {
    Density DENS;
    const Real* Q;
    Real operator()(size_t i) const { return DENS(i) * Q[i]; }
};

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
        const int id = l.size();
        l.push_back({id, "TB_" + q.NAME + "_t", "tendency of " + q.DESC + " in TB process",
                     q.UNIT + "/s", 3, "XYZ", ""});
    }
    return l;
}

utility::DualArray<Real> CalcLambda(const mesh::LocalMesh3D& lcmesh, Real Cs, Real filter_fac)
{
    const auto& elem = lcmesh.RefElem3D();
    const int Np = elem.Np(), Np2D = elem.Nfp_v(), Ne = lcmesh.Ne();
    const Real Nnode_h = elem.PolyOrder_h() + 1, Nnode_v = elem.PolyOrder_v() + 1;
    const Real KARMAN = common::Const().KARMAN;
    const auto IntWeight = elem.IntWeightLgl();
    const auto J = lcmesh.J();
    const auto Gsqrt = lcmesh.Gsqrt();
    const auto zlev = lcmesh.zlev();
    const auto EMap3Dto2D = lcmesh.EMap3Dto2D();
    const auto IndexH2Dto3D = elem.IndexH2Dto3D();

    utility::DualArray<Real> lambda_array(size_t(Np) * Ne);
    const auto lambda = lambda_array.HostView<2>(Np, Ne);
    for (int ke = 0; ke < Ne; ++ke) {
        Real vol = 0.0;
        for (int p = 0; p < Np; ++p) vol += IntWeight(p) * J(p, ke) * Gsqrt(p, ke);
        const Real he = std::pow(vol / (Nnode_h * Nnode_h * Nnode_v), 1.0 / 3.0);

        const Real FZ = zlev(Np - Np2D, ke) - zlev(0, ke);  // the height of the element
        const Real dx = std::sqrt(vol / FZ) / Nnode_h;
        const Real lambda0 = AspectFactor(FZ / Nnode_v, dx, dx) * Cs * filter_fac * he;

        const int ke_sfc = EMap3Dto2D(ke);  // the lowest element of the column
        for (int p = 0; p < Np; ++p) {
            const Real dz = std::max(zlev(p, ke) - zlev(IndexH2Dto3D(p), ke_sfc), he);
            const Real lambda_sfc = KARMAN * (dz + 1.0e-4);
            lambda(p, ke) = std::sqrt(1.0 / (1.0 / (lambda0 * lambda0) + 1.0 / (lambda_sfc * lambda_sfc)));
        }
    }
    lambda_array.UpdateDevice();
    return lambda_array;
}

// ---------------------------------------------------------------------------

AtmPhyTbDgmCommon::AtmPhyTbDgmCommon(const mesh::MeshBase3D& mesh, const fluid_dyn_solver::AtmDynBnd& bnd)
    : mesh_(&mesh)
{
    int Ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const std::vector<bool> flag = bnd.InquireBoundFlag(n);
        utility::DualArray<Real> is_bound(flag.size());
        for (size_t i = 0; i < flag.size(); ++i) is_bound.HostView()(i) = flag[i] ? 1.0 : 0.0;
        is_bound.UpdateDevice();
        is_bound_.push_back(std::move(is_bound));
        Ne_max = std::max(Ne_max, mesh.LocalMesh(n).Ne());
    }
    const size_t Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot();
    del_flux_ = utility::DualArray<Real>(NfpTot * kTbTendNum1 * Ne_max);
    // FusedGrad (Np, 2, Ne) and FusedDiv (Np, 3, nvar, Ne) use the work array on the device only.
    if (utility::kHasDevice) node_work_ = utility::DualArray<Real>(Np * 3 * kTbTendNum1 * Ne_max);
}

DeviceView<const Real, 2> AtmPhyTbDgmCommon::IsBound(int n) const
{
    return is_bound_[n].DeviceView<2>(mesh_->RefElem3D().NfpTot(), mesh_->LocalMesh(n).Ne());
}

DeviceView<Real, 3> AtmPhyTbDgmCommon::DelFluxWork(int n, int nvar) const
{
    return {del_flux_.DeviceData(), mesh_->RefElem3D().NfpTot(), nvar, mesh_->LocalMesh(n).Ne()};
}

DeviceView<Real, 4> AtmPhyTbDgmCommon::FusedDivWork(int n, int nvar) const
{
    if (!utility::kHasDevice) return {};
    return {node_work_.DeviceData(), mesh_->RefElem3D().Np(), 3, nvar, mesh_->LocalMesh(n).Ne()};
}

template <typename ElemOp, typename VarFn>
void AtmPhyTbDgmCommon::CalGradVar(const ElemOp& op, int n, const Vec3Fields& grad, VarFn var, bool mirror)
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const auto elem_op = op.DeviceOp();
    const size_t Np = elem_op.Np(), NfpTot = elem_op.NfpTot(), Ne = lmesh.Ne;
    if (Ne == 0) return;

    const auto del_flux = DelFluxWork(n, 3);
    const auto is_bound = IsBound(n);
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) {
        const Real varM = var(lmesh.VMapM(fp, ke)), var_halo = var(lmesh.VMapP(fp, ke));
        const Real varP = mirror && is_bound(fp, ke) > 0.0 ? -varM : var_halo;
        const Real del = 0.5 * (varP - varM) * lmesh.Fscale(fp, ke);
        del_flux(fp, 0, ke) = del * lmesh.normal_fn(fp, ke, 0);
        del_flux(fp, 1, ke) = del * lmesh.normal_fn(fp, ke, 1);
        del_flux(fp, 2, ke) = del * lmesh.normal_fn(fp, ke, 2);
    });

    const auto get_var = [=](const auto&, const element::NodeIndex& node, Real(&q)[2]) {
        q[0] = var(node.n + Np * node.ke);  // differentiated horizontally
        q[1] = q[0];                        // and vertically
    };
    const Vec3Views g = GetVec3Views(grad, n);
    const auto set_grad = [=](const auto&, const element::NodeIndex& node, const Real(&DvarDxi)[3]) {
        g.Set(node.n + Np * node.ke, {DvarDxi[0], DvarDxi[1], DvarDxi[2]});
    };
    DeviceView<Real, 3> work;
    if (utility::kHasDevice) work = DeviceView<Real, 3>(node_work_.DeviceData(), Np, 2, Ne);
    element::FusedGrad(elem_op, Ne, get_var, del_flux, GetDivMetric(lmesh), set_grad, work);
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalGrad(const ElemOp& op, int n, TbVars& tb, const TbInput& in, bool mirror_momz)
{
    const auto& a = tb.aux;
    const AtmosViews atm = GetAtmosViews(in, n);
    CalGradVar(op, n, tb.diag, atm.DENS);
    CalGradVar(op, n, {a[kT11], a[kT12], a[kT13]}, VarAt{atm.MOMX});
    CalGradVar(op, n, {a[kT21], a[kT22], a[kT23]}, VarAt{atm.MOMY});
    CalGradVar(op, n, {a[kT31], a[kT32], a[kT33]}, VarAt{atm.MOMZ}, mirror_momz);
    CalGradVar(op, n, {a[kDF1], a[kDF2], a[kDF3]}, RhoQAt{atm.DENS, atm.PT});
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalTend(const ElemOp& op, int n, const TendFields& tend, const TbVars& tb, const TbInput& in)
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const auto elem_op = op.DeviceOp();
    const size_t Np = elem_op.Np(), NfpTot = elem_op.NfpTot(), Ne = lmesh.Ne;
    if (Ne == 0) return;
    const Density DENS = GetDensity(in, n);
    const TendFluxViews f = GetTendFluxViews(tb, n);

    const auto del_flux = DelFluxWork(n, kTbTendNum1);
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) {
        const size_t iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Vec3 nvec{lmesh.normal_fn(fp, ke, 0), lmesh.normal_fn(fp, ke, 1), lmesh.normal_fn(fp, ke, 2)};
        const Real hFscale = 0.5 * lmesh.Fscale(fp, ke);
        for (int v : {kMOMX_t, kMOMY_t, kMOMZ_t}) {
            del_flux(fp, v, ke) = hFscale * (f.Normal(v, iP, nvec) - f.Normal(v, iM, nvec));
        }
        del_flux(fp, kRHOT_t, ke) =
            hFscale * (DENS(iP) * f.Normal(kRHOT_t, iP, nvec) - DENS(iM) * f.Normal(kRHOT_t, iM, nvec));
    });

    const auto get_flux = [=](const auto&, const element::NodeIndex& node, Real(&flux)[3][kTbTendNum1]) {
        const size_t i = node.n + Np * node.ke;
        const Real dens = DENS(i);
        for (int d = 0; d < 3; ++d) {
            flux[d][kMOMX_t] = f.flux[kMOMX_t][d][i];
            flux[d][kMOMY_t] = f.flux[kMOMY_t][d][i];
            flux[d][kMOMZ_t] = f.flux[kMOMZ_t][d][i];
            flux[d][kRHOT_t] = dens * f.flux[kRHOT_t][d][i];
        }
    };
    Real *const MOMX_t = Val(*tend[kMOMX_t], n), *const MOMY_t = Val(*tend[kMOMY_t], n);
    Real *const MOMZ_t = Val(*tend[kMOMZ_t], n), *const RHOT_t = Val(*tend[kRHOT_t], n);
    const Real* const Gsqrt = lmesh.Gsqrt.data();
    // FusedDiv divides by Gsqrt.
    const auto set_tend = [=](const auto&, const element::NodeIndex& node, const Real(&div)[kTbTendNum1]) {
        const size_t i = node.n + Np * node.ke;
        MOMX_t[i] = div[kMOMX_t] * Gsqrt[i];
        MOMY_t[i] = div[kMOMY_t] * Gsqrt[i];
        MOMZ_t[i] = div[kMOMZ_t] * Gsqrt[i];
        RHOT_t[i] = div[kRHOT_t] * Gsqrt[i];
    };
    element::FusedDiv<kTbTendNum1>(elem_op, Ne, get_flux, del_flux, GetDivMetric(lmesh), set_tend,
                                   FusedDivWork(n, kTbTendNum1));
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalGradDens(const ElemOp& op, int n, const Vec3Fields& grad_dens, const TbInput& in)
{
    CalGradVar(op, n, grad_dens, GetDensity(in, n));
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalGradQtrc(const ElemOp& op, int n, const Vec3Fields& DFQ, const Vec3Fields& grad_dens,
                                    const MeshField3D& Kh, const MeshField3D& QTRC, const TbInput& in)
{
    const Density DENS = GetDensity(in, n);
    const Real *const kh = Val(Kh, n), *const Q = Val(QTRC, n);
    CalGradVar(op, n, DFQ, RhoQAt{DENS, Q});

    const Vec3Views grad_rho = GetVec3Views(grad_dens, n), dfq = GetVec3Views(DFQ, n);
    utility::ParallelFor(size_t(op.DeviceOp().Np()) * mesh_->LocalMesh(n).Ne(), [=](size_t i) {
        const Real coef = kh[i] / DENS(i);
        const Vec3 DrhoqDxi = dfq.Get(i), DdensDxi = grad_rho.Get(i);
        dfq.Set(i, {coef * (DrhoqDxi.x1 - Q[i] * DdensDxi.x1), coef * (DrhoqDxi.x2 - Q[i] * DdensDxi.x2),
                    coef * (DrhoqDxi.x3 - Q[i] * DdensDxi.x3)});
    });
}

template <typename ElemOp>
void AtmPhyTbDgmCommon::CalTendQtrc(const ElemOp& op, int n, MeshField3D& RHOQ_t, const Vec3Fields& DFQ,
                                    const TbInput& in)
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const auto elem_op = op.DeviceOp();
    const size_t Np = elem_op.Np(), NfpTot = elem_op.NfpTot(), Ne = lmesh.Ne;
    if (Ne == 0) return;
    const Density DENS = GetDensity(in, n);
    const Vec3Views dfq = GetVec3Views(DFQ, n);

    const auto del_flux = DelFluxWork(n, 1);
    const auto is_bound = IsBound(n);
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) {
        const size_t iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Vec3 nvec{lmesh.normal_fn(fp, ke, 0), lmesh.normal_fn(fp, ke, 1), lmesh.normal_fn(fp, ke, 2)};
        const Real fluxM = DENS(iM) * dfq.Normal(iM, nvec), fluxP = DENS(iP) * dfq.Normal(iP, nvec);
        del_flux(fp, 0, ke) = lmesh.Fscale(fp, ke) * CalcDelFlux(fluxM, fluxP, is_bound(fp, ke));
    });

    const auto get_flux = [=](const auto&, const element::NodeIndex& node, Real(&flux)[3][1]) {
        const size_t i = node.n + Np * node.ke;
        const Real dens = DENS(i);
        flux[0][0] = dens * dfq.x1[i];
        flux[1][0] = dens * dfq.x2[i];
        flux[2][0] = dens * dfq.x3[i];
    };
    Real* const tend = Val(RHOQ_t, n);
    const Real* const Gsqrt = lmesh.Gsqrt.data();
    const auto set_tend = [=](const auto&, const element::NodeIndex& node, const Real(&div)[1]) {
        const size_t i = node.n + Np * node.ke;
        tend[i] = div[0] * Gsqrt[i];
    };
    element::FusedDiv<1>(elem_op, Ne, get_flux, del_flux, GetDivMetric(lmesh), set_tend, FusedDivWork(n, 1));
}

#define FELIB_TB_INSTANTIATE(OP)                                                                                       \
    template void AtmPhyTbDgmCommon::CalGrad(const OP&, int, TbVars&, const TbInput&, bool);                           \
    template void AtmPhyTbDgmCommon::CalTend(const OP&, int, const TendFields&, const TbVars&, const TbInput&);        \
    template void AtmPhyTbDgmCommon::CalGradDens(const OP&, int, const Vec3Fields&, const TbInput&);                   \
    template void AtmPhyTbDgmCommon::CalGradQtrc(const OP&, int, const Vec3Fields&, const Vec3Fields&,                 \
                                                 const MeshField3D&, const MeshField3D&, const TbInput&);              \
    template void AtmPhyTbDgmCommon::CalTendQtrc(const OP&, int, MeshField3D&, const Vec3Fields&, const TbInput&);
FELIB_TB_INSTANTIATE(element::ElementOperationTensorProd3D)
FELIB_TB_INSTANTIATE(element::ElementOperationGeneral)
#undef FELIB_TB_INSTANTIATE

}  // namespace turbulence
}  // namespace FElib
