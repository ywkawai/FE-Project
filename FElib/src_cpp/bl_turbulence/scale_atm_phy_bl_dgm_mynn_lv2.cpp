#include "bl_turbulence/scale_atm_phy_bl_dgm_mynn_lv2.hpp"

#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <variant>

#include "common/scale_const.hpp"
#include "element/scale_element_operation.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace bl_turbulence {

using std::size_t;

namespace {

//! The variables whose vertical gradients are needed, in this order.
enum GradVar { kDENS, kMOMX, kMOMY, kRHOT, kRtot, kGradVarNum };

//! The fields of a local mesh, (Np, NeA) each, read with the index i = p + Np * ke.
struct AtmosViews {
    const Real *DDENS, *DENS_hyd, *MOMX, *MOMY, *PT, *Rtot;
    inline Real DENS(size_t i) const { return DENS_hyd[i] + DDENS[i]; }
};

// The variables at the node p of an element, which begins at the index `begin` of the fields, for Dz
struct DensOf {
    AtmosViews atm;
    size_t begin;
    inline Real operator()(size_t p) const { return atm.DENS(begin + p); }
};
struct RhotOf {
    AtmosViews atm;
    size_t begin;
    inline Real operator()(size_t p) const { return atm.DENS(begin + p) * atm.PT[begin + p]; }
};
struct VarOf {
    const Real* var;  //!< at the first node of the element
    inline Real operator()(size_t p) const { return var[p]; }
};
//! The face terms of an element, kept only for the bottom and top faces, whose first face node is fp_begin.
struct FaceTermOf {
    const Real* del_flux;
    size_t fp_begin;
    inline Real operator()(size_t fp) const { return del_flux[fp - fp_begin]; }
};

//! The vertical derivatives at a node of an element.
template <typename Op>
struct DerivZ {
    const Op& op;
    size_t i, j, k;        //!< the position in the element
    Real E33;
    const Real* del_flux;  //!< of the element, (NfpV, kGradVarNum)
    size_t NfpV, fp_begin;

    template <typename VarFn>
    inline Real operator()(VarFn var, GradVar v) const
    {
        return E33 * op.Dz(var, i, j, k) + op.LiftVertical(FaceTermOf{del_flux + NfpV * v, fp_begin}, i, j, k);
    }
};

//! The mixing length of Blackadar (1962).
struct MixingLength {
    Real KARMAN, L_INF, L_MIN;
    //! @param z height over the surface. @param z_min a half of the mean node spacing of the lowest element
    inline Real operator()(Real z, Real z_min) const
    {
        const Real kz = KARMAN * MynnLv2Closure::Max(z, z_min);
        return kz * L_INF / MynnLv2Closure::Max(kz + L_INF, L_MIN);
    }
};

}  // namespace

AtmPhyBlDgmMynnLv2::AtmPhyBlDgmMynnLv2(const mesh::MeshBase3D& mesh, const MynnLv2Params& params)
    : mesh_(&mesh), params_(params)
{
    int Ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) Ne_max = std::max(Ne_max, mesh.LocalMesh(n).Ne());
    del_flux_ = utility::DualArray<Real>(size_t(2 * mesh.RefElem3D().Nfp_v() * kGradVarNum) * Ne_max);
}

void AtmPhyBlDgmMynnLv2::CalVViscDiffCoef(data::MeshField3D& Nu, data::MeshField3D& Kh, data::MeshField3D& TKE,
                                          const MynnLv2Input& in, fluid_dyn_solver::ElemOpRef op)
{
    const auto& elem = mesh_->RefElem3D();
    const size_t Nfp_v = elem.Nfp_v(), Nnode_v = elem.Nnode_v(), Np = elem.Np();
    const size_t NfpV = 2 * Nfp_v;                // the face nodes of the bottom and top faces
    const size_t fp_begin = elem.NfpTot() - NfpV;  // the first one of them
    const Real GRAV = common::Const().GRAV, EPS = common::Const().EPS;
    const MynnLv2Closure closure;
    const MixingLength calc_mixlen{common::Const().KARMAN, params_.L_INF, params_.L_MIN};
    Real* const del_flux = del_flux_.DeviceData();  // (NfpV, kGradVarNum, Ne)

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](const auto& f) { return f.Local(n).DeviceVal().data(); };
        const AtmosViews atm{val(in.DDENS), val(in.DENS_hyd), val(in.MOMX), val(in.MOMY), val(in.PT), val(in.Rtot)};
        Real *const nu = val(Nu), *const kh = val(Kh), *const tke = val(TKE);
        const auto lmesh = mesh_->LocalMesh(n).DeviceData();

        // the jump (central value) - (inner value) at the bottom and top faces (Fortran cal_del_flux_grad)
        utility::ParallelFor(NfpV, lmesh.Ne, [=](size_t fp_v, size_t ke) {
            const size_t fp = fp_begin + fp_v;
            const size_t iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
            const Real fac = 0.5 * lmesh.Fscale(fp, ke) * lmesh.normal_fn(fp, ke, 2);
            const Real densM = atm.DENS(iM), densP = atm.DENS(iP);
            Real* const del = del_flux + fp_v + NfpV * kGradVarNum * ke;
            del[NfpV * kDENS] = fac * (densP - densM);
            del[NfpV * kMOMX] = fac * (atm.MOMX[iP] - atm.MOMX[iM]);
            del[NfpV * kMOMY] = fac * (atm.MOMY[iP] - atm.MOMY[iM]);
            del[NfpV * kRHOT] = fac * (densP * atm.PT[iP] - densM * atm.PT[iM]);
            del[NfpV * kRtot] = fac * (atm.Rtot[iP] - atm.Rtot[iM]);
        });

        const auto calc_node = [=](const auto& elem_op, size_t ij, size_t k, size_t ke) {
            const size_t p = ij + k * Nfp_v, begin = Np * ke, i = p + begin;

            // the vertical gradients
            const DerivZ<std::decay_t<decltype(elem_op)>> deriv_z{
                elem_op,  ij % elem_op.nh, ij / elem_op.nh, k, lmesh.Escale(p, ke, 2, 2),
                del_flux + NfpV * kGradVarNum * ke, NfpV, fp_begin};
            const Real DdensDz = deriv_z(DensOf{atm, begin}, kDENS);
            const Real DmomxDz = deriv_z(VarOf{atm.MOMX + begin}, kMOMX);
            const Real DmomyDz = deriv_z(VarOf{atm.MOMY + begin}, kMOMY);
            const Real DrhotDz = deriv_z(RhotOf{atm, begin}, kRHOT);
            const Real DrtotDz = deriv_z(VarOf{atm.Rtot + begin}, kRtot);
            const size_t ke2D = ke % lmesh.Ne2D;  // placed here for speed: at the top it is slower on the GPU
            const Real RDENS = 1.0 / atm.DENS(i);
            const Real DuDz = (DmomxDz - atm.MOMX[i] * RDENS * DdensDz) * RDENS;
            const Real DvDz = (DmomyDz - atm.MOMY[i] * RDENS * DdensDz) * RDENS;
            const Real DptDz = (DrhotDz - atm.PT[i] * DdensDz) * RDENS;

            // the stability
            const Real N2 = GRAV * (DptDz / atm.PT[i] + DrtotDz / atm.Rtot[i]);
            const Real G11 = lmesh.G_ij(ij, ke2D, 0, 0), G12 = lmesh.G_ij(ij, ke2D, 0, 1);
            const Real G22 = lmesh.G_ij(ij, ke2D, 1, 1), gam = lmesh.gam(p, ke);
            const Real S2 = gam * gam * (G11 * DuDz * DuDz + 2.0 * G12 * DuDz * DvDz + G22 * DvDz * DvDz);
            const MynnLv2Closure::Stability stab = closure.Calc(N2 / MynnLv2Closure::Max(S2, EPS));

            // the mixing length
            const Real zsfc = lmesh.zlev(ij, ke2D);
            const Real ztop1 = lmesh.zlev(ij + Nfp_v * (Nnode_v - 1), ke2D);  // the top of the lowest element
            const Real mixlen = calc_mixlen(lmesh.zlev(p, ke) - zsfc, (ztop1 - zsfc) / Nnode_v * 0.5);

            const Real q2 = MynnLv2Closure::B1 * mixlen * mixlen * stab.S_M *
                            MynnLv2Closure::Max(1.0 - stab.Rf, 0.0) * S2;
            const Real q = std::sqrt(q2);
            tke[i] = 0.5 * q2;
            nu[i] = mixlen * q * stab.S_M;
            kh[i] = mixlen * q * stab.S_H;
        };
        std::visit(
            [&](const auto* elem_op) {
                element::operation_detail::ForEachNode(elem_op->DeviceOp(), lmesh.Ne, utility::kQueueDefault,
                                                       calc_node);
            },
            op);
    }
    utility::Fence();
}

}  // namespace bl_turbulence
}  // namespace FElib
