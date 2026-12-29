/*
 * @par Description
 * The common part of the sub-grid scale turbulence schemes (DGM): the variables, the gradients of
 * the velocity, the potential temperature and the tracers, and the tendencies on the regional domain
 * from the stress tensor and the diffusive fluxes. Ported from
 * FElib/src/turbulence/scale_atm_phy_tb_dgm_common.F90, with cal_del_flux_grad and the gradients of
 * cal_grad of scale_atm_phy_tb_dgm_{dns,smg}.F90, which are the same in both.
 *
 * The discretization is the local DGM with central values at the faces (Bassi and Rebay 1): the
 * gradients of rho and rho q are calculated and grad q = (grad(rho q) - q grad(rho)) / rho.
 *
 * The order of the calls (AtmPhyTbDGMDriver), for each local mesh n:
 *   CalGrad          the gradients of rho, rho u_i and rho PT, kept in the output fields
 *   (scheme)         TKE, Nu, Kh, the stress tensor and the heat flux (CalStressFlux)
 *   (exchange and boundary conditions of the stress tensor and the heat flux)
 *   CalTend          the tendencies of the momentum and RHOT
 *   for each tracer: CalGradQtrc, the exchange, CalTendQtrc
 * On the global domain, AtmPhyTbDgmGlobalSmg has its own CalTend and CalTendQtrc.
 *
 * As in Fortran:
 *  - The derivatives are those along the computational coordinates: the metrics of the
 *    terrain-following coordinate (Gsqrt, G13, G23) are not taken into account. Only the tendency of
 *    RHOT is divided by Gsqrt.
 *  - The diffusive flux of the tracers through the walls is zero, whatever the thermal condition is.
 *  - A constant of the factor of the aspect ratio in CalcLambda (0.077) is in single precision.
 *
 * Differences from the Fortran version:
 *  - The gradients are kept in the fields of the output before the scheme overwrites them
 *    (CalGrad), instead of in the arrays of an element.
 *  - The gradient and the divergence are computed with element::FusedGrad and FusedDiv; FusedDiv
 *    divides by Gsqrt, so the tendencies of the momentum and the tracers are multiplied by it.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "data/scale_variableinfo.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace turbulence {

using data::MeshField3D;
using Real = double;

//! The auxiliary variables (Fortran ATMOS_PHY_TB_AUX_*_ID), in the order of the halo exchange: four
//! scalars, two horizontal vectors and a horizontal tensor.
enum TbAux { kT13, kT23, kT33, kDF3, kT31, kT32, kDF1, kDF2, kT11, kT12, kT21, kT22, kTbAuxNum };
constexpr int kTbAuxScalarNum = 4, kTbAuxHVecNum = 2, kTbAuxHTensorNum = 1;
//! The diagnostic variables (ATMOS_PHY_TB_DIAG_*_ID).
enum TbDiag { kTKE, kNu, kKh, kTbDiagNum };
//! The tendencies (ATMOS_PHY_TB_*_t_ID); those of the tracers follow.
enum TbTend { kMOMX_t, kMOMY_t, kMOMZ_t, kRHOT_t, kTbTendNum1 };

//! The names, descriptions and units of the variables (atm_phy_tb_dgm_common_setup_variables).
std::vector<data::VariableInfo> TbAuxInfo();
std::vector<data::VariableInfo> TbDiagInfo();
//! @param tracers name, description and unit of the tracers.
std::vector<data::VariableInfo> TbTendInfo(const std::vector<data::VariableInfo>& tracers);

//! The variables of the scheme (kNodesVal fields on the mesh of the driver).
struct TbVars {
    std::array<MeshField3D*, kTbAuxNum> aux;    //< TbAux: stress tensor [kg/m3 m2/s2], diffusive heat flux / density
    std::array<MeshField3D*, kTbDiagNum> diag;  //< TbDiag: SGS TKE [m2/s2], eddy viscosity and diffusivity [m2/s]
};

//! The variables of the atmosphere used by the schemes. Their halos must be filled except for PRES,
//! Rtot and CPtot. The halos of prg and PT are changed at the walls.
struct TbInput {
    fluid_dyn_solver::PrgVars prg;
    MeshField3D& PT;
    const MeshField3D& PRES;
    const MeshField3D& DENS_hyd;
    const MeshField3D& Rtot;
    const MeshField3D& CPtot;
};

//! The basic mixing length in the interior of a local mesh (Np * Ne; Fortran calc_lambda): Cs *
//! filter_fac * (grid spacing) * (a factor of the aspect ratio; Scotti et al. 1993), limited near the surface.
utility::DualArray<Real> CalcLambda(const mesh::LocalMesh3D& lcmesh, Real Cs, Real filter_fac);

//! What CalStressFlux needs of the scheme at a node.
struct EddyCoef {
    Real Nu, Kh, TKE;
    Real tke_stress;  //< the isotropic part of the stress / density, 2/3 TKE (0: not included)
};

class AtmPhyTbDgmCommon {
public:
    //! @param mesh mesh; must outlive the object.
    //! @param bnd boundary conditions on mesh; used only here.
    AtmPhyTbDgmCommon(const mesh::MeshBase3D& mesh, const fluid_dyn_solver::AtmDynBnd& bnd);

    //! The gradients in local mesh n: of rho to (TKE, Nu, Kh), of MOMX to (T11, T12, T13), of MOMY to
    //! (T21, T22, T23), of MOMZ to (T31, T32, T33) and of rho PT to (DF1, DF2, DF3).
    //! @param mirror_momz use -MOMZ of the inner side as the outer value at the walls, instead of the halo.
    template <typename ElemOp>
    void CalGrad(const ElemOp& op, int n, TbVars& tb, const TbInput& in, bool mirror_momz = false);

    //! From the gradients of CalGrad, the coefficients, the stress tensor and the heat flux in local
    //! mesh n. coef(i, S2, dPTdz) gives EddyCoef at node i = p + Np * ke, where S2 = 2 Sij Sij; it is
    //! called in a kernel.
    template <typename CoefFn>
    void CalStressFlux(int n, TbVars& tb, const TbInput& in, CoefFn coef) const;

    //! The tendencies of MOMX, MOMY, MOMZ and RHOT (in this order) in local mesh n (Fortran cal_tend).
    template <typename ElemOp>
    void CalTend(const ElemOp& op, int n, const std::array<MeshField3D*, kTbTendNum1>& tend, const TbVars& tb,
                 const TbInput& in);

    //! The gradient of rho in local mesh n (Fortran cal_grad_qtrc with cal_grad_dens).
    template <typename ElemOp>
    void CalGradDens(const ElemOp& op, int n, const std::array<MeshField3D*, 3>& grad_dens, const TbInput& in);
    //! The diffusive flux of a tracer / density, DFQ = Kh grad(q), in local mesh n (Fortran cal_grad_qtrc).
    template <typename ElemOp>
    void CalGradQtrc(const ElemOp& op, int n, const std::array<MeshField3D*, 3>& DFQ,
                     const std::array<MeshField3D*, 3>& grad_dens, const MeshField3D& Kh, const MeshField3D& QTRC,
                     const TbInput& in);
    //! The tendency of rho q in local mesh n (Fortran cal_tend_qtrc).
    template <typename ElemOp>
    void CalTendQtrc(const ElemOp& op, int n, MeshField3D& RHOQ_t, const std::array<MeshField3D*, 3>& DFQ,
                     const TbInput& in);

    // For the schemes with their own tendencies:
    //! The metric factors of FusedGrad and FusedDiv in local mesh n.
    element::DivMetric Metric(int n) const;
    //! (NfpTot, Ne) of local mesh n: 0 at the walls, 1 elsewhere.
    utility::DeviceView<const Real, 2> Inner(int n) const;
    //! Work arrays, overwritten by the member functions: the face terms (nfptot, nvar, ne), nvar <= kTbTendNum1, and
    //! that of FusedDiv (np, 3, nvar, ne), empty on the host.
    utility::DeviceView<Real, 3> FaceWork(std::size_t nfptot, std::size_t nvar, std::size_t ne) const;
    utility::DeviceView<Real, 4> NodeWork(std::size_t np, std::size_t nvar, std::size_t ne) const;

private:
    //! g = grad(q w), where w is rho for with_dens and otherwise 1. With q null, grad(rho). With mirror, the outer
    //! value at the walls is that of the inner side with the opposite sign.
    template <typename ElemOp>
    void GradDensity(const ElemOp& op, int n, const std::array<MeshField3D*, 3>& g, const MeshField3D* q,
                     bool with_dens, const TbInput& in, bool mirror = false);

    const mesh::MeshBase3D* mesh_;
    std::vector<utility::DualArray<Real>> inner_;  //< (NfpTot, Ne) of each local mesh: 0 at the walls, 1 elsewhere
    utility::DualArray<Real> face_, node_;         //< work of the kernels
};

template <typename CoefFn>
void AtmPhyTbDgmCommon::CalStressFlux(int n, TbVars& tb, const TbInput& in, CoefFn coef) const
{
    struct Ptrs {
        Real *aux[kTbAuxNum], *diag[kTbDiagNum];
    } v;
    for (std::size_t i = 0; i < kTbAuxNum; ++i) v.aux[i] = tb.aux[i]->Local(n).DeviceData().val.data();
    for (std::size_t i = 0; i < kTbDiagNum; ++i) v.diag[i] = tb.diag[i]->Local(n).DeviceData().val.data();
    const Real *const g11 = v.aux[kT11], *const g12 = v.aux[kT12], *const g13 = v.aux[kT13];
    const Real *const g21 = v.aux[kT21], *const g22 = v.aux[kT22], *const g23 = v.aux[kT23];
    const Real *const g31 = v.aux[kT31], *const g32 = v.aux[kT32], *const g33 = v.aux[kT33];
    const Real* const ddens = in.prg.DDENS.Local(n).DeviceData().val.data();
    const Real* const dens_hyd = in.DENS_hyd.Local(n).DeviceData().val.data();
    const Real* const momx = in.prg.MOMX.Local(n).DeviceData().val.data();
    const Real* const momy = in.prg.MOMY.Local(n).DeviceData().val.data();
    const Real* const momz = in.prg.MOMZ.Local(n).DeviceData().val.data();
    const Real* const ptv = in.PT.Local(n).DeviceData().val.data();
    const std::size_t len =
        static_cast<std::size_t>(mesh_->RefElem3D().Np()) * static_cast<std::size_t>(mesh_->LocalMesh(n).Ne());

    utility::ParallelFor(len, [=](std::size_t i) {
        const Real dens = dens_hyd[i] + ddens[i], r = 1.0 / dens;
        const Real rx = v.diag[0][i], ry = v.diag[1][i], rz = v.diag[2][i];
        const Real u = momx[i] * r, vv = momy[i] * r, w = momz[i] * r, pt = ptv[i];
        const Real ux = (g11[i] - u * rx) * r, uy = (g12[i] - u * ry) * r, uz = (g13[i] - u * rz) * r;
        const Real vx = (g21[i] - vv * rx) * r, vy = (g22[i] - vv * ry) * r, vz = (g23[i] - vv * rz) * r;
        const Real wx = (g31[i] - w * rx) * r, wy = (g32[i] - w * ry) * r, wz = (g33[i] - w * rz) * r;
        const Real ptx = (v.aux[kDF1][i] - pt * rx) * r, pty = (v.aux[kDF2][i] - pt * ry) * r;
        const Real ptz = (v.aux[kDF3][i] - pt * rz) * r;

        // the strain rate tensor
        const Real S11 = ux, S22 = vy, S33 = wz;
        const Real S12 = 0.5 * (vx + uy), S23 = 0.5 * (wy + vz), S31 = 0.5 * (wx + uz);
        const Real S2 = 2.0 * (S11 * S11 + S22 * S22 + S33 * S33) + 4.0 * (S31 * S31 + S12 * S12 + S23 * S23);
        const EddyCoef c = coef(i, S2, ptz);
        v.diag[kTKE][i] = c.TKE;
        v.diag[kNu][i] = c.Nu;
        v.diag[kKh][i] = c.Kh;

        const Real skk = (S11 + S22 + S33) * (1.0 / 3.0), cf = 2.0 * c.Nu;
        const Real t12 = dens * cf * S12, t23 = dens * cf * S23, t31 = dens * cf * S31;
        v.aux[kT11][i] = dens * (cf * (S11 - skk) - c.tke_stress);
        v.aux[kT12][i] = t12;
        v.aux[kT13][i] = t31;
        v.aux[kT21][i] = t12;
        v.aux[kT22][i] = dens * (cf * (S22 - skk) - c.tke_stress);
        v.aux[kT23][i] = t23;
        v.aux[kT31][i] = t31;
        v.aux[kT32][i] = t23;
        v.aux[kT33][i] = dens * (cf * (S33 - skk) - c.tke_stress);
        v.aux[kDF1][i] = c.Kh * ptx;
        v.aux[kDF2][i] = c.Kh * pty;
        v.aux[kDF3][i] = c.Kh * ptz;
    });
    utility::Fence();
}

}  // namespace turbulence
}  // namespace FElib
