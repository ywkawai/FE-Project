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
 *   (scheme)         TKE, Nu, Kh, the stress tensor and the heat flux (CalStressFlux of the schemes)
 *   (exchange and boundary conditions of the stress tensor and the heat flux)
 *   CalTend          the tendencies of the momentum and RHOT
 *   for each tracer: CalGradQtrc, the exchange, CalTendQtrc
 * On the global domain, AtmPhyTbDgmGlobalSmg has its own CalTend and CalTendQtrc.
 *
 * As in Fortran:
 *  - The derivatives are those along the computational coordinates: the metrics of the
 *    terrain-following coordinate (Gsqrt, G13, G23) are not taken into account.
 *  - The diffusive flux of the tracers through the walls is zero, whatever the thermal condition is.
 *
 * Differences from the Fortran version:
 *  - The gradients are kept in the fields of the output before the scheme overwrites them
 *    (CalGrad), instead of in the arrays of an element.
 *  - The gradient and the divergence are computed with element::FusedGrad and FusedDiv; FusedDiv
 *    divides by Gsqrt, so the tendencies are multiplied by it.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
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

//! The components (x, y, z) of a vector or a gradient.
using Vec3Fields = std::array<MeshField3D*, 3>;
//! The tendencies of the momentum and RHOT (TbTend).
using TendFields = std::array<MeshField3D*, kTbTendNum1>;

//! The variables of the scheme (kNodesVal fields on the mesh of the driver).
struct TbVars {
    std::array<MeshField3D*, kTbAuxNum> aux;    //!< TbAux: stress tensor [kg/m3 m2/s2], diffusive heat flux / density
    std::array<MeshField3D*, kTbDiagNum> diag;  //!< TbDiag: SGS TKE [m2/s2], eddy viscosity and diffusivity [m2/s]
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

//! The coefficients of the scheme at a node.
struct EddyCoef {
    Real Nu, Kh, TKE;
    Real TKEMulTwoOvThree;  //!< the isotropic part of the stress / density, 2/3 TKE (0: not included)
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

    //! The tendencies of MOMX, MOMY, MOMZ and RHOT in local mesh n (Fortran cal_tend).
    template <typename ElemOp>
    void CalTend(const ElemOp& op, int n, const TendFields& tend, const TbVars& tb, const TbInput& in);

    //! The gradient of rho in local mesh n (Fortran cal_grad_qtrc with cal_grad_dens).
    template <typename ElemOp>
    void CalGradDens(const ElemOp& op, int n, const Vec3Fields& grad_dens, const TbInput& in);
    //! The diffusive flux of a tracer / density, DFQ = Kh grad(q), in local mesh n (Fortran cal_grad_qtrc).
    template <typename ElemOp>
    void CalGradQtrc(const ElemOp& op, int n, const Vec3Fields& DFQ, const Vec3Fields& grad_dens,
                     const MeshField3D& Kh, const MeshField3D& QTRC, const TbInput& in);
    //! The tendency of rho q in local mesh n (Fortran cal_tend_qtrc).
    template <typename ElemOp>
    void CalTendQtrc(const ElemOp& op, int n, MeshField3D& RHOQ_t, const Vec3Fields& DFQ, const TbInput& in);

    // For the schemes with their own tendencies:
    //! (NfpTot, Ne) of local mesh n: 1 at the walls, 0 elsewhere (real numbers, for the vectorization).
    utility::DeviceView<const Real, 2> IsBound(int n) const;
    //! Work arrays, overwritten by the member functions, for nvar <= kTbTendNum1 variables in local mesh n:
    //! the face terms (NfpTot, nvar, Ne), and the work of FusedDiv (Np, 3, nvar, Ne), empty on the host.
    utility::DeviceView<Real, 3> DelFluxWork(int n, int nvar) const;
    utility::DeviceView<Real, 4> FusedDivWork(int n, int nvar) const;

private:
    //! grad = the gradient of a variable, whose value at node i is var(i).
    //! @param mirror use the inner value with the opposite sign as the outer value at the walls.
    template <typename ElemOp, typename VarFn>
    void CalGradVar(const ElemOp& op, int n, const Vec3Fields& grad, VarFn var, bool mirror = false);

    const mesh::MeshBase3D* mesh_;
    std::vector<utility::DualArray<Real>> is_bound_;  //!< of each local mesh, see IsBound
    utility::DualArray<Real> del_flux_, node_work_;   //!< work of the kernels, for the largest local mesh
};

}  // namespace turbulence
}  // namespace FElib
