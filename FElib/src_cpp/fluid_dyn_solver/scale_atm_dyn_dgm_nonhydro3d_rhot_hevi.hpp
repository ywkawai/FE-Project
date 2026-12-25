/*
 * @par Description
 * HEVI (horizontally explicit, vertically implicit) tendencies of the regional
 * nonhydrostatic 3D dynamical core with the mass-weighted potential
 * temperature (DRHOT) as the thermodynamic variable (DGM).
 * Ported from the following files in FElib/src/fluid_dyn_solver:
 *  - scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.F90 (Init, cal_tend, cal_vi) and
 *    ..._rhot_hevi_numflux.F90 (numflux_get_generalvc);
 *  - ..._rhot_hevi_common_2.F90 (eval_Ax, eval_Ax_uv, solve, solve_uv and the
 *    construction of the matrices);
 *  - scale_atm_dyn_dgm_hevi_vi_store.F90 (the quantities reused within a time step).
 *
 * The terms are split as follows:
 *  - explicit (CalTend): the horizontal fluxes, the vertical advection of momentum, the
 *    horizontal pressure gradient, the Coriolis force and the physical processes;
 *  - implicit (CalVi): the vertical fluxes of mass and heat, the vertical pressure
 *    gradient, the buoyancy, and the penalty terms of the vertical numerical flux.
 *
 * CalVi solves, for each vertical column,
 *   q - q_s = impl_fac F(q)
 * by one Newton step from q^n: first for MOMX and MOMY (only the penalty terms: a system
 * common to the two), then for (DENS, MOMZ, RHOT) with the new MOMX and MOMY. The systems
 * are block tridiagonal (scale_atm_dyn_dgm_hevi_linalgebra.hpp).
 *
 * Data: the fields stay on the device, as in RhotHeve. CalTend reads the halos; CalVi
 * reads and writes only the interior elements (the columns are not decomposed). Both
 * return after the kernels complete.
 *
 * Differences from the Fortran version:
 *  - The normal vector of the vertical faces is (0, 0, -1) or (0, 0, 1) (checked in the
 *    constructor), so that the explicit numerical flux has no penalty term there.
 *  - CalTend is for regional domains only; CalVi, with G^ij in the vertical wave speed, is
 *    used also by the global scheme (GlobalRhotHevi). gam = 1 (no deep atmosphere).
 *  - The 1D matrices of the vertical operations are taken from the element
 *    (ElementOperationTensorProd3D) for all element operators, as in the GPU version.
 *  - The wave speed alpha is kept once per interface of the element layers, and the
 *    pressure at the faces is that of the volume nodes (the same up to rounding errors).
 *  - On the host, CalVi handles kLanes columns at once from the gathering of the fields
 *    to the tendencies; Fortran sweeps the whole mesh in each step of the algorithm.
 *  - One Newton step only (Fortran: itr_nlin = 1, 1).
 * Not ported: rhot_hevi_common.F90 (GMRES and the older direct solver), vi_solve_split.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

//! The jump of the explicit numerical flux of HEVI times Fscale / 2 at the face nodes,
//! del_flux (NfpTot, 5, Ne) (Fortran
//! atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc). See GetEbndFlux.
void GetEbndFluxHevi(utility::DeviceView<Real, 3> del_flux, const LocalMeshField3D& DDENS,
                     const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                     const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd,
                     const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd);

//! The prognostic variables as (Np, n) device views with n >= Ne, e.g. the state at the
//! time level n kept by TimeIntRK.
struct PrgViews {
    utility::DeviceView<const Real, 2> DDENS, MOMX, MOMY, MOMZ, DRHOT;
};

//! The RHOT HEVI scheme (Fortran atm_dyn_dgm_nonhydro3d_rhot_hevi_Init/cal_tend/cal_vi/Final).
class RhotHevi {
public:
    //! The number of columns solved together on the host.
    static constexpr std::size_t kLanes = 16;

    //! Fortran Init, and AtmDynDGM_HEVI_vi_store%Init.
    //! @param reuse_lu Whether alpha and the LU factors of the first CalVi in a time step
    //!        are reused in the later calls until Release() (Fortran VI_reuse_lu_flag). The
    //!        factors are used again only for the same impl_fac.
    //! @throws std::runtime_error if a face normal is not as assumed (CheckFaceNormal).
    //! @throws std::invalid_argument if Nnode_v is not in 2..16.
    explicit RhotHevi(const mesh::MeshBase3D& mesh, bool reuse_lu = true);

    //! The explicit tendencies (Fortran atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend). The
    //! arguments are those of RhotHeve::CalTend.
    template <typename ElemOp>
    void CalTend(const TendViews& dt, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                 const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                 const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& THERM_hyd, const LocalMeshField2D& CORIOLIS, const LocalMeshField3D& Rtot,
                 const LocalMeshField3D& CPtot, const LocalMeshField3D& DPhydDx, const LocalMeshField3D& DPhydDy,
                 const LocalMeshField3D& DENS_tp, const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                 const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp, const LocalMeshField3D& RHOH_p,
                 const ElemOp& op);

    //! The implicit tendencies (Fortran atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi):
    //! (q - q_s) / impl_fac with the solution q of the implicit stage, or F(q^n) if
    //! impl_fac = 0.
    //! @param DDENS,MOMX,MOMY,MOMZ,DRHOT the state q_s before the implicit stage
    //! @param q0 the state at the time level n, q^n (linearization)
    //! @param impl_fac the diagonal coefficient of the implicit scheme times dt
    //! @throws std::invalid_argument if the 3D fields are not kNodesVal fields on one local
    //!         mesh, or a view is not (Np, n >= Ne).
    void CalVi(const TendViews& dt, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
               const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
               const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd,
               const PrgViews& q0, const LocalMeshField3D& Rtot, const LocalMeshField3D& CVtot,
               const LocalMeshField3D& CPtot, Real impl_fac);

    //! Discard the reused quantities (Fortran vi_store%Release). Call it at the end of the
    //! time step, before CalVi is called with another q0.
    void Release();

    bool ReuseLU() const noexcept { return reuse_lu_; }

private:
    //! The work arrays of CalVi for one local mesh. The first index is the column in the
    //! block (ncol on the device, kLanes on the host), and the last one the block.
    struct ViStore {
        utility::DualArray<Real> alph;              //< wave speed at the interfaces
        utility::DualArray<Real> D_uv, L_uv, G_uv;  //< the uv system
        utility::DualArray<Real> A, L, G;           //< the (DENS, MOMZ, RHOT) system
        utility::DualArray<int> ipiv;
        bool alph_valid = false, lu_valid = false;
        Real lu_impl_fac = 0.0;
    };

    std::vector<ViStore> store_;
    bool reuse_lu_ = true;
    std::vector<Real> Dz_, LiftV_, VFilter_;  //< 1D matrices: (nv, nv), (nv, 2), (nv, nv)

    utility::DualArray<Real> del_flux_;
    utility::DualArray<Real> work_;
    utility::DualArray<Real> vi_work_;  //< (device only) the arrays of CalVi not reused
};

extern template void RhotHevi::CalTend<element::ElementOperationTensorProd3D>(
    const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const element::ElementOperationTensorProd3D&);
extern template void RhotHevi::CalTend<element::ElementOperationGeneral>(
    const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const element::ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
