/*
 * @par Description
 * HEVE tendency of the tracer advection equation (mixing ratios) coupled with the
 * nonhydrostatic 3D dynamical cores (DGM), with a limiter that keeps the tracers
 * nonnegative.
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.F90.
 *
 * The equation: d(rho q)/dt + div(M q) = RHOQ_tp, where M is the mass flux averaged over
 * the RK stages of the dynamical core, so that the tracers are consistent with the
 * change of the density. The order of the calls in a step:
 *   SaveMassFlux       at each RK stage of the dynamical core (or CalAlphDensAdvtest when
 *                      the flow is prescribed),
 *   PrepMassFlux       once, after the halo exchange and the boundary conditions of the
 *                      averaged mass flux: the quantities common to all the tracers and stages;
 *   then for each tracer and each RK stage of the tracer advection
 *   CalcFctCoef        the numerical flux, and the FCT coefficient of each element: the factor
 *                      of the outward fluxes with which the element mean does not become negative;
 *   (halo exchange of the FCT coefficients)
 *   CalTend            the tendency of rho q, with the flux through each face multiplied by the
 *                      coefficient of the upwind element;
 *   and after the last stage
 *   Tmar               truncation of the negative values in each element and mass aware rescaling.
 *
 * Data: the fields and the views stay on the device; the interior elements [0, Ne) are
 * written, with kernels on queue kQueueDefault, and each function returns after they
 * complete. The arrays at the element boundaries are (NfpTot, Ne) device views (BndView).
 *
 * Differences from the Fortran version:
 *  - FaceIntMat (a sparse matrix) is kept by TrcAdvect3DHeve as the weight of each face
 *    node, and the work arrays are kept and grown on demand.
 *  - Unused arguments are left out: Rtot, CVtot and CPtot of save_massflux (the sound speed
 *    uses gamma = CPdry / CVdry).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "data/scale_localmeshfield_base.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace trcadvect3d {

using data::LocalMeshField3D;
using Real = double;
//! An array at the face nodes of the interior elements, (NfpTot, Ne).
using BndView = utility::DeviceView<Real, 2>;
using ConstBndView = utility::DeviceView<const Real, 2>;

//! The quantities determined only by the averaged mass flux (written by PrepMassFlux).
struct MassFluxViews {
    BndView momflx_M, momflx_P;                     //!< normal mass flux times Gsqrt (interior and exterior sides)
    BndView JFscale;                                //!< J * Fscale, for the integration over the faces
    utility::DeviceView<Real, 2> CFLX_x, CFLX_y, CFLX_z;  //!< contravariant mass flux times Gsqrt (Np, n >= Ne)
};

//! Adds the contribution of an RK stage of the dynamical core to the averaged mass flux and to
//! the coefficients of the stabilization term of the numerical flux, for the mixing ratios
//! on both sides of the faces (Fortran atm_dyn_dgm_trcadvect3d_save_massflux). The first stage
//! (rkstage = 0) overwrites them. tavg_weight_h and _v are the weights of the stage for the
//! horizontal and the vertical parts. The coefficients are such that the numerical flux of a uniform tracer
//! is that of the density, and the diffusion of the tracers in the vertical direction does not include the sound
//! speed with is_hevi (the tracers are advanced explicitly also in the vertical).
//! alph_vi (used only with is_hevi) keeps the wave speed at the beginning of the step, which the implicit
//! solver of the dynamical core uses in all the stages: written at the first stage and read at the others.
//! The halos of the inputs must be filled.
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local mesh or a
//!         view has another shape (also for the functions below).
void SaveMassFlux(LocalMeshField3D& MFLX_x_tavg, LocalMeshField3D& MFLX_y_tavg, LocalMeshField3D& MFLX_z_tavg,
                  BndView alph_dens_M, BndView alph_dens_P, BndView alph_vi, const LocalMeshField3D& DDENS,
                  const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                  const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                  int rkstage, Real tavg_weight_h, Real tavg_weight_v, bool is_hevi);

//! The coefficients of the stabilization term for the advection by a prescribed flow: the wave
//! speed is that of the flow (Fortran atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest).
void CalAlphDensAdvtest(BndView alph_dens_M, BndView alph_dens_P, const LocalMeshField3D& DDENS,
                        const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                        const LocalMeshField3D& DENS_hyd);

//! Fortran atm_dyn_dgm_trcadvect3d_heve_prep_massflux. The halos of the (averaged) mass flux
//! must be filled, with the boundary conditions applied.
void PrepMassFlux(const MassFluxViews& mflx, const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY,
                  const LocalMeshField3D& MOMZ);

//! The second step of the limiter, truncation and mass aware rescaling (Fortran
//! atm_dyn_dgm_trcadvect3d_TMAR): the negative values are set to 0 and the others are multiplied by
//! a factor in each element, so that the tracer mass of the element (density DENS_hyd + DDENS) is kept.
void Tmar(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS);

class TrcAdvect3DHeve {
public:
    //! Fortran atm_dyn_dgm_trcadvect3d_heve_Init.
    explicit TrcAdvect3DHeve(const mesh::MeshBase3D& mesh);

    //! The numerical flux (without the FCT coefficients), the sign of the net flux through the face
    //! of each face node (upw_sign, 1: outward) and the FCT coefficients of QTRC, constant in each
    //! element (Fortran atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef). The density at the stage is
    //! DENS_hyd + (1 - rk_c) DDENS0 + rk_c DDENS, and dt is the time step of the stage.
    //! With disable_limiter, the coefficients are 1. The halo of QTRC must be filled.
    void CalcFctCoef(LocalMeshField3D& fct_coef, BndView numflux, BndView upw_sign, const LocalMeshField3D& QTRC,
                     const MassFluxViews& mflx, const LocalMeshField3D& RHOQ_tp, ConstBndView alph_dens_M,
                     ConstBndView alph_dens_P, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS,
                     const LocalMeshField3D& DDENS0, Real rk_c, Real dt, bool disable_limiter = false);

    //! The tendency of rho q (Np, n >= Ne), e.g. a tendency buffer of TimeIntRK (Fortran
    //! atm_dyn_dgm_trcadvect3d_heve_cal_tend), from the outputs of CalcFctCoef for the same QTRC. The
    //! halo of fct_coef must be filled.
    template <typename ElemOp>
    void CalTend(utility::DeviceView<Real, 2> RHOQ_dt, const LocalMeshField3D& QTRC, const MassFluxViews& mflx,
                 ConstBndView numflux, ConstBndView upw_sign, const LocalMeshField3D& fct_coef,
                 const LocalMeshField3D& RHOQ_tp, const ElemOp& op);

private:
    utility::DualArray<Real> face_int_weight_;  //!< (NfpTot): the nonzero element of FaceIntWeight for each face node
    utility::DualArray<Real> del_flux_, work_, net_outward_flux_;
    utility::DualArray<Real> face_outflux_;  //!< (Nfaces, Ne): the outward flux of each face (OpenACC only)
};

extern template void TrcAdvect3DHeve::CalTend<element::ElementOperationTensorProd3D>(
    utility::DeviceView<Real, 2>, const LocalMeshField3D&, const MassFluxViews&, ConstBndView, ConstBndView,
    const LocalMeshField3D&, const LocalMeshField3D&, const element::ElementOperationTensorProd3D&);
extern template void TrcAdvect3DHeve::CalTend<element::ElementOperationGeneral>(
    utility::DeviceView<Real, 2>, const LocalMeshField3D&, const MassFluxViews&, ConstBndView, ConstBndView,
    const LocalMeshField3D&, const LocalMeshField3D&, const element::ElementOperationGeneral&);

}  // namespace trcadvect3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
