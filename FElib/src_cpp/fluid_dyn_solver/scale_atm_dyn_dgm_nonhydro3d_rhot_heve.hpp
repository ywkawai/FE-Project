/*
 * @par Description
 * HEVE (horizontally explicit, vertically explicit) tendencies of the regional
 * nonhydrostatic 3D dynamical core with the mass-weighted potential
 * temperature (DRHOT) as the thermodynamic variable (DGM).
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.F90
 * (Init, cal_tend) and scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux.F90
 * (numflux_get_generalvc with calc_del_flux_elem_generalvc).
 *
 * How to read this module: RhotHeve::CalTend is called at each stage of the Runge-Kutta
 * scheme, and has three parts:
 *   1. CalcDelFlux: the numerical flux at the element boundaries
 *   2. flux:        the fluxes at a node
 *   3. tend:        the tendencies at a node, from the divergence of the fluxes
 * flux and tend are lambdas called by element::FusedDiv, which calculates the divergence
 * between them. The formulas are thus written once for the CPU and the GPU.
 *
 * Data: the fields stay on the device. The halos of the input fields must be filled (the
 * driver exchanges them), because the numerical flux reads the neighboring elements. The
 * tendencies are written in the interior elements [0, Ne) only.
 *
 * Differences from the Fortran version:
 *  - The arguments that cal_tend does not use are left out: PRES_hyd_ref and
 *    CVtot (the numerical flux uses gamma = CPdry / CVdry).
 *  - The derivative matrices Dx, Dy, Dz, Sx, Sy, Sz and Lift are not passed (the
 *    element operator has them).
 *  - The work arrays are kept by RhotHeve and grown on demand, instead of automatic arrays.
 * Not ported: cal_tend_cco and add_bnd_contrib_generalvc (the variant that hides the halo
 * exchange), the GPU variants (cal_tend_gpu*, numflux_gpu; FusedDiv runs on the device
 * instead), the as-is numerical flux and the LMARS flux.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

//! The jump of the numerical flux (Rusanov flux, regional general vertical coordinate)
//! times Fscale / 2 at the face nodes of the interior elements, del_flux (NfpTot, 5, Ne)
//! on the device, in the order of the prognostic variables (kPrgVar*)
//! (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc). The kernel is
//! asynchronous (queue kQueueDefault). The arguments are not checked here: CalTend does it.
//! @tparam kHevi false: HEVE, true: only the explicit part of HEVI (Fortran
//!         atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc). Defined for both.
template <bool kHevi>
void CalcDelFlux(utility::DeviceView<Real, 3> del_flux, const PrgFields& prg, const HydroFields& hyd,
                 const LocalMeshField3D& DPRES);

//! The RHOT HEVE scheme (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_Init/cal_tend/Final).
class RhotHeve {
public:
    //! Fortran Init: checks the face normals of the local meshes of mesh (CheckFaceNormal).
    explicit RhotHeve(const mesh::MeshBase3D& mesh);

    //! The tendencies of the prognostic variables on one local mesh, including those of the
    //! physical processes (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend). It returns after
    //! the kernels complete.
    //! @param dt (out) the arrays that receive the tendencies
    //! @param elem_op ElementOperationTensorProd3D or ElementOperationGeneral
    //! @throws std::invalid_argument if the fields, dt or elem_op do not match the local mesh
    //!         (CheckTendArgs).
    template <typename ElemOp>
    void CalTend(const TendViews& dt, const TendInput& input, const ElemOp& elem_op);

private:
    // Work arrays
    utility::DualArray<Real> del_flux_;   //!< (NfpTot, 5, Ne): the numerical flux
    utility::DualArray<Real> flux_work_;  //!< (Np, 3, 5, Ne): the fluxes (GPU only)
    utility::DualArray<Real> drho_;       //!< (Np, Ne): see FilteredDDENS
};

extern template void RhotHeve::CalTend(const TendViews&, const TendInput&,
                                       const element::ElementOperationTensorProd3D&);
extern template void RhotHeve::CalTend(const TendViews&, const TendInput&, const element::ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
