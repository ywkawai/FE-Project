/*
 * @par Description
 * HEVE (horizontally explicit, vertically explicit) tendencies of the regional
 * nonhydrostatic 3D dynamical core with the mass-weighted potential
 * temperature (DRHOT) as the thermodynamic variable (DGM).
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.F90
 * (Init, cal_tend) and scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux.F90
 * (numflux_get_generalvc with calc_del_flux_elem_generalvc, check_facenormal).
 *
 * The volume terms and the lift of the numerical flux are fused in one
 * element::FusedDiv: the fluxes and the tendencies at a node are written once
 * for the host and the device (as bench_heve_tend, which compares them with the
 * Fortran CPU and GPU kernels).
 *
 * Data: the fields stay on the device. CalTend reads the device arrays of the
 * fields (DeviceData().val; the host arrays without OpenACC) and writes the
 * tendencies over the interior elements [0, Ne), with kernels on queue
 * kQueueDefault, and returns after they complete. The prognostic variables,
 * DPRES and the hydrostatic and metric fields are read in the halo through
 * VMapP, so their halos must be filled (the driver exchanges them).
 *
 * Differences from the Fortran version:
 *  - The arguments that cal_tend does not use are left out: PRES_hyd_ref and
 *    CVtot (the numerical flux uses gamma = CPdry / CVdry).
 *  - The element operator is the owner (ElementOperationTensorProd3D or
 *    ElementOperationGeneral) instead of class(ElementOperationBase3D), and the
 *    derivative matrices Dx, Dy, Dz, Sx, Sy, Sz and Lift are not passed (the
 *    operator has them).
 *  - CheckFaceNormal throws std::runtime_error instead of PRC_abort.
 *  - The work arrays (the boundary flux, and the fluxes of FusedDiv on the
 *    device, or the filtered DDENS for ElementOperationGeneral on the host) are
 *    kept by RhotHeve and grown on demand, instead of automatic
 *    arrays.
 * Not ported yet: cal_tend_cco and add_bnd_contrib_generalvc (the variant that
 * hides the halo exchange; with the driver, S4), the GPU variants
 * (cal_tend_gpu*, numflux_gpu; FusedDiv runs on the device instead), the
 * as-is and generalhvc numerical fluxes (global domain) and the LMARS flux.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "data/scale_localmeshfield_base.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using data::LocalMeshField2D;
using data::LocalMeshField3D;
using Real = double;

//! Checks that the normal vectors of the face nodes are (nx, ny, 0) on the lateral
//! faces and (0, 0, nz) on the top and bottom faces, up to 1e-10 relative to the
//! largest component (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_check_facenormal;
//! the assumption of the numerical flux, which removes the zero terms).
//! @throws std::runtime_error if a component that should be zero is larger.
void CheckFaceNormal(const mesh::LocalMesh3D& lmesh);
void CheckFaceNormal(const mesh::MeshBase3D& mesh);

//! The jump of the numerical flux (Rusanov flux, regional general vertical coordinate)
//! times Fscale / 2 at the face nodes of the interior elements, del_flux (NfpTot, 5, Ne)
//! on the device, in the order of the prognostic variables (kPrgVar*)
//! (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc). The kernel is
//! asynchronous (queue kQueueDefault).
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local
//!         mesh or del_flux has another shape.
void GetEbndFlux(utility::DeviceView<Real, 3> del_flux, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                 const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                 const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& THERM_hyd);

//! The arrays that receive the tendencies: (Np, n) device views with n >= Ne of the
//! local mesh, e.g. the tendency buffers of TimeIntRK<2> (TendBufEx; (Np, NeA)) or
//! the val of fields. Only the interior elements [0, Ne) are written.
struct TendViews {
    utility::DeviceView<Real, 2> DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt;
};

//! The RHOT HEVE scheme (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_Init/cal_tend/Final).
class RhotHeve {
public:
    //! Fortran Init: checks the face normals of the local meshes of mesh (CheckFaceNormal).
    explicit RhotHeve(const mesh::MeshBase3D& mesh);

    //! The tendencies of the prognostic variables, with the numerical flux at the
    //! element boundaries (through Lift) and the tendencies of physical processes
    //! (DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp and the heating RHOH_p), on one
    //! local mesh (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend). CORIOLIS is a 2D
    //! field on the local mesh of the horizontal plane (LcMesh2D()).
    //! @throws std::invalid_argument if the 3D fields are not kNodesVal fields on one
    //!         local mesh, CORIOLIS is not on its 2D local mesh, or op does not match
    //!         the element.
    template <typename ElemOp>
    void CalTend(LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                 LocalMeshField3D& MOMZ_dt, LocalMeshField3D& RHOT_dt, const LocalMeshField3D& DDENS,
                 const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                 const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd,
                 const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd,
                 const LocalMeshField2D& CORIOLIS, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot,
                 const LocalMeshField3D& DPhydDx, const LocalMeshField3D& DPhydDy, const LocalMeshField3D& DENS_tp,
                 const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp, const LocalMeshField3D& MOMZ_tp,
                 const LocalMeshField3D& RHOT_tp, const LocalMeshField3D& RHOH_p, const ElemOp& op);

    //! The same, with the tendencies written into the arrays of dt (e.g. the
    //! tendency buffers of TimeIntRK, as the Fortran driver passes tend_buf2D_ex),
    //! which saves the copy from tendency fields.
    //! @throws std::invalid_argument as above, or if a view of dt is not (Np, n >= Ne).
    template <typename ElemOp>
    void CalTend(const TendViews& dt, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                 const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                 const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& THERM_hyd, const LocalMeshField2D& CORIOLIS, const LocalMeshField3D& Rtot,
                 const LocalMeshField3D& CPtot, const LocalMeshField3D& DPhydDx, const LocalMeshField3D& DPhydDy,
                 const LocalMeshField3D& DENS_tp, const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                 const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp, const LocalMeshField3D& RHOH_p,
                 const ElemOp& op);

private:
    //! Grows the work arrays to del_flux (NfpTot, 5, Ne) and, if use_work, the fluxes (Np, 3, 5, Ne).
    void Reserve(std::size_t np, std::size_t nfptot, std::size_t ne, bool use_work);

    utility::DualArray<Real> del_flux_;
    utility::DualArray<Real> work_;
    utility::DualArray<Real> drho_;  //< (Np, Ne): VFilterPM1 of DDENS (only the general operator on the host)
};

extern template void RhotHeve::CalTend<element::ElementOperationTensorProd3D>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ElementOperationTensorProd3D&);
extern template void RhotHeve::CalTend<element::ElementOperationGeneral>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ElementOperationGeneral&);
extern template void RhotHeve::CalTend<element::ElementOperationTensorProd3D>(
    const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const element::ElementOperationTensorProd3D&);
extern template void RhotHeve::CalTend<element::ElementOperationGeneral>(
    const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const element::ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
