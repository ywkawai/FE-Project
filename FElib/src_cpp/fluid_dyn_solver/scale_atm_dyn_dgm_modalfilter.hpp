/*
 * @par Description
 * Modal filter applied to the prognostic variables of the atmospheric dynamical
 * cores (DGM). Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.F90
 * (atm_dyn_dgm_modalfilter_apply, atm_dyn_dgm_tracer_modalfilter_apply).
 *
 * The filter itself is an element::ModalFilter3DTensorProd or
 * element::ModalFilter3DGeneral built by the caller with its parameters (the
 * Fortran driver sets it up in the element operator: Setup_ModalFilter).
 *
 * Data: the fields stay on the device; the interior elements [0, Ne) of each
 * variable are filtered with kernels on queue kQueueDefault, and Apply returns
 * after they complete. On the host (built without OpenACC) the elements are
 * filtered one by one, all the variables of an element in a row.
 *
 * Differences from the Fortran version:
 *  - AtmDynModalFilter keeps the work arrays (Fortran: automatic arrays, and
 *    on the GPU a driver object created at every call) and grows them on demand.
 *  - On the device, the variables are filtered one by one (Fortran:
 *    ModalFilter_var5, five at once); the results are the same up to rounding.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "data/scale_localmeshfield_base.hpp"
#include "element/scale_element_operation.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using data::LocalMeshField3D;
using Real = double;

class AtmDynModalFilter {
public:
    //! Applies the filter to DDENS, MOMX, MOMY, MOMZ and THERM on one local mesh
    //! (Fortran atm_dyn_dgm_modalfilter_apply). With do_weight_gsqrt, Gsqrt * q is
    //! filtered and divided by Gsqrt (the driver uses this).
    //! @throws std::invalid_argument if the fields are not kNodesVal fields on one
    //!         local mesh, or the filter does not match the element.
    template <typename Filter>
    void Apply(LocalMeshField3D& DDENS, LocalMeshField3D& MOMX, LocalMeshField3D& MOMY, LocalMeshField3D& MOMZ,
               LocalMeshField3D& THERM, const Filter& filter, bool do_weight_gsqrt);

    //! Applies the filter to a tracer (mixing ratio) on one local mesh (Fortran
    //! atm_dyn_dgm_tracer_modalfilter_apply): rho q becomes rho_new q_avg + MF[rho (q - q_avg)] (weighted with
    //! Gsqrt), where rho = DENS_hyd + DDENS0 and rho_new = DENS_hyd + DDENS are the densities before and after the
    //! modal filter of the dynamical core, and q_avg is the mean of q over the nodes of the element with the LGL
    //! weights. The output is the mixing ratio to rho. A uniform tracer stays uniform (after the conversion to
    //! rho_new) and the tracer mass is kept, also if the filters of the tracers and the density differ.
    //! @throws std::invalid_argument as Apply.
    template <typename Filter>
    void ApplyTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS0,
                     const LocalMeshField3D& DDENS, const Filter& filter);
    //! ApplyTracer for the case that only the density is filtered (MF is the identity; Fortran: apply_filter = .false.).
    void AdjustTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS0,
                      const LocalMeshField3D& DDENS);

private:
    void Reserve(std::size_t n);

    // on the device only
    utility::DualArray<Real> in_, out_, work_;
    utility::DualArray<Real> ref_;  //!< ApplyTracer: the part that is not filtered
};

extern template void AtmDynModalFilter::Apply<element::ModalFilter3DTensorProd>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DTensorProd&, bool);
extern template void AtmDynModalFilter::Apply<element::ModalFilter3DGeneral>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DGeneral&, bool);
extern template void AtmDynModalFilter::ApplyTracer<element::ModalFilter3DTensorProd>(
    LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ModalFilter3DTensorProd&);
extern template void AtmDynModalFilter::ApplyTracer<element::ModalFilter3DGeneral>(
    LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ModalFilter3DGeneral&);

}  // namespace fluid_dyn_solver
}  // namespace FElib
