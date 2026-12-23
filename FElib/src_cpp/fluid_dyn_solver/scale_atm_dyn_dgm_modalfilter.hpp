/*
 * @par Description
 * Modal filter applied to the prognostic variables of the atmospheric dynamical
 * cores (DGM). Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.F90
 * (atm_dyn_dgm_modalfilter_apply).
 *
 * The filter itself is an element::ModalFilter3DTensorProd or
 * element::ModalFilter3DGeneral built by the caller with its parameters (the
 * Fortran driver sets it up in the element operator: Setup_ModalFilter).
 *
 * Data: the fields stay on the device; the interior elements [0, Ne) of each
 * variable are filtered with kernels on queue kQueueDefault, and Apply returns
 * after they complete.
 *
 * Differences from the Fortran version:
 *  - AtmDynModalFilter keeps the work arrays (Fortran: automatic arrays, and
 *    on the GPU a driver object created at every call) and grows them on demand.
 *  - The variables are filtered one by one (Fortran: ModalFilter_var5, five at
 *    once); the results are the same up to rounding.
 * Not ported yet: atm_dyn_dgm_tracer_modalfilter_apply (tracer advection, after S4).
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

private:
    void Reserve(std::size_t n);

    utility::DualArray<Real> in_, out_, work_;
};

extern template void AtmDynModalFilter::Apply<element::ModalFilter3DTensorProd>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DTensorProd&, bool);
extern template void AtmDynModalFilter::Apply<element::ModalFilter3DGeneral>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DGeneral&, bool);

}  // namespace fluid_dyn_solver
}  // namespace FElib
