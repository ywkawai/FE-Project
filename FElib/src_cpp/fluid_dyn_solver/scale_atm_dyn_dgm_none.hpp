/*
 * @par Description
 * The "scheme" of the nonhydrostatic dynamical core which skips the dynamical process: the tendencies
 * are only those of the physical processes (EQS_TYPE NONE), e.g. to test a physical process.
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_none.F90.
 *
 * Differences from the Fortran version:
 *  - EXNER in the term of the heating is PRES / (Rtot * RHOT) instead of (PRES / PRES00)^(Rtot / CPtot), as in
 *    RhotHeve; they are the same for the pressure calculated from RHOT.
 *  - The arguments that cal_tend does not use are left out.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

class NoDynamics {
public:
    //! The tendencies over the interior elements of one local mesh, with the same arguments as the schemes of the
    //! dynamical core. elem_op is not used. The arguments are checked by the driver.
    //! The kernel is asynchronous (queue kQueueDefault).
    template <typename ElemOp>
    void CalTend(const TendViews& dt, const TendInput& input, const ElemOp& /*elem_op*/) const
    {
        AssignPhyTend(dt, input);
    }

private:
    static void AssignPhyTend(const TendViews& dt, const TendInput& input);
};

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
