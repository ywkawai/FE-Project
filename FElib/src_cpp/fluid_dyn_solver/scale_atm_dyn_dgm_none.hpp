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

struct NoDynamics {
    //! The tendencies over the interior elements of one local mesh, for DRHOT and the pressure PRES_hyd + DPRES.
    //! The fields are on one local mesh, and the views of dt are (Np, n >= Ne) (checked by the driver).
    //! The kernel is asynchronous (queue kQueueDefault).
    void CalTend(const TendViews& dt, const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES,
                 const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd, const LocalMeshField3D& Rtot,
                 const LocalMeshField3D& CPtot, const LocalMeshField3D& DENS_tp, const LocalMeshField3D& MOMX_tp,
                 const LocalMeshField3D& MOMY_tp, const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                 const LocalMeshField3D& RHOH_p) const;
};

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
