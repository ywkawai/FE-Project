/*
 * @par Description
 * The dynamics of the atmosphere (mod_atmos_dyn of model/atm_nonhydro3d): the
 * settings of PARAM_ATMOS_DYN, PARAM_ATMOS_DYN_MODALFILTER, PARAM_ATMOS_DYN_BND and
 * PARAM_ATMOS_DYN_CORIOLIS, and the driver of the dynamical core.
 *
 * Conventions for a process of the atmosphere (there is no base class):
 *  - The names of the member functions are common to the processes: CalcTendency
 *    adds the tendencies, Update advances the variables. A process has only
 *    those it needs.
 *  - A process does not refer to another process: AtmosComponent passes what it needs.
 *  - The tendencies are added to those of AtmosVars (PhyTends).
 *  - The constructor registers the time step to the TimeManagerComponent.
 *
 * The numerical diffusion, the sponge layer, ONLY_TRACERADV and HIDE_MPI_COMM are not supported (std::invalid_argument).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_mesh_rm.hpp"
#include "atmos/atmos_vars.hpp"
#include "felib/common.hpp"
#include "felib/meshfield.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"

namespace ScaleDG {

class AtmosDyn {
public:
    //! @param mesh mesh; must outlive the object.
    //! @param tm the time manager of the atmosphere, to which the process ATMOS_DYN is added.
    AtmosDyn(const FElib::common::ProcContext& proc, const AtmosMeshRM& mesh, const std::string& conf,
             FElib::common::TimeManagerComponent& tm);
    AtmosDyn(const AtmosDyn&) = delete;
    AtmosDyn& operator=(const AtmosDyn&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Sets the hydrostatic state of the dynamical core. Call it after the restart data are read.
    void SetHydrostaticState(AtmosVars& vars);
    //! One step of the dynamical core.
    void Update(AtmosVars& vars);

private:
    int tm_process_id_;  // the first: the step of the driver is that of the process
    FElib::data::MeshField2D coriolis_;
    FElib::fluid_dyn_solver::AtmDynDGMDriverNonhydro3D driver_;
};

}  // namespace ScaleDG
