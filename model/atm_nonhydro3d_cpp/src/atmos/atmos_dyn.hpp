/*
 * @par Description
 * The dynamics of the atmosphere (mod_atmos_dyn of model/atm_nonhydro3d): the
 * settings of PARAM_ATMOS_DYN, PARAM_ATMOS_DYN_MODALFILTER,
 * PARAM_ATMOS_DYN_TRACER_MODALFILTER, PARAM_ATMOS_DYN_NUMDIFF, PARAM_ATMOS_DYN_BND and
 * PARAM_ATMOS_DYN_CORIOLIS, the drivers of the dynamical core and of the tracer
 * advection, and the numerical diffusion. The tracers are those of AtmosVars, registered before it is made.
 *
 * Conventions for a process of the atmosphere (there is no base class):
 *  - The names of the member functions are common to the processes: CalcTendency
 *    adds the tendencies, Update advances the variables. A process has only
 *    those it needs.
 *  - A process does not refer to another process: AtmosComponent passes what it needs.
 *  - The tendencies are added to those of AtmosVars (PhyTends).
 *  - The constructor registers the time step to the TimeManagerComponent.
 *
 * As in Fortran, the pressure PRES is not updated after the numerical diffusion. The
 * dynamical core calculates it from the prognostic variables at the next step, so only
 * the diagnostic variables made from PRES (T, PT, PT_diff, PRES_diff, ENGI, ENGT) do
 * not include the change of the pressure by the diffusion of the last step.
 *
 * The sponge layer and HIDE_MPI_COMM are not supported
 * (std::invalid_argument). ONLY_TRACERADV_FLAG without a tracer also throws (Fortran does nothing).
 *
 * On the global mesh, the tracers and the numerical diffusion are not supported yet
 * (std::invalid_argument). As in Fortran, the global dynamical core has the Coriolis force
 * of the sphere with CONST_OHM, whatever PARAM_ATMOS_DYN_CORIOLIS is.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <optional>
#include <string>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "felib/common.hpp"
#include "felib/meshfield.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_numdiff.hpp"

namespace ScaleDG {

class AtmosDyn {
public:
    //! @param mesh mesh; must outlive the object.
    //! @param tm the time manager of the atmosphere, to which the process ATMOS_DYN is added.
    AtmosDyn(const FElib::common::ProcContext& proc, const AtmosMesh& mesh, const std::string& conf,
             FElib::common::TimeManagerComponent& tm);
    AtmosDyn(const AtmosDyn&) = delete;
    AtmosDyn& operator=(const AtmosDyn&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Sets the hydrostatic state of the dynamical core. Call it after the restart data are read.
    void SetHydrostaticState(AtmosVars& vars);
    //! One step of the dynamical core (not with ONLY_TRACERADV_FLAG), of the tracers and, with
    //! NUMDIFF_FLAG, of the numerical diffusion.
    void Update(AtmosVars& vars);

private:
    int tm_process_id_;  // the first three are set when the parameters of driver_ are read
    FElib::fluid_dyn_solver::DriverTrcAdv3DParams trc_params_;
    std::optional<FElib::fluid_dyn_solver::NumdiffParams> numdiff_params_;  // empty without NUMDIFF_FLAG
    FElib::data::MeshField2D coriolis_;
    FElib::fluid_dyn_solver::AtmDynDGMDriverNonhydro3D driver_;
    std::optional<FElib::fluid_dyn_solver::AtmDynDGMDriverTrcAdv3D> trc_driver_;  // empty without tracers
    std::optional<FElib::fluid_dyn_solver::AtmDynNumdiff> numdiff_;              // empty without NUMDIFF_FLAG
};

}  // namespace ScaleDG
