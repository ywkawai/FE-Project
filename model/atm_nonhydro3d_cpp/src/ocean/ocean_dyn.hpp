/*
 * @par Description
 * The dynamics of the ocean (mod_ocean_dyn of model/atm_nonhydro3d). EQS_TYPE of PARAM_OCEAN_DYN:
 *  - SLAB: the ocean at rest, heated uniformly in the vertical by the surface heat flux,
 *      d THERM / dt = RHOH / (CV_WATER DWATR),
 *    with the Euler scheme,
 *  - FIXED_INIT_TEMP: the temperature does not change.
 *
 * Differences from the Fortran version:
 *  - The Coriolis parameter (PARAM_OCEAN_DYN_CORIOLIS), which no equation uses, is not calculated.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "felib/common.hpp"
#include "ocean/ocean_vars.hpp"

namespace ScaleDG {

class OceanDyn {
public:
    //! Reads PARAM_OCEAN_DYN and registers the process OCEAN_DYN.
    //! @param hydro the table of the water substances (common::AtmosMoistSetup).
    //! @param tm the time manager of the ocean.
    //! @throws std::invalid_argument for an unknown EQS_TYPE.
    OceanDyn(const std::string& conf, const FElib::atmosphere::HydrometeorTable& hydro,
             FElib::common::TimeManagerComponent& tm);

    //! The ID of the process in the time manager of the ocean.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! One step of the process.
    void Update(OceanVars& vars) const;

private:
    int tm_process_id_ = -1;
    bool slab_ = true;            // EQS_TYPE is SLAB
    double temp_per_heat_ = 0.0;  // the change of the temperature in a step per unit heating [K/(J/m3/s)]
};

}  // namespace ScaleDG
