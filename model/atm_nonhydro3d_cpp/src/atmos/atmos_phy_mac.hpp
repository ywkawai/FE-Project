/*
 * @par Description
 * The cloud macrophysics of the atmosphere (mod_atmos_phy_mac and mod_atmos_phy_mac_vars of
 * model/atm_nonhydro3d): the settings of PARAM_ATMOS_PHY_MAC, the driver of the scheme, and its variables with
 * their history items (MAC_*_t, MAC_RHOH, MAC_EVAPORATE, MAC_SFLX_*). See atmos_dyn.hpp for the conventions of the
 * processes.
 *
 * Differences from the Fortran version:
 *  - Only LSCOND is supported, without the evaporation of the precipitation: evap_precip, whose default value is
 *    .true. as in Fortran, must be set to .false. with do_precipitation (std::invalid_argument).
 *  - The filters of the tendencies (PostGLFilter_Type, PostModalFilter_ALPHA_*) are not supported
 *    (std::invalid_argument).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "cloud/scale_atm_phy_mac_dgm_driver.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"

namespace ScaleDG {

class AtmosPhyMac {
public:
    //! Registers the process ATMOS_phy_mac and the history items.
    //! @param mesh mesh; must outlive the object.
    //! @param hydro the table of the water substances (common::AtmosMoistSetup).
    //! @param tracers the tracers of the scheme (cloud::RegistMacTracers).
    //! @param tm the time manager of the atmosphere.
    AtmosPhyMac(const AtmosMesh& mesh, const std::string& conf, const FElib::atmosphere::HydrometeorTable& hydro,
                const FElib::cloud::CloudTracers& tracers, FElib::common::TimeManagerComponent& tm);
    AtmosPhyMac(const AtmosPhyMac&) = delete;
    AtmosPhyMac& operator=(const AtmosPhyMac&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Calculates the tendencies and the precipitation if is_update, and adds the tendencies to those of vars.
    //! The precipitation is set to vars (AtmosVars::SetPrecipitation).
    void CalcTendency(AtmosVars& vars, bool is_update);
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    //! ATMOS_PHY_MAC_*_ID; the tendencies of rho q follow.
    enum Tend { DENS_t, MOMX_t, MOMY_t, MOMZ_t, RHOT_t, RHOH, EVAPORATE, kTendNum1 };
    //! ATMOS_PHY_MAC_AUX2D_*_ID.
    enum Aux2D { SFLX_RAIN, SFLX_SNOW, SFLX_ENGI };

    static std::vector<FElib::data::VariableInfo> TendInfo(const FElib::cloud::CloudTracers& tracers);

    int tm_process_id_;  // set when the parameters of driver_ are read
    FElib::cloud::CloudTracers tracers_;
    FElib::cloud::AtmPhyMacDGMDriver driver_;
    FElib::model_framework::VarSet3D tends_;
    FElib::model_framework::VarSet2D sflx_;
};

}  // namespace ScaleDG
