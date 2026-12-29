/*
 * @par Description
 * The cloud microphysics of the atmosphere (mod_atmos_phy_mp and mod_atmos_phy_mp_vars of
 * model/atm_nonhydro3d): the settings of PARAM_ATMOS_PHY_MP, the driver of the schemes, and its variables with
 * their history items (MP_*_t, MP_RHOH, mp_EVAPORATE, MP_SFLX_*, Vterm_*). See atmos_dyn.hpp for the conventions
 * of the processes.
 *
 * Differences from the Fortran version:
 *  - The schemes other than KESSLER, TOMITA08 and LSCOND, and the filters of the tendencies
 *    (PostGLFilter_Type, PostModalFilter_ALPHA_*) are not supported (std::invalid_argument).
 *  - ntmax_sedimentation has no effect for LSCOND (see cloud::CondensateRemoval).
 *  - do_negative_fixer, max_term_vel and cldfrac_threshold have no effect, as in Fortran; there is a warning
 *    (standard output) if they are given. The negative fixer of the dynamical core is always used.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "cloud/scale_atm_phy_mp_dgm_driver.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"

namespace ScaleDG {

class AtmosPhyMp {
public:
    //! Registers the process ATMOS_PHY_MP and the history items.
    //! @param mesh mesh; must outlive the object.
    //! @param hydro the table of the water substances (common::AtmosMoistSetup).
    //! @param tracers the tracers of the scheme (cloud::RegistMpTracers).
    //! @param tm the time manager of the atmosphere.
    AtmosPhyMp(const AtmosMesh& mesh, const std::string& conf, const FElib::atmosphere::HydrometeorTable& hydro,
               const FElib::cloud::MpTracers& tracers, FElib::common::TimeManagerComponent& tm);
    AtmosPhyMp(const AtmosPhyMp&) = delete;
    AtmosPhyMp& operator=(const AtmosPhyMp&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Calculates the tendencies and the precipitation if is_update, and adds the tendencies to those of vars.
    //! The precipitation is set to vars (AtmosVars::SetPrecipitation).
    void CalcTendency(AtmosVars& vars, bool is_update);
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    //! ATMOS_PHY_MP_*_ID; the tendencies of rho q follow.
    enum Tend { DENS_t, MOMX_t, MOMY_t, MOMZ_t, RHOT_t, RHOH, EVAPORATE, kTendNum1 };
    //! ATMOS_PHY_MP_AUX2D_*_ID.
    enum Aux2D { SFLX_RAIN, SFLX_SNOW, SFLX_ENGI };

    static std::vector<FElib::data::VariableInfo> TendInfo(const FElib::cloud::MpTracers& tracers);

    int tm_process_id_;  // set when the parameters of driver_ are read
    FElib::cloud::MpTracers tracers_;
    FElib::cloud::AtmPhyMpDGMDriver driver_;
    FElib::model_framework::VarSet3D tends_;
    FElib::model_framework::VarSet2D sflx_;
    std::vector<int> vterm_hist_id_;  // of the hydrometeors; > 0 if it is requested
};

}  // namespace ScaleDG
