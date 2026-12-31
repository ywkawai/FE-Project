/*
 * @par Description
 * The surface process of the atmosphere (mod_atmos_phy_sfc and mod_atmos_phy_sfc_vars of
 * model/atm_nonhydro3d): the settings of PARAM_ATMOS_PHY_SFC, PARAM_ATMOS_PHY_SF_CONST and
 * PARAM_ATMOS_PHY_SF_SIMPLE, the driver of the schemes, and its 2D variables with their history items
 * (SFC_TEMP, SFC_ALB, SFLX_*). See atmos_dyn.hpp for the conventions of the processes.
 *
 * With the coupler, the variables are those given by the ocean (Coupler::GetSfc), and only the tendencies due to the
 * fluxes are calculated here.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "coupler/coupler.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"
#include "surface/scale_atm_phy_sf_dgm_driver.hpp"

namespace ScaleDG {

//! PARAM_ATMOS_PHY_SF_SIMPLE.
FElib::surface::SfSimpleParams ReadSfSimpleParams(const std::string& conf);

class AtmosPhySfc {
public:
    //! Registers the process ATMOS_PHY_SFC and the history items.
    //! @param mesh mesh; must outlive the object.
    //! @param hydro the table of the water substances (common::AtmosMoistSetup).
    //! @param tm the time manager of the atmosphere.
    AtmosPhySfc(const AtmosMesh& mesh, const std::string& conf, const FElib::atmosphere::HydrometeorTable& hydro,
                FElib::common::TimeManagerComponent& tm);
    AtmosPhySfc(const AtmosPhySfc&) = delete;
    AtmosPhySfc& operator=(const AtmosPhySfc&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }
    //! The surface temperature [K], DEFAULT_SFC_TEMP unless the user part sets it (also on the device).
    FElib::data::MeshField2D& SfcTemp() { return vars_[SFC_TEMP]; }
    //! The surface albedo for the shortwave radiation, 0 unless the user part sets it (also on the device).
    FElib::data::MeshField2D& SfcAlb() { return vars_[SFC_ALB]; }

    //! Calculates the fluxes if is_update, and adds the tendencies due to them to those of vars.
    //! The latent heat and water vapor fluxes are also calculated without QV, but do not act on the atmosphere.
    void CalcTendency(AtmosVars& vars, bool is_update);
    //! With the coupler: adds the tendencies due to the present fluxes, with that of the vertical momentum.
    void AddCoupledTendency(AtmosVars& vars);
    //! The variables which the ocean gives.
    Coupler::SfcState CoupledState();
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    //! ATMOS_PHY_SF_SVAR_*_ID and ATMOS_PHY_SF_SFLX_*_ID.
    enum SfcVar { SFC_TEMP, SFC_ALB };
    enum SfcFlx { SFLX_MU, SFLX_MV, SFLX_MW, SFLX_SH, SFLX_LH, SFLX_QV };

    //! Adds the tendencies due to the present fluxes, except that of the vertical momentum.
    void AddTendencies(AtmosVars& vars);

    int tm_process_id_;
    double sfc_temp_;  // DEFAULT_SFC_TEMP; set, as tm_process_id_, when the parameters of driver_ are read
    FElib::surface::AtmPhySfDGMDriver driver_;
    FElib::model_framework::VarSet2D vars_, flx_;
};

}  // namespace ScaleDG
