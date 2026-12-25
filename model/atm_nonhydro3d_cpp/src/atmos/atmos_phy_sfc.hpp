/*
 * @par Description
 * The surface process of the atmosphere (mod_atmos_phy_sfc and mod_atmos_phy_sfc_vars of
 * model/atm_nonhydro3d): the settings of PARAM_ATMOS_PHY_SFC, PARAM_ATMOS_PHY_SF_CONST and
 * PARAM_ATMOS_PHY_SF_SIMPLE, the driver of the schemes, and its 2D variables with their history items
 * (SFC_TEMP, SFC_ALB, SFLX_*). See atmos_dyn.hpp for the conventions of the processes.
 *
 * Differences from the Fortran version:
 *  - The latent heat and water vapor fluxes SFLX_LH and SFLX_QV are 0: they do not act on the dry
 *    atmosphere. ATMOS_PHY_SF_Const_LH, ATMOS_PHY_SF_Const_Ce and ATMOS_PHY_SF_BULK_beta are read, but have
 *    no effect.
 *  - With TIME_DT longer than that of the atmosphere, the tendencies due to the last fluxes are added at every
 *    step (Fortran: only at the steps when the fluxes are calculated).
 *  - The global mesh is not supported (std::invalid_argument), nor is the coupler.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"
#include "surface/scale_atm_phy_sf_dgm_driver.hpp"

namespace ScaleDG {

class AtmosPhySfc {
public:
    //! Registers the process ATMOS_PHY_SFC and the history items.
    //! @param mesh mesh; must outlive the object.
    //! @param tm the time manager of the atmosphere.
    AtmosPhySfc(const AtmosMesh& mesh, const std::string& conf, FElib::common::TimeManagerComponent& tm);
    AtmosPhySfc(const AtmosPhySfc&) = delete;
    AtmosPhySfc& operator=(const AtmosPhySfc&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Calculates the fluxes if is_update, and adds the tendencies due to them to those of vars.
    void CalcTendency(AtmosVars& vars, bool is_update);
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    //! ATMOS_PHY_SF_SVAR_*_ID and ATMOS_PHY_SF_SFLX_*_ID.
    enum SfcVar { SFC_TEMP, SFC_ALB };
    enum SfcFlx { SFLX_MU, SFLX_MV, SFLX_MW, SFLX_SH, SFLX_LH, SFLX_QV };

    int tm_process_id_;
    double sfc_temp_;  // DEFAULT_SFC_TEMP; set, as tm_process_id_, when the parameters of driver_ are read
    FElib::surface::AtmPhySfDGMDriver driver_;
    FElib::model_framework::VarSet2D vars_, flx_;
};

}  // namespace ScaleDG
