/*
 * @par Description
 * The component of the ocean (mod_ocean_component of model/atm_nonhydro3d): the settings of PARAM_OCEAN, the
 * mesh, the variables, the dynamics and the surface fluxes. See atmos_component.hpp for the conventions.
 *
 * The ocean calculates the surface fluxes on its mesh from the state of the air (OceanVars::AtmVars), with
 * constant bulk coefficients.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <optional>
#include <string>

#include "felib/common.hpp"
#include "felib/file.hpp"
#include "ocean/ocean_dyn.hpp"
#include "ocean/ocean_mesh.hpp"
#include "ocean/ocean_vars.hpp"
#include "surface/scale_atm_phy_sf_simple_2d.hpp"

namespace ScaleDG {

//! PARAM_OCEAN (the defaults are those of Fortran).
struct OceanParams {
    bool ACTIVATE_FLAG = false;
    std::optional<double> dt, dt_restart;  //!< TIME_DT and TIME_DT_RESTART [s]
    std::string OCEAN_MESH_TYPE = "REGIONAL";
    bool OCEAN_DYN_DO = true;
};
OceanParams ReadOceanParams(const std::string& conf);

class OceanComponent {
public:
    //! What the program does with the ocean, see AtmosComponent.
    enum class Mode { Preprocess, Integration };

    //! Fortran setup and setup_vars. Call it only if prm.ACTIVATE_FLAG, after the atmosphere is made.
    //! @param hydro the table of the water substances (common::AtmosMoistSetup).
    //! @param restart the main restart file; must outlive the component.
    //! @throws std::invalid_argument for an unsupported setting.
    OceanComponent(const FElib::common::ProcContext& proc, const std::string& conf, const OceanParams& prm,
                   const FElib::atmosphere::HydrometeorTable& hydro, FElib::file::FileRestartMeshField& restart,
                   Mode mode);
    OceanComponent(const OceanComponent&) = delete;
    OceanComponent& operator=(const OceanComponent&) = delete;

    FElib::common::TimeManagerComponent& TimeManager() noexcept { return tm_; }
    const OceanMesh& Mesh() const noexcept { return mesh_; }
    OceanVars& Vars() noexcept { return vars_; }

    void ReadRestart() { vars_.ReadRestart(); }
    //! Writes the restart data at the current time. Each of the three is called for all the components in the
    //! file before the next one.
    void WriteRestartPrep() { vars_.WriteRestartPrep(proc_.comm); }
    void WriteRestart() { vars_.WriteRestart(); }
    void WriteRestartPost() { vars_.WriteRestartPost(); }
    //! Calculates the surface fluxes and the heating from the state of the air.
    void CalcTendency();
    //! One step of the ocean: the dynamics, if it is to be done at this step, and SFC_TEMP.
    void Update();
    //! Puts the history items.
    void History() const;
    //! Puts the monitor items.
    void Monitor() const { vars_.Monitor(); }

private:
    //! The heating RHOH: the net downward heat flux at the surface divided by the depth.
    void CalcHeating();

    FElib::common::ProcContext proc_;
    FElib::common::TimeManagerComponent tm_;
    OceanMesh mesh_;
    OceanVars vars_;
    FElib::surface::SfSimpleFlux2D sfc_flux_;
    std::optional<FElib::file::FileHistoryMeshField> hist_;  // empty in the preprocess
    std::optional<OceanDyn> dyn_;                            // empty in the preprocess and without OCEAN_DYN_DO
};

}  // namespace ScaleDG
