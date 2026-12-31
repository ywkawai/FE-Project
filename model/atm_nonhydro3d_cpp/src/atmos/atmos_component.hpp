/*
 * @par Description
 * The component of the atmosphere (mod_atmos_component of model/atm_nonhydro3d):
 * the settings of PARAM_ATMOS, the mesh, the variables and the processes: the
 * dynamics, the cloud microphysics and macrophysics, the radiation, the surface process, the sub-grid scale turbulence and the
 * turbulence of the planetary boundary layer. The others are not supported.
 *
 * There are no base classes of the components and the processes: a process is a
 * member (std::optional, empty if it is not used), and this class calls them in
 * the order of the Fortran model. See atmos_dyn.hpp for the conventions.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <optional>
#include <string>

#include "atmos/atmos_dyn.hpp"
#include "atmos/atmos_mesh_gm.hpp"
#include "atmos/atmos_mesh_rm.hpp"
#include "atmos/atmos_phy_bl.hpp"
#include "atmos/atmos_phy_mac.hpp"
#include "atmos/atmos_phy_mp.hpp"
#include "atmos/atmos_phy_rd.hpp"
#include "atmos/atmos_phy_sfc.hpp"
#include "atmos/atmos_phy_tb.hpp"
#include "atmos/atmos_vars.hpp"
#include "coupler/coupler.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"

namespace ScaleDG {

class AtmosComponent {
public:
    //! What the program does with the atmosphere.
    enum class Mode {
        Preprocess,  //!< makes the initial data: no time integration, no history and monitor, no processes
        Integration  //!< the time integration (after TimeManagerInit(true) and FileMonitorMeshField::Setup)
    };

    //! The water substances of the atmosphere.
    struct Water {
        FElib::atmosphere::HydrometeorTable hydro;
        std::optional<FElib::cloud::CloudTracers> mp_tracers;   //!< empty without ATMOS_PHY_MP_DO
        std::optional<FElib::cloud::CloudTracers> mac_tracers;  //!< empty without ATMOS_PHY_MAC_DO
    };

    //! Registers the tracers of the atmosphere (Fortran: in setup): those of the scheme MP_TYPE with
    //! ATMOS_PHY_MP_DO or MAC_TYPE with ATMOS_PHY_MAC_DO, otherwise QV with ATMOS_USE_QV. Both programs call it before
    //! UserBase::RegisterTracers, so that the order of the tracers is that of Fortran, and before the
    //! component is made.
    //! @return the argument of the constructor.
    //! @throws std::invalid_argument with both ATMOS_PHY_MP_DO and ATMOS_PHY_MAC_DO.
    static Water RegisterTracers(const std::string& conf);

    //! Fortran setup and setup_vars.
    //! @param water the result of RegisterTracers.
    //! @param restart the main restart file; must outlive the component.
    //! @throws std::invalid_argument for an unsupported setting.
    AtmosComponent(const FElib::common::ProcContext& proc, const std::string& conf, const Water& water,
                   FElib::file::FileRestartMeshField& restart, Mode mode);
    AtmosComponent(const AtmosComponent&) = delete;
    AtmosComponent& operator=(const AtmosComponent&) = delete;

    FElib::common::TimeManagerComponent& TimeManager() noexcept { return tm_; }
    AtmosMesh& Mesh() noexcept { return *mesh_; }
    const AtmosMesh& Mesh() const noexcept { return *mesh_; }
    //! The mesh of the regional or global mode.
    //! @throws std::invalid_argument if ATMOS_MESH_TYPE is the other.
    const AtmosMeshRM& MeshRM() const;
    const AtmosMeshGM& MeshGM() const;
    AtmosVars& Vars() noexcept { return vars_; }
    //! The surface process; null without ATMOS_PHY_SF_DO.
    AtmosPhySfc* PhySfc() noexcept { return phy_sfc_ ? &*phy_sfc_ : nullptr; }
    //! The history output of the mesh.
    //! @throws std::bad_optional_access in the preprocess.
    const FElib::file::FileHistoryMeshField& Hist() const { return hist_.value(); }

    //! Reads the restart data and sets the state of the processes.
    void ReadRestart();
    //! Sets the hydrostatic state of the dynamical core again. The user part calls it after it changes PRES_hyd_REF of
    //! AtmosVars (0 after ReadRestart), whose horizontal gradient is subtracted from that of PRES_hyd.
    void UpdateHydrostaticState();
    //! Writes the restart data at the current time. Each of the three is called for all the components in the
    //! file before the next one.
    void WriteRestartPrep();
    void WriteRestart();
    void WriteRestartPost();
    //! Sets the tendencies of the physics to zero, and prepares the variables which the processes
    //! of the physics refer to (Fortran calc_tendency). The processes add their tendencies here,
    //! and the user part after it.
    //! @param force whether all the processes calculate their tendencies, whatever their time
    //!        steps are (after the restart data are read).
    //! With the coupler, the surface process and the boundary layer are left to CalcTendencyFromSfcFlux.
    void CalcTendency(bool force);

    //! For the coupler: the temperature, the albedo and the fluxes of the surface are those of the ocean, instead of
    //! those of the surface process. Call it once before ReadRestart.
    //! @throws std::invalid_argument without the surface process, the radiation or QV, which the ocean needs.
    void SetCoupled();
    //! Gives the present state to the coupler (Fortran set_surface). @param countup see Coupler::PutAtm.
    void PutState(Coupler& cpl, bool countup);
    //! Gets the state of the surface from the coupler (Fortran get_surface).
    void GetSurface(Coupler& cpl);
    //! The tendencies of the surface process and the boundary layer, after GetSurface. They are added to those of
    //! CalcTendency.
    //! @param force see CalcTendency.
    void CalcTendencyFromSfcFlux(bool force);

    //! One step of the atmosphere: the processes to be done at this step, and the range check.
    void Update();
    //! Puts the history items.
    void History();
    //! Puts the monitor items.
    void Monitor();

private:
    void CalcTendencyBl(bool force);

    FElib::common::ProcContext proc_;
    bool coupled_ = false;
    std::string mesh_type_;  // ATMOS_MESH_TYPE; set, as do_phy_*_, when the parameters of tm_ are read
    bool do_phy_rd_ = false, do_phy_sfc_ = false, do_phy_tb_ = false, do_phy_bl_ = false;
    FElib::common::TimeManagerComponent tm_;
    std::unique_ptr<AtmosMesh> mesh_;
    AtmosVars vars_;
    std::optional<FElib::file::FileHistoryMeshField> hist_;
    std::optional<AtmosDyn> dyn_;
    std::optional<AtmosPhyMp> phy_mp_;    // empty without ATMOS_PHY_MP_DO
    std::optional<AtmosPhyMac> phy_mac_;  // empty without ATMOS_PHY_MAC_DO
    std::optional<AtmosPhyRdVars> phy_rd_vars_;  // empty without ATMOS_PHY_RD_DO; also made in the preprocess
    std::optional<AtmosPhyRd> phy_rd_;    // empty without ATMOS_PHY_RD_DO; used with phy_sfc_; refers to phy_rd_vars_
    std::optional<AtmosPhySfc> phy_sfc_;  // empty without ATMOS_PHY_SF_DO
    std::optional<AtmosPhyTb> phy_tb_;    // empty without ATMOS_PHY_TB_DO; refers to dyn_
    std::optional<AtmosPhyBl> phy_bl_;    // empty without ATMOS_PHY_BL_DO
};

}  // namespace ScaleDG
