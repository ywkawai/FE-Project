/*
 * @par Description
 * See atmos_component.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_component.hpp"

#include <stdexcept>

#include "cloud/scale_cbind_atm_phy_mac.hpp"
#include "cloud/scale_cbind_atm_phy_mp.hpp"

namespace ScaleDG {

using namespace FElib;
using common::Const;
using common::ProfScope;
using common::ReadNamelist;

namespace {

//! PARAM_ATMOS: checks the flags, and makes the time manager of the component.
//! @param mesh_type (out) ATMOS_MESH_TYPE
//! @param do_phy_rd (out) ATMOS_PHY_RD_DO
//! @param do_phy_sfc (out) ATMOS_PHY_SF_DO
//! @param do_phy_tb (out) ATMOS_PHY_TB_DO
//! @param do_phy_bl (out) ATMOS_PHY_BL_DO
common::TimeManagerComponent ReadAtmosParams(const std::string& conf, AtmosComponent::Mode mode,
                                             std::string& mesh_type, bool& do_phy_rd, bool& do_phy_sfc,
                                             bool& do_phy_tb, bool& do_phy_bl)
{
    const double undef = Const().UNDEF8;
    bool ACTIVATE_FLAG = true, ATMOS_DYN_DO = true;
    double TIME_DT = undef, TIME_DT_RESTART = undef;
    std::string TIME_DT_UNIT = "SEC", TIME_DT_RESTART_UNIT = "SEC", ATMOS_MESH_TYPE = "REGIONAL";
    bool ATMOS_PHY_SF_DO = false, ATMOS_PHY_TB_DO = false, ATMOS_PHY_MP_DO = false, ATMOS_PHY_MAC_DO = false,
         ATMOS_PHY_RD_DO = false, ATMOS_PHY_CP_DO = false, ATMOS_PHY_BL_DO = false, ATMOS_USE_QV = false;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS",
                 {NML(ACTIVATE_FLAG), NML(TIME_DT), NML(TIME_DT_UNIT), NML(TIME_DT_RESTART), NML(TIME_DT_RESTART_UNIT),
                  NML(ATMOS_MESH_TYPE), NML(ATMOS_DYN_DO), NML(ATMOS_PHY_SF_DO), NML(ATMOS_PHY_TB_DO),
                  NML(ATMOS_PHY_MP_DO), NML(ATMOS_PHY_MAC_DO), NML(ATMOS_PHY_RD_DO), NML(ATMOS_PHY_CP_DO),
                  NML(ATMOS_PHY_BL_DO), NML(ATMOS_USE_QV)},
                 "AtmosComponent_setup");
#undef NML
    if (!ACTIVATE_FLAG || !ATMOS_DYN_DO || ATMOS_PHY_CP_DO) {
        throw std::invalid_argument("PARAM_ATMOS: only the dynamics, the cloud microphysics and macrophysics, the "
                                    "radiation, the surface process, the turbulence and the boundary layer are "
                                    "supported");
    }
    if (ATMOS_PHY_RD_DO && !ATMOS_PHY_SF_DO) {
        throw std::invalid_argument("PARAM_ATMOS: ATMOS_PHY_RD_DO needs ATMOS_PHY_SF_DO, for the surface temperature");
    }
    mesh_type = ATMOS_MESH_TYPE;
    do_phy_rd = ATMOS_PHY_RD_DO;
    do_phy_sfc = ATMOS_PHY_SF_DO;
    do_phy_tb = ATMOS_PHY_TB_DO;
    do_phy_bl = ATMOS_PHY_BL_DO;
    if (mode == AtmosComponent::Mode::Preprocess) return common::TimeManagerComponent("ATMOS");
    std::optional<double> dt, dt_restart;
    if (TIME_DT != undef) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    if (TIME_DT_RESTART != undef) dt_restart = common::CalendarUnitToSec(TIME_DT_RESTART, TIME_DT_RESTART_UNIT);
    const auto st = common::TimeManagerState();
    return common::TimeManagerComponent("ATMOS", {st.dtsec, st.durationsec}, dt, dt_restart);
}

std::unique_ptr<AtmosMesh> MakeMesh(const std::string& type, const common::ProcContext& proc, const std::string& conf)
{
    if (type == "REGIONAL") return std::make_unique<AtmosMeshRM>(proc, conf);
    if (type == "GLOBAL") return std::make_unique<AtmosMeshGM>(proc, conf);
    throw std::invalid_argument("PARAM_ATMOS: ATMOS_MESH_TYPE must be REGIONAL or GLOBAL: " + type);
}

}  // namespace

AtmosComponent::Water AtmosComponent::RegisterTracers(const std::string& conf)
{
    Water water{common::AtmosMoistSetup(), std::nullopt, std::nullopt};
    // The whole groups are read, checked and written to the log by the constructors.
    const auto nml = common::Namelist::FromFile(conf);
    const auto& atmos = nml.Group("PARAM_ATMOS");
    const bool do_phy_mp = atmos.Get("ATMOS_PHY_MP_DO", false), do_phy_mac = atmos.Get("ATMOS_PHY_MAC_DO", false);
    if (do_phy_mp && do_phy_mac) {
        throw std::invalid_argument("PARAM_ATMOS: ATMOS_PHY_MP_DO and ATMOS_PHY_MAC_DO cannot be used together");
    }
    if (do_phy_mp) {
        const std::string type = nml.Group("PARAM_ATMOS_PHY_MP").Get("MP_TYPE", "KESSLER");
        common::LogInfo("ATMOS_setup", "Regist the tracers of " + type);
        water.mp_tracers = cloud::RegistMpTracers(cloud::MpTypeFromName(type));
    } else if (do_phy_mac) {
        const std::string type = nml.Group("PARAM_ATMOS_PHY_MAC").Get("MAC_TYPE", "NONE");
        common::LogInfo("ATMOS_setup", "Regist the tracers of " + type);
        water.mac_tracers = cloud::RegistMacTracers(cloud::MacTypeFromName(type));
    } else if (atmos.Get("ATMOS_USE_QV", false)) {
        common::LogInfo("ATMOS_setup", "Regist QV");
        common::HydrometeorRegistQV();
    }
    return water;
}

AtmosComponent::AtmosComponent(const common::ProcContext& proc, const std::string& conf, const Water& water,
                               file::FileRestartMeshField& restart, Mode mode)
    : proc_(proc),
      tm_(ReadAtmosParams(conf, mode, mesh_type_, do_phy_rd_, do_phy_sfc_, do_phy_tb_, do_phy_bl_)),
      mesh_(MakeMesh(mesh_type_, proc, conf)),
      vars_(*mesh_, conf, water.hydro, restart)
{
    if (do_phy_rd_) phy_rd_vars_.emplace(*mesh_, restart);
    if (mode == Mode::Preprocess) return;
    hist_.emplace(mesh_->Mesh());
    file::FileMonitorMeshField::SetDim(mesh_->Mesh(), "ATM3D");
    vars_.RegisterOutput();
    dyn_.emplace(proc, *mesh_, conf, tm_);
    if (water.mp_tracers) phy_mp_.emplace(*mesh_, conf, water.hydro, *water.mp_tracers, tm_);
    if (water.mac_tracers) phy_mac_.emplace(*mesh_, conf, water.hydro, *water.mac_tracers, tm_);
    if (do_phy_rd_) phy_rd_.emplace(*mesh_, conf, *phy_rd_vars_, tm_);
    if (do_phy_sfc_) phy_sfc_.emplace(*mesh_, conf, water.hydro, tm_);
    if (do_phy_tb_ || do_phy_bl_) vars_.SetupPhysics();
    if (do_phy_tb_) phy_tb_.emplace(proc, *mesh_, conf, dyn_->BoundaryCond(), tm_);
    if (do_phy_bl_) phy_bl_.emplace(*mesh_, conf, tm_);
}

const AtmosMeshRM& AtmosComponent::MeshRM() const
{
    if (const auto* m = dynamic_cast<const AtmosMeshRM*>(mesh_.get())) return *m;
    throw std::invalid_argument("ATMOS_MESH_TYPE must be REGIONAL in this experiment");
}

const AtmosMeshGM& AtmosComponent::MeshGM() const
{
    if (const auto* m = dynamic_cast<const AtmosMeshGM*>(mesh_.get())) return *m;
    throw std::invalid_argument("ATMOS_MESH_TYPE must be GLOBAL in this experiment");
}

void AtmosComponent::ReadRestart()
{
    ProfScope prof("ATM_restart_read", 1);
    vars_.ReadRestart();
    UpdateHydrostaticState();
}

void AtmosComponent::UpdateHydrostaticState()
{
    if (dyn_) dyn_->SetHydrostaticState(vars_);
}

void AtmosComponent::WriteRestartPrep()
{
    ProfScope prof("ATM_restart_write", 1);
    vars_.WriteRestartPrep(proc_.comm);
    if (phy_rd_vars_) phy_rd_vars_->WriteRestartPrep();
}

void AtmosComponent::WriteRestart()
{
    ProfScope prof("ATM_restart_write", 1);
    vars_.WriteRestart();
    if (phy_rd_vars_) phy_rd_vars_->WriteRestart();
}

void AtmosComponent::WriteRestartPost()
{
    ProfScope prof("ATM_restart_write", 1);
    vars_.WriteRestartPost();
    if (phy_rd_vars_) phy_rd_vars_->WriteRestartPost();
}

void AtmosComponent::CalcTendency(bool force)
{
    ProfScope prof("ATM_tendency", 1);
    if (force || tm_.DoStep()) vars_.ExchangeForPhysics();
    vars_.ClearTendencies();
    if (phy_mp_) phy_mp_->CalcTendency(vars_, force || tm_.DoProcess(phy_mp_->TmProcessId()));
    if (phy_mac_) phy_mac_->CalcTendency(vars_, force || tm_.DoProcess(phy_mac_->TmProcessId()));
    if (phy_rd_) {
        phy_rd_->CalcTendency(vars_, phy_sfc_->SfcTemp(), phy_sfc_->SfcAlb(),
                              force || tm_.DoProcess(phy_rd_->TmProcessId()));
    }
    if (phy_sfc_ && !coupled_) phy_sfc_->CalcTendency(vars_, force || tm_.DoProcess(phy_sfc_->TmProcessId()));
    if (phy_tb_) phy_tb_->CalcTendency(vars_, force || tm_.DoProcess(phy_tb_->TmProcessId()));
    if (!coupled_) CalcTendencyBl(force);
}

void AtmosComponent::CalcTendencyBl(bool force)
{
    if (phy_bl_) phy_bl_->CalcTendency(vars_, force || tm_.DoProcess(phy_bl_->TmProcessId()));
}

void AtmosComponent::SetCoupled()
{
    if (!phy_sfc_ || !phy_rd_vars_ || vars_.IndexQV() < 0) {
        throw std::invalid_argument("PARAM_ATMOS: the ocean needs the surface process (ATMOS_PHY_SF_DO), the radiation "
                                    "(ATMOS_PHY_RD_DO) and QV (ATMOS_USE_QV or ATMOS_PHY_MP_DO)");
    }
    coupled_ = true;
}

void AtmosComponent::PutState(Coupler& cpl, bool countup)
{
    ProfScope prof("ATM_sfc_exch", 1);
    auto& q = vars_.PrgVars();
    auto& a = vars_.AuxVars();
    auto& rd = phy_rd_vars_->Aux2DVars();
    cpl.PutAtm({q[AtmosVars::DDENS], q[AtmosVars::MOMX], q[AtmosVars::MOMY], q[AtmosVars::MOMZ],
                a[AtmosVars::DENS_hyd], a[AtmosVars::PRES], a[AtmosVars::Rtot], vars_.Tracers()[vars_.IndexQV()],
                rd[AtmosPhyRdVars::SFLX_SW_dn], rd[AtmosPhyRdVars::SFLX_LW_dn]},
               countup);
}

void AtmosComponent::GetSurface(Coupler& cpl)
{
    ProfScope prof("ATM_sfc_exch", 1);
    cpl.GetSfc(phy_sfc_->CoupledState());
}

void AtmosComponent::CalcTendencyFromSfcFlux(bool force)
{
    phy_sfc_->AddCoupledTendency(vars_);
    CalcTendencyBl(force);
}

void AtmosComponent::Update()
{
    ProfScope prof("ATM_update", 1);
    if (dyn_ && tm_.DoProcess(dyn_->TmProcessId())) {
        ProfScope prof_dyn("ATM_Dynamics", 1);
        for (int i = 0; i < tm_.InnerItrNum(dyn_->TmProcessId()); ++i) dyn_->Update(vars_);
    }
    utility::Fence();
    vars_.UpdateDiagnostics();
    ProfScope prof_check("ATM_check", 1);
    vars_.Check();
}

void AtmosComponent::History()
{
    ProfScope prof("ATM_history", 1);
    vars_.History(Hist());
    if (phy_mp_) phy_mp_->History(Hist());
    if (phy_mac_) phy_mac_->History(Hist());
    if (phy_rd_) phy_rd_->History(Hist());
    if (phy_sfc_) phy_sfc_->History(Hist());
    if (phy_tb_) phy_tb_->History(Hist());
    if (phy_bl_) phy_bl_->History(Hist());
}

void AtmosComponent::Monitor()
{
    ProfScope prof("ATM_monitor", 1);
    vars_.Monitor();
}

}  // namespace ScaleDG
