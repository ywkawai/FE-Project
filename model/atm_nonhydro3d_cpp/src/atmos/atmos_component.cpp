/*
 * @par Description
 * See atmos_component.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_component.hpp"

#include <stdexcept>

namespace ScaleDG {

using namespace FElib;
using common::Const;
using common::ProfScope;
using common::ReadNamelist;

namespace {

//! PARAM_ATMOS: checks the flags, and makes the time manager of the component.
//! @param mesh_type (out) ATMOS_MESH_TYPE
common::TimeManagerComponent ReadAtmosParams(const std::string& conf, AtmosComponent::Mode mode,
                                             std::string& mesh_type)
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
    if (!ACTIVATE_FLAG || !ATMOS_DYN_DO || ATMOS_PHY_SF_DO || ATMOS_PHY_TB_DO ||
        ATMOS_PHY_MP_DO || ATMOS_PHY_MAC_DO || ATMOS_PHY_RD_DO || ATMOS_PHY_CP_DO || ATMOS_PHY_BL_DO || ATMOS_USE_QV) {
        throw std::invalid_argument("PARAM_ATMOS: only the dynamics of the dry atmosphere is supported");
    }
    mesh_type = ATMOS_MESH_TYPE;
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

AtmosComponent::AtmosComponent(const common::ProcContext& proc, const std::string& conf,
                               file::FileRestartMeshField& restart, Mode mode)
    : proc_(proc),
      tm_(ReadAtmosParams(conf, mode, mesh_type_)),
      mesh_(MakeMesh(mesh_type_, proc, conf)),
      vars_(*mesh_, conf, restart)
{
    if (mode == Mode::Preprocess) return;
    hist_.emplace(mesh_->Mesh());
    file::FileMonitorMeshField::SetDim(mesh_->Mesh(), "ATM3D");
    vars_.RegisterOutput();
    dyn_.emplace(proc, *mesh_, conf, tm_);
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
    if (dyn_) dyn_->SetHydrostaticState(vars_);
}

void AtmosComponent::WriteRestart()
{
    ProfScope prof("ATM_restart_write", 1);
    vars_.WriteRestart(proc_.comm);
}

void AtmosComponent::CalcTendency()
{
    ProfScope prof("ATM_tendency", 1);
    vars_.ClearTendencies();
}

void AtmosComponent::Update()
{
    ProfScope prof("ATM_update", 1);
    if (dyn_ && tm_.DoProcess(dyn_->TmProcessId())) {
        ProfScope prof_dyn("ATM_Dynamics", 1);
        for (int i = 0; i < tm_.InnerItrNum(dyn_->TmProcessId()); ++i) dyn_->Update(vars_);
    }
    utility::Fence();
    ProfScope prof_check("ATM_check", 1);
    vars_.Check();
}

void AtmosComponent::History()
{
    ProfScope prof("ATM_history", 1);
    vars_.History(Hist());
}

void AtmosComponent::Monitor()
{
    ProfScope prof("ATM_monitor", 1);
    vars_.Monitor();
}

}  // namespace ScaleDG
