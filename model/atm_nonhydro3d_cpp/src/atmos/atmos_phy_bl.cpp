/*
 * @par Description
 * See atmos_phy_bl.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_phy_bl.hpp"

#include <optional>
#include <stdexcept>

#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
namespace bl = FElib::bl_turbulence;
using common::Const;
using common::ProfScope;
using common::ReadNamelist;
using std::size_t;

namespace {

//! PARAM_ATMOS_PHY_BL. Registers the process ATMOS_PHY_BL.
//! @param dtsec (out) the time step of the process
bl::BlVDiffParams ReadBlParams(const std::string& conf, common::TimeManagerComponent& tm, int& process_id,
                              double& dtsec)
{
    bl::BlVDiffParams p;
    double TIME_DT = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC", BL_TYPE = "NONE";
    int atm_var_container_typeid = 1;  // ATM_VARS_CONTAINER_PRIMARY_ID
    bool use_delta_form = false;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS_PHY_BL",
                 {NML(TIME_DT), NML(TIME_DT_UNIT), NML(BL_TYPE), NML(atm_var_container_typeid), {"C_IP", p.C_IP},
                  NML(use_delta_form)},
                 "ATMOS_PHY_BL_setup");
#undef NML
    if (BL_TYPE != "MYNN_LEVEL2") {
        throw std::invalid_argument("PARAM_ATMOS_PHY_BL: BL_TYPE must be MYNN_LEVEL2: " + BL_TYPE);
    }
    if (atm_var_container_typeid != 1) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_BL: atm_var_container_typeid must be 1");
    }
    if (use_delta_form) throw std::invalid_argument("PARAM_ATMOS_PHY_BL: use_delta_form = .true. is not supported");

    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_PHY_BL", dt);
    dtsec = tm.ProcessDtSec(process_id);
    return p;
}

bl::MynnLv2Params ReadMynnLv2Params(const std::string& conf)
{
    bl::MynnLv2Params p;
    ReadNamelist(conf, "PARAM_ATMOS_PHY_BL_DGM_MYNN_LV2", {{"L_INF", p.L_INF}, {"L_MIN", p.L_MIN}},
                 "ATMOS_PHY_BL_dgm_mynn_lv2_setup");
    return p;
}

}  // namespace

std::vector<data::VariableInfo> AtmosPhyBl::TendInfo()
{
    std::vector<data::VariableInfo> l = {
        {kRHOU_t, "BL_RHOU_t", "tendency of x-momentum in BL process", "kg/m2/s2", 3, "XYZ", ""},
        {kRHOV_t, "BL_RHOV_t", "tendency of y-momentum in BL process", "kg/m2/s2", 3, "XYZ", ""},
        {kRHOT_t, "BL_RHOT_t", "tendency of rho*PT in BL process", "kg/m3.K/s", 3, "XYZ", ""}};
    for (int iq = 0; iq < common::TracerNum(); ++iq) {
        const std::string name = common::TracerGet(iq).name;
        l.push_back({kTendNum1 + iq, "BL_" + name + "_t", "tendency of rho*" + name + " in BL process", "kg/m3/s", 3,
                     "XYZ", ""});
    }
    return l;
}

AtmosPhyBl::AtmosPhyBl(const AtmosMesh& mesh, const std::string& conf, common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      dtsec_(0.0),
      tracers_(RegisteredTracers()),
      op_(mesh.Op()),
      vdiff_(mesh.Mesh(), ReadBlParams(conf, tm, tm_process_id_, dtsec_)),
      scheme_(mesh.Mesh(), ReadMynnLv2Params(conf)),
      tends_(mesh.Mesh(), TendInfo()),
      diag_(mesh.Mesh(), {{kTKE, "TKE", "SGS turbulence kinetic energy", "m2/s2", 3, "XYZ", ""},
                          {kNU, "NU", "eddy viscosity", "m2/s", 3, "XYZ", ""},
                          {kKH, "KH", "eddy diffusion", "m2/s", 3, "XYZ", ""}})
{
    for (auto* set : {&tends_, &diag_}) {
        for (int i = 0; i < set->Num(); ++i) set->RegisterHistory(i);
    }
}

void AtmosPhyBl::CalcTendency(AtmosVars& vars, bool is_update)
{
    ProfScope prof("ATM_PBL", 1);
    if (is_update) {
        ProfScope prof_tend("ATM_BL_tendency", 2);
        auto& q = vars.PrgVars();
        auto& a = vars.AuxVars();
        scheme_.CalVViscDiffCoef(diag_[kNU], diag_[kKH], diag_[kTKE],
                                 {q[AtmosVars::DDENS], q[AtmosVars::MOMX], q[AtmosVars::MOMY], a[AtmosVars::DENS_hyd],
                                  a[AtmosVars::PT], a[AtmosVars::Rtot]},
                                 op_);
        bl::BlVDiffInput in{q[AtmosVars::DDENS], q[AtmosVars::MOMX],     q[AtmosVars::MOMY],
                            a[AtmosVars::PT],    a[AtmosVars::DENS_hyd], {}};
        bl::BlVDiffTendency tend{tends_[kRHOU_t], tends_[kRHOV_t], tends_[kRHOT_t], {}};
        for (int iq = 0; iq < vars.Tracers().Num(); ++iq) {
            in.QTRC.push_back(&vars.Tracers()[iq]);
            tend.RHOQ_t.push_back(&tends_[kTendNum1 + iq]);
        }
        vdiff_.CalcTendency(tend, in, diag_[kNU], diag_[kKH], dtsec_);
    }

    ProfScope prof_add("ATM_PHY_BL_add_tend", 2);
    auto& tp = vars.PhyTends();
    AddTendency(tp[AtmosVars::MOMX_tp], tends_[kRHOU_t]);
    AddTendency(tp[AtmosVars::MOMY_tp], tends_[kRHOV_t]);
    AddTendency(tp[AtmosVars::RHOT_tp], tends_[kRHOT_t]);
    for (size_t iq = 0; iq < tracers_.size(); ++iq) {
        const int i = static_cast<int>(iq);
        if (tracers_[iq].advc) AddTendency(vars.TracerTends()[i], tends_[kTendNum1 + i]);
    }
    utility::Fence();
}

void AtmosPhyBl::History(const file::FileHistoryMeshField& hist) const
{
    tends_.PutHistory(hist);
    diag_.PutHistory(hist);
}

}  // namespace ScaleDG
