/*
 * @par Description
 * See atmos_phy_mac.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_phy_mac.hpp"

#include <optional>
#include <stdexcept>

namespace ScaleDG {

using namespace FElib;
using common::Const;
using common::ProfScope;
using file::FileHistoryMeshField;

namespace {

//! PARAM_ATMOS_PHY_MAC. Registers the process ATMOS_phy_mac.
cloud::DriverMacParams ReadMacParams(const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                                     const cloud::CloudTracers& tracers, common::TimeManagerComponent& tm,
                                     int& process_id)
{
    cloud::DriverMacParams p;
    p.hydro = hydro;
    p.tracers = tracers;
    double TIME_DT = Const().UNDEF8, tau_evap_precip = 3600.0;
    std::string TIME_DT_UNIT = "SEC", MAC_TYPE = "NONE";
    bool evap_precip = true;
    int atm_var_container_typeid = 1;  // ATM_VARS_CONTAINER_PRIMARY_ID
    std::string PostGLFilter_Type = "None";
    // without effect
    bool PostFilterOnlyApplyRHOH = false;
    int PostGLFilter_Nnodeh1D_reconst = -1, PostModalFilter_ORDER_h = 16, PostModalFilter_ORDER_v = 16;
    double PostGLFilter_GaussinWidthFac = 1.5, PostModalFilter_ALPHA_h = 0.0, PostModalFilter_EtaC_h = 0.0,
           PostModalFilter_ALPHA_v = 0.0;
#define NML(v) {#v, v}
    common::ReadNamelist(conf, "PARAM_ATMOS_PHY_MAC",
                         {NML(TIME_DT), NML(TIME_DT_UNIT), NML(MAC_TYPE), {"do_precipitation", p.do_precipitation},
                          NML(evap_precip), NML(tau_evap_precip), NML(atm_var_container_typeid), NML(PostGLFilter_Type),
                          NML(PostGLFilter_Nnodeh1D_reconst), NML(PostGLFilter_GaussinWidthFac),
                          NML(PostModalFilter_ALPHA_h), NML(PostModalFilter_EtaC_h), NML(PostModalFilter_ORDER_h),
                          NML(PostModalFilter_ALPHA_v), NML(PostModalFilter_ORDER_v), NML(PostFilterOnlyApplyRHOH)},
                         "ATMOS_PHY_MAC_setup");
#undef NML
    p.type = cloud::MacTypeFromName(MAC_TYPE);
    if (atm_var_container_typeid != 1) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_MAC: atm_var_container_typeid must be 1");
    }
    if ((PostGLFilter_Type != "None" && PostGLFilter_Type != "ModalFilter") || PostModalFilter_ALPHA_h > 0.0 ||
        PostModalFilter_ALPHA_v > 0.0) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_MAC: the filters of the tendencies are not supported");
    }
    if (p.do_precipitation && evap_precip) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_MAC: the evaporation of the precipitation is not supported; set "
                                    "evap_precip = .false.");
    }

    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_phy_mac", dt);
    p.dtsec = tm.ProcessDtSec(process_id);
    return p;
}

}  // namespace

std::vector<data::VariableInfo> AtmosPhyMac::TendInfo(const cloud::CloudTracers& tracers)
{
    std::vector<data::VariableInfo> l{
        {DENS_t, "MAC_DENS_t", "tendency of density in MAC process", "kg/m3/s", 3, "XYZ", ""},
        {MOMX_t, "MAC_MOMX_t", "tendency of x-momentum in MAC process", "kg/m2/s2", 3, "XYZ", ""},
        {MOMY_t, "MAC_MOMY_t", "tendency of y-momentum in MAC process", "kg/m2/s2", 3, "XYZ", ""},
        {MOMZ_t, "MAC_MOMZ_t", "tendency of z-momentum in MAC process", "kg/m2/s2", 3, "XYZ", ""},
        {RHOT_t, "MAC_RHOT_t", "tendency of rho*PT in MAC process", "kg/m3.K/s", 3, "XYZ", ""},
        {RHOH, "MAC_RHOH", "diabatic heating rate in MAC process", "J/m3/s", 3, "XYZ", ""},
        {EVAPORATE, "MAC_EVAPORATE", "number concentration of evaporated cloud in MAC process", "num/m3/s", 3, "XYZ",
         ""}};
    for (int iq = 0; iq < tracers.Num(); ++iq) {
        const std::string name = common::TracerGet(tracers.qs + iq).name;
        l.push_back({kTendNum1 + iq, "MAC_" + name + "_t", "tendency of rho*" + name + " in cloud macrophysics process",
                     "kg/m3/s", 3, "XYZ", ""});
    }
    return l;
}

AtmosPhyMac::AtmosPhyMac(const AtmosMesh& mesh, const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                         const cloud::CloudTracers& tracers, common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      tracers_(tracers),
      driver_(mesh.Mesh(), ReadMacParams(conf, hydro, tracers, tm, tm_process_id_)),
      tends_(mesh.Mesh(), TendInfo(tracers)),
      sflx_(mesh.Mesh().Mesh2D(),
            {{SFLX_RAIN, "MAC_SFLX_RAIN", "precipitation flux (liquid) in cld process", "kg/m2/s", 2, "XY", ""},
             {SFLX_SNOW, "MAC_SFLX_SNOW", "precipitation flux (solid) in cld process", "kg/m2/s", 2, "XY", ""},
             {SFLX_ENGI, "MAC_SFLX_ENGI", "internal energy flux flux in cld process", "J/m2/s", 2, "XY", ""}})
{
    for (int i = 0; i < tends_.Num(); ++i) tends_.RegisterHistory(i);
    for (int i = 0; i < sflx_.Num(); ++i) sflx_.RegisterHistory(i);
}

void AtmosPhyMac::CalcTendency(AtmosVars& vars, bool is_update)
{
    ProfScope prof("ATM_Macrophysics", 1);
    if (is_update) {
        ProfScope prof_tend("ATM_mac_tendency", 2);
        auto& q = vars.PrgVars();
        auto& a = vars.AuxVars();
        cloud::CloudTends tend{tends_[DENS_t], tends_[MOMX_t], tends_[MOMY_t],    tends_[MOMZ_t],
                               tends_[RHOH],   tends_[EVAPORATE], {}};
        cloud::CloudInput in{q[AtmosVars::DDENS],    q[AtmosVars::MOMX], q[AtmosVars::MOMY],
                             q[AtmosVars::MOMZ],     a[AtmosVars::DENS_hyd], a[AtmosVars::PRES],
                             a[AtmosVars::Rtot],     a[AtmosVars::CVtot], a[AtmosVars::CPtot], {}};
        for (int iq = 0; iq < tracers_.Num(); ++iq) {
            tend.RHOQ_t.push_back(&tends_[kTendNum1 + iq]);
            in.Q.push_back(&vars.Tracers()[tracers_.qs + iq]);
        }
        driver_.CalcTendency(tend, {sflx_[SFLX_RAIN], sflx_[SFLX_SNOW], sflx_[SFLX_ENGI]}, in);
        vars.SetPrecipitation(sflx_[SFLX_RAIN], sflx_[SFLX_SNOW], sflx_[SFLX_ENGI]);
    }

    auto& tp = vars.PhyTends();
    AddTendency(tp[AtmosVars::DENS_tp], tends_[DENS_t]);
    AddTendency(tp[AtmosVars::MOMX_tp], tends_[MOMX_t]);
    AddTendency(tp[AtmosVars::MOMY_tp], tends_[MOMY_t]);
    AddTendency(tp[AtmosVars::MOMZ_tp], tends_[MOMZ_t]);
    AddTendency(tp[AtmosVars::RHOH_p], tends_[RHOH]);
    for (int iq = 0; iq < tracers_.Num(); ++iq) {
        AddTendency(vars.TracerTends()[tracers_.qs + iq], tends_[kTendNum1 + iq]);
    }
    utility::Fence();
}

void AtmosPhyMac::History(const FileHistoryMeshField& hist) const
{
    tends_.PutHistory(hist);
    sflx_.PutHistory(hist);
}

}  // namespace ScaleDG
