/*
 * @par Description
 * See atmos_phy_mp.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_phy_mp.hpp"

#include <optional>
#include <stdexcept>

#include "atmos/atmos_mesh_rm.hpp"

namespace ScaleDG {

using namespace FElib;
using common::Const;
using common::ProfScope;
using file::FileHistoryMeshField;

namespace {

//! PARAM_ATMOS_PHY_MP. Registers the process ATMOS_PHY_MP.
cloud::DriverMpParams ReadMpParams(const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                                   const cloud::MpTracers& tracers, common::TimeManagerComponent& tm, int& process_id)
{
    cloud::DriverMpParams p;
    p.hydro = hydro;
    p.tracers = tracers;
    double TIME_DT = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC", MP_TYPE = "KESSLER", PostGLFilter_Type = "None";
    int atm_var_container_typeid = 1;  // ATM_VARS_CONTAINER_PRIMARY_ID
    // without effect
    const double undef = Const().UNDEF8;
    bool do_negative_fixer = true, PostFilterOnlyApplyRHOH = false;
    double max_term_vel = undef, cldfrac_threshold = undef;
    int PostGLFilter_Nnodeh1D_reconst = -1, PostModalFilter_ORDER_h = 16, PostModalFilter_ORDER_v = 16;
    double PostGLFilter_GaussinWidthFac = 1.5, PostModalFilter_ALPHA_h = 0.0, PostModalFilter_EtaC_h = 0.0,
           PostModalFilter_ALPHA_v = 0.0;
#define NML(v) {#v, v}
    common::ReadNamelist(conf, "PARAM_ATMOS_PHY_MP",
                         {NML(TIME_DT), NML(TIME_DT_UNIT), NML(MP_TYPE), {"do_precipitation", p.do_precipitation},
                          NML(do_negative_fixer), {"ntmax_sedimentation", p.nstep_sedimentation}, NML(max_term_vel),
                          NML(cldfrac_threshold), NML(atm_var_container_typeid), NML(PostGLFilter_Type),
                          NML(PostGLFilter_Nnodeh1D_reconst), NML(PostGLFilter_GaussinWidthFac),
                          NML(PostModalFilter_ALPHA_h), NML(PostModalFilter_EtaC_h), NML(PostModalFilter_ORDER_h),
                          NML(PostModalFilter_ALPHA_v), NML(PostModalFilter_ORDER_v), NML(PostFilterOnlyApplyRHOH)},
                         "ATMOS_PHY_MP_setup");
#undef NML
    p.type = cloud::MpTypeFromName(MP_TYPE);
    if (atm_var_container_typeid != 1) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_MP: atm_var_container_typeid must be 1");
    }
    if ((PostGLFilter_Type != "None" && PostGLFilter_Type != "ModalFilter") || PostModalFilter_ALPHA_h > 0.0 ||
        PostModalFilter_ALPHA_v > 0.0) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_MP: the filters of the tendencies are not supported");
    }
    if (!do_negative_fixer || max_term_vel != undef || cldfrac_threshold != undef) {
        common::LogWarn("ATMOS_PHY_MP_setup",
                        "do_negative_fixer, max_term_vel and cldfrac_threshold have no effect");
    }

    std::optional<double> dt;
    if (TIME_DT != undef) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_PHY_MP", dt);
    p.dtsec = tm.ProcessDtSec(process_id);
    return p;
}

const mesh::MeshCubeDom3D& RegionalMesh(const AtmosMesh& mesh)
{
    if (const auto* rm = dynamic_cast<const AtmosMeshRM*>(&mesh)) return rm->Mesh();
    throw std::invalid_argument("ATMOS_PHY_MP_DO: the cloud microphysics is not supported yet on the global mesh");
}

}  // namespace

std::vector<data::VariableInfo> AtmosPhyMp::TendInfo(const cloud::MpTracers& tracers)
{
    std::vector<data::VariableInfo> l{
        {DENS_t, "MP_DENS_t", "tendency of x-momentum in MP process", "kg/m3/s", 3, "XYZ", ""},  // as Fortran
        {MOMX_t, "MP_MOMX_t", "tendency of x-momentum in MP process", "kg/m2/s2", 3, "XYZ", ""},
        {MOMY_t, "MP_MOMY_t", "tendency of y-momentum in MP process", "kg/m2/s2", 3, "XYZ", ""},
        {MOMZ_t, "MP_MOMZ_t", "tendency of z-momentum in MP process", "kg/m2/s2", 3, "XYZ", ""},
        {RHOT_t, "MP_RHOT_t", "tendency of rho*PT in MP process", "kg/m3.K/s", 3, "XYZ", ""},
        {RHOH, "MP_RHOH", "diabatic heating rate in MP process", "J/kg/s", 3, "XYZ", ""},
        {EVAPORATE, "mp_EVAPORATE", "number concentration of evaporated cloud", "num/m3/s", 3, "XYZ", ""}};
    for (int iq = 0; iq < tracers.Num(); ++iq) {
        const std::string name = common::TracerGet(tracers.qs + iq).name;
        l.push_back({kTendNum1 + iq, "MP_" + name + "_t", "tendency of rho*" + name + " in MP process", "kg/m3/s", 3,
                     "XYZ", ""});
    }
    return l;
}

AtmosPhyMp::AtmosPhyMp(const AtmosMesh& mesh, const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                       const cloud::MpTracers& tracers, common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      tracers_(tracers),
      driver_(RegionalMesh(mesh), ReadMpParams(conf, hydro, tracers, tm, tm_process_id_)),
      tends_(mesh.Mesh(), TendInfo(tracers)),
      sflx_(mesh.Mesh().Mesh2D(),
            {{SFLX_RAIN, "MP_SFLX_RAIN", "precipitation flux (liquid) in MP process", "kg/m2/s", 2, "XY", ""},
             {SFLX_SNOW, "MP_SFLX_SNOW", "precipitation flux (solid) in MP process", "kg/m2/s", 2, "XY", ""},
             {SFLX_ENGI, "MP_SFLX_ENGI", "internal energy flux flux in MP process", "J/m2/s", 2, "XY", ""}})
{
    for (int i = 0; i < tends_.Num(); ++i) tends_.RegisterHistory(i);
    for (int i = 0; i < sflx_.Num(); ++i) sflx_.RegisterHistory(i);
    for (int iq = 1; iq < tracers.Num(); ++iq) {
        const std::string name = common::TracerGet(tracers.qs + iq).name;
        vterm_hist_id_.push_back(
            FileHistoryMeshField::Reg("Vterm_" + name, "terminal velocity of " + name, "m/s", "XYZ"));
    }
}

void AtmosPhyMp::CalcTendency(AtmosVars& vars, bool is_update)
{
    ProfScope prof("ATM_Microphysics", 1);
    if (is_update) {
        ProfScope prof_tend("ATM_PHY_MP_cal_tend", 2);
        auto& q = vars.PrgVars();
        auto& a = vars.AuxVars();
        cloud::MpTends tend{tends_[DENS_t], tends_[MOMX_t], tends_[MOMY_t],    tends_[MOMZ_t],
                            tends_[RHOH],   tends_[EVAPORATE], {}};
        cloud::MpInput in{q[AtmosVars::DDENS],    q[AtmosVars::MOMX], q[AtmosVars::MOMY],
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

void AtmosPhyMp::History(const FileHistoryMeshField& hist) const
{
    tends_.PutHistory(hist);
    sflx_.PutHistory(hist);
    for (std::size_t i = 0; i < vterm_hist_id_.size(); ++i) {
        if (vterm_hist_id_[i] > 0) hist.Put(vterm_hist_id_[i], driver_.TerminalVelocity(static_cast<int>(i)));
    }
}

}  // namespace ScaleDG
