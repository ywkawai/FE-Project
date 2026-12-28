/*
 * @par Description
 * See atmos_phy_sfc.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_phy_sfc.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>

#include "atmos/atmos_mesh_rm.hpp"

namespace ScaleDG {

using namespace FElib;
namespace sf = FElib::surface;
using common::Const;
using common::ProfScope;
using common::ReadNamelist;

namespace {

//! PARAM_ATMOS_PHY_SFC, PARAM_ATMOS_SATURATION and the parameters of the scheme. Registers the process ATMOS_PHY_SFC.
//! @param sfc_temp (out) DEFAULT_SFC_TEMP
sf::DriverSfParams ReadSfParams(const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                                common::TimeManagerComponent& tm, int& process_id, double& sfc_temp)
{
    sf::DriverSfParams p;
    p.hydro = hydro;
    // the SCALE library checks the group and writes it to the log (AtmosMoistSetup)
    common::Namelist::FromFile(conf).ReadGroup("PARAM_ATMOS_SATURATION",
                                               {{"ATMOS_SATURATION_ULIMIT_TEMP", p.saturation.ULIMIT_TEMP},
                                                {"ATMOS_SATURATION_LLIMIT_TEMP", p.saturation.LLIMIT_TEMP}});
    double TIME_DT = Const().UNDEF8, DEFAULT_SFC_TEMP = 300.0;
    std::string TIME_DT_UNIT = "SEC";
    int atm_var_container_typeid = 1;  // ATM_VARS_CONTAINER_PRIMARY_ID
    ReadNamelist(conf, "PARAM_ATMOS_PHY_SFC",
                 {{"TIME_DT", TIME_DT}, {"TIME_DT_UNIT", TIME_DT_UNIT}, {"SFCFLX_TYPE", p.sfcflx_type},
                  {"atm_var_container_typeid", atm_var_container_typeid}, {"DEFAULT_SFC_TEMP", DEFAULT_SFC_TEMP}},
                 "ATMOS_PHY_SFC_setup");
    if (atm_var_container_typeid != 1) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_SFC: atm_var_container_typeid must be 1");
    }
    sfc_temp = DEFAULT_SFC_TEMP;

    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_PHY_SFC", dt);

    if (p.sfcflx_type == "CONST") {
        auto& c = p.constant;
        ReadNamelist(conf, "PARAM_ATMOS_PHY_SF_CONST",
                     {{"ATMOS_PHY_SF_FLG_MOM_FLUX", c.flg_mom_flux}, {"ATMOS_PHY_SF_U_minM", c.U_min},
                      {"ATMOS_PHY_SF_Cm_min", c.Cm_min}, {"ATMOS_PHY_SF_Const_Ustar", c.ustar},
                      {"ATMOS_PHY_SF_Const_Cm", c.Cm}, {"ATMOS_PHY_SF_Const_SH", c.SH},
                      {"ATMOS_PHY_SF_Const_LH", c.LH}, {"ATMOS_PHY_SF_FLG_SH_DIURNAL", c.flg_sh_diurnal},
                      {"ATMOS_PHY_SF_Const_FREQ", c.freq}},
                     "ATMOS_PHY_SF_const_setup");
    } else if (p.sfcflx_type == "SIMPLE") {
        auto& s = p.simple;
        ReadNamelist(conf, "PARAM_ATMOS_PHY_SF_SIMPLE",
                     {{"ATMOS_PHY_SF_U_minM", s.U_min}, {"ATMOS_PHY_SF_Const_Cm", s.Cm},
                      {"ATMOS_PHY_SF_Const_Ch", s.Ch}, {"ATMOS_PHY_SF_Const_Ce", s.Ce},
                      {"ATMOS_PHY_SF_BULK_beta", s.beta}},
                     "ATMOS_PHY_SF_simple_setup");
    }
    return p;
}

const mesh::MeshCubeDom3D& RegionalMesh(const AtmosMesh& mesh)
{
    if (const auto* rm = dynamic_cast<const AtmosMeshRM*>(&mesh)) return rm->Mesh();
    throw std::invalid_argument("ATMOS_PHY_SF_DO: the surface process is not supported yet on the global mesh");
}

}  // namespace

AtmosPhySfc::AtmosPhySfc(const AtmosMesh& mesh, const std::string& conf,
                         const atmosphere::HydrometeorTable& hydro, common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      sfc_temp_(0.0),
      driver_(RegionalMesh(mesh), ReadSfParams(conf, hydro, tm, tm_process_id_, sfc_temp_)),
      vars_(mesh.Mesh().Mesh2D(), {{SFC_TEMP, "SFC_TEMP", "surface skin temperature", "K", 2, "XY", "surface_temp"},
                                   {SFC_ALB, "SFC_ALB", "surface albedo", "1", 2, "XY", ""}}),
      flx_(mesh.Mesh().Mesh2D(), {{SFLX_MU, "SFLX_MU", "x-momentum flux", "m/s*kg/m2/s", 2, "XY", ""},
                                  {SFLX_MV, "SFLX_MV", "y-momentum flux", "m/s*kg/m2/s", 2, "XY", ""},
                                  {SFLX_MW, "SFLX_MW", "z-momentum flux", "m/s*kg/m2/s", 2, "XY", ""},
                                  {SFLX_SH, "SFLX_SH", "sensible heat flux", "J/m2/s", 2, "XY", ""},
                                  {SFLX_LH, "SFLX_LH", "latent heat flux", "J/m2/s", 2, "XY", ""},
                                  {SFLX_QV, "SFLX_QV", "water vapor flux", "kg/m2/s", 2, "XY", ""}})
{
    auto& temp = vars_[SFC_TEMP];
    for (int n = 0; n < temp.LocalMeshNum(); ++n) {
        const auto v = temp.Local(n).val();
        std::fill_n(v.data(), v.extent(0) * v.extent(1), sfc_temp_);
    }
    temp.UpdateDevice();
    for (auto* set : {&vars_, &flx_}) {
        for (int i = 0; i < set->Num(); ++i) set->RegisterHistory(i);
    }
}

void AtmosPhySfc::CalcTendency(AtmosVars& vars, bool is_update)
{
    ProfScope prof("ATM_SurfaceFlux", 1);
    ProfScope prof_tend("ATM_PHY_SFC_cal_tend", 2);
    const sf::SfFluxes flux{flx_[SFLX_MU], flx_[SFLX_MV], flx_[SFLX_SH], flx_[SFLX_LH], flx_[SFLX_QV]};
    auto& q = vars.PrgVars();
    auto& a = vars.AuxVars();
    const int iq_qv = vars.IndexQV();
    const sf::SfInput in{q[AtmosVars::DDENS], q[AtmosVars::MOMX],  q[AtmosVars::MOMY],
                         a[AtmosVars::DENS_hyd], a[AtmosVars::PRES], a[AtmosVars::Rtot],
                         a[AtmosVars::CVtot], a[AtmosVars::CPtot], iq_qv < 0 ? nullptr : &vars.Tracers()[iq_qv]};
    if (is_update) driver_.CalcFlux(flux, vars_[SFC_TEMP], in, common::TimeManagerState().nowsec);
    auto& tp = vars.PhyTends();
    driver_.AddTendency(tp[AtmosVars::MOMX_tp], tp[AtmosVars::MOMY_tp], tp[AtmosVars::RHOH_p], flux);
    if (iq_qv >= 0) {
        driver_.AddVaporTendency(tp[AtmosVars::DENS_tp], vars.TracerTends()[iq_qv], tp[AtmosVars::RHOH_p], flux,
                                 vars_[SFC_TEMP], in);
    }
}

void AtmosPhySfc::History(const file::FileHistoryMeshField& hist) const
{
    vars_.PutHistory(hist);
    flx_.PutHistory(hist);
}

}  // namespace ScaleDG
