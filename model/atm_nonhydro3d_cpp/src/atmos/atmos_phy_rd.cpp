/*
 * @par Description
 * See atmos_phy_rd.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_phy_rd.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>

#include "radiation/scale_atm_phy_rd_dgm_common.hpp"
#include "radiation/scale_cbind_atmos_solarins.hpp"

namespace ScaleDG {

using namespace FElib;
namespace rd = FElib::radiation;
using common::Const;
using common::ProfScope;
using common::ReadNamelist;

namespace {

//! PARAM_ATMOS_PHY_RD and PARAM_ATMOS_PHY_RD_DGM_SIMPLE. Registers the process ATMOS_PHY_RD.
//! @param solarins (out) whether RD_SOLARINS_TYPE is not NONE
rd::RdSimpleParams ReadRdParams(const std::string& conf, common::TimeManagerComponent& tm, int& process_id,
                                bool& solarins)
{
    double TIME_DT = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC", RD_TYPE = "NONE", RD_SOLARINS_TYPE = "SIMPLE";
    int atm_var_container_typeid = 1;  // ATM_VARS_CONTAINER_PRIMARY_ID
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS_PHY_RD",
                 {NML(TIME_DT), NML(TIME_DT_UNIT), NML(RD_TYPE), NML(RD_SOLARINS_TYPE), NML(atm_var_container_typeid)},
                 "ATMOS_PHY_RD_setup");
#undef NML
    if (RD_TYPE != "SIMPLE") throw std::invalid_argument("PARAM_ATMOS_PHY_RD: RD_TYPE must be SIMPLE: " + RD_TYPE);
    if (RD_SOLARINS_TYPE != "SIMPLE" && RD_SOLARINS_TYPE != "NONE") {
        throw std::invalid_argument("PARAM_ATMOS_PHY_RD: RD_SOLARINS_TYPE must be SIMPLE or NONE: " + RD_SOLARINS_TYPE);
    }
    if (atm_var_container_typeid != 1) {
        throw std::invalid_argument("PARAM_ATMOS_PHY_RD: atm_var_container_typeid must be 1");
    }
    solarins = RD_SOLARINS_TYPE == "SIMPLE";

    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_PHY_RD", dt);

    rd::RdSimpleParams p;
    ReadNamelist(conf, "PARAM_ATMOS_PHY_RD_DGM_SIMPLE",
                 {{"SIMPLE_RD_TYPE", p.simple_rd_type},
                  {"V2018_GRAY_OPTDEPTH_PARAMS_TYPE", p.gray_params_type},
                  {"V2018_GRAY_OPTDEPTH_LW_PARAMS", p.gray_optdepth_lw},
                  {"V2018_LWbnd2SWbnd1_OPTDEPTH_PARAMS_TYPE", p.bnd_params_type},
                  {"V2018_LWbnd2SWbnd1_OPTDEPTH_SW_PARAMS", p.bnd_optdepth_sw},
                  {"V2018_LWbnd2SWbnd1_OPTDEPTH_LW_PARAMS", p.bnd_optdepth_lw},
                  {"V2018_LWbnd2SWbnd1_OPTDEPTH_LW_window_PARAMS", p.bnd_optdepth_lw_window},
                  {"V2018_LWbnd2SWbnd1_LW_window_FRAC", p.bnd_lw_window_frac},
                  {"V2018_LWbnd2SWbnd1_OPTDEPTH_SW_kadd", p.bnd_sw_kadd},
                  {"V2018_LWbnd2SWbnd1_OPTDEPTH_SW_QV_above_MOT", p.bnd_sw_qv_above_mot},
                  {"DiffusivityFactor", p.diffusivity_factor},
                  {"pCO2", p.pCO2}},
                 "ATMOS_PHY_RD_dgm_simple_setup");
    return p;
}

rd::SolarInsParams ReadSolarInsParams(const std::string& conf)
{
    rd::SolarInsParams p;
    bool CACHE_ANNUAL_MEAN = true;  // without effect: the insolation is always kept
    ReadNamelist(conf, "PARAM_ATMOS_SOLARINS_SIMPLE",
                 {{"SOLARINS_TYPE", p.solarins_type},
                  {"CONST_FLUX", p.const_flux},
                  {"ORBIT_REFERENCE_YEAR", p.orbit_reference_year},
                  {"ANNUAL_MEAN_YEAR", p.annual_mean_year},
                  {"ANNUAL_SAMPLES_PER_DAY", p.annual_samples_per_day},
                  {"CACHE_ANNUAL_MEAN", CACHE_ANNUAL_MEAN},
                  {"FRIERSON2006_DELTA_s", p.frierson2006_delta_s}},
                 "ATMOS_PHY_RD_SOLARINS_SIMPLE_setup");
    return p;
}

}  // namespace

AtmosPhyRdVars::AtmosPhyRdVars(const AtmosMesh& mesh, file::FileRestartMeshField& restart)
    : tends_(mesh.Mesh(), {{0, "RD_RHOH", "diabatic heating rate in RD process", "J/m3/s", 3, "XYZ", ""}}),
      aux2d_(mesh.Mesh().Mesh2D(),
             {{SFLX_LW_up, "RD_SFLX_LW_up", "upward longwave surface flux", "W/m2", 2, "XY", ""},
              {SFLX_LW_dn, "RD_SFLX_LW_dn", "downward longwave surface flux", "W/m2", 2, "XY", ""},
              {SFLX_SW_up, "RD_SFLX_SW_up", "upward shortwave surface flux", "W/m2", 2, "XY", ""},
              {SFLX_SW_dn, "RD_SFLX_SW_dn", "downward shortwave surface flux", "W/m2", 2, "XY", ""},
              {TOMFLX_LW_up, "RD_TOMFLX_LW_up", "upward longwave flux at the top of the model", "W/m2", 2, "XY", ""},
              {TOMFLX_LW_dn, "RD_TOMFLX_LW_dn", "downward longwave flux at the top of the model", "W/m2", 2, "XY", ""},
              {TOMFLX_SW_up, "RD_TOMFLX_SW_up", "upward shortwave flux at the top of the model", "W/m2", 2, "XY", ""},
              {TOMFLX_SW_dn, "RD_TOMFLX_SW_dn", "downward shortwave flux at the top of the model", "W/m2", 2, "XY", ""},
              {SOLINS, "RD_SolINS", "solar insolation flux at the top of the model", "W/m2", 2, "XY", ""},
              {COSSZA, "RD_cosSZA", "cosine of solar zenith angle", "1", 2, "XY", ""}}),
      restart_(restart, "ATMOS", kRestartNum, mesh.Mesh())
{
}

void AtmosPhyRdVars::WriteRestartPrep()
{
    restart_.Create();
    for (int i = 0; i < kRestartNum; ++i) {
        restart_.DefVar(aux2d_[i], aux2d_.Info(i).DESC, i, mesh::MeshBase3D::kDimTypeID_XY);
    }
}

void AtmosPhyRdVars::WriteRestart()
{
    for (int i = 0; i < kRestartNum; ++i) restart_.WriteVar(i, aux2d_[i]);
}

AtmosPhyRd::AtmosPhyRd(const AtmosMesh& mesh, const std::string& conf, AtmosPhyRdVars& vars,
                       common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      solarins_(false),
      scheme_(mesh.Mesh(), ReadRdParams(conf, tm, tm_process_id_, solarins_)),
      op_(mesh.Op()),
      vars_(&vars),
      flx_net_("RD_FLX_net", "W/m2", mesh.Mesh())
{
    auto& aux2d = vars.Aux2DVars();
    if (solarins_) {
        const auto p = ReadSolarInsParams(conf);
        rd::SolarInsSimple(p, rd::GetSolarOrbit(p)).Get(aux2d[AtmosPhyRdVars::SOLINS]);
        auto& cos_sza = aux2d[AtmosPhyRdVars::COSSZA];  // not defined for the insolation averaged over the time
        for (int n = 0; n < cos_sza.LocalMeshNum(); ++n) {
            const auto v = cos_sza.Local(n).val();
            std::fill_n(v.data(), v.extent(0) * v.extent(1), Const().UNDEF);
        }
        cos_sza.UpdateDevice();
    }
    vars_->Tends().RegisterHistory(0);
    for (int i = 0; i < aux2d.Num(); ++i) aux2d.RegisterHistory(i);
}

void AtmosPhyRd::CalcTendency(AtmosVars& vars, const data::MeshField2D& sfc_temp, const data::MeshField2D& sfc_alb,
                              bool is_update)
{
    ProfScope prof("ATM_Radiation", 1);
    if (is_update) {
        ProfScope prof_tend("ATM_PHY_RD_cal_tend", 2);
        using V = AtmosPhyRdVars;
        auto& a = vars.AuxVars();
        auto& f = vars_->Aux2DVars();
        const int iq_qv = vars.IndexQV();
        const rd::RdInput in{vars.PrgVars()[AtmosVars::DDENS], a[AtmosVars::DENS_hyd], a[AtmosVars::PRES],
                             a[AtmosVars::Rtot], iq_qv < 0 ? nullptr : &vars.Tracers()[iq_qv]};
        scheme_.CalcFlux(flx_net_,
                         {f[V::SFLX_LW_up], f[V::SFLX_LW_dn], f[V::SFLX_SW_up], f[V::SFLX_SW_dn]},
                         {f[V::TOMFLX_LW_up], f[V::TOMFLX_LW_dn], f[V::TOMFLX_SW_up], f[V::TOMFLX_SW_dn]}, in,
                         f[V::SOLINS], sfc_temp, sfc_alb);
        rd::CalcRadiativeHeating(vars_->Tends()[0], flx_net_, op_);
    }
    AddTendency(vars.PhyTends()[AtmosVars::RHOH_p], vars_->Tends()[0]);
    utility::Fence();
}

void AtmosPhyRd::History(const file::FileHistoryMeshField& hist) const
{
    vars_->Tends().PutHistory(hist);
    vars_->Aux2DVars().PutHistory(hist);
}

}  // namespace ScaleDG
