/*
 * @par Description
 * See ocean_component.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "ocean/ocean_component.hpp"

#include "atmos/atmos_phy_sfc.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using common::Const;
using common::ProfScope;
using std::size_t;

namespace {

common::TimeManagerComponent MakeTimeManager(const OceanParams& prm, OceanComponent::Mode mode)
{
    if (mode == OceanComponent::Mode::Preprocess) return common::TimeManagerComponent("OCEAN");
    const auto st = common::TimeManagerState();
    return common::TimeManagerComponent("OCEAN", {st.dtsec, st.durationsec}, prm.dt, prm.dt_restart);
}

//! The bulk coefficients: as in Fortran, those of PARAM_ATMOS_PHY_SF_SIMPLE if the surface process of the
//! atmosphere has SFCFLX_TYPE = SIMPLE, and the default values otherwise.
surface::SfSimpleParams ReadBulkParams(const std::string& conf)
{
    const std::string type = common::Namelist::FromFile(conf).Group("PARAM_ATMOS_PHY_SFC").Get("SFCFLX_TYPE", "CONST");
    if (type == "SIMPLE") return ReadSfSimpleParams(conf);
    common::LogInfo("Ocean_setup", "The bulk coefficients of the surface fluxes are the default values, because "
                                   "SFCFLX_TYPE of PARAM_ATMOS_PHY_SFC is not SIMPLE");
    return {};
}

}  // namespace

OceanParams ReadOceanParams(const std::string& conf)
{
    OceanParams p;
    const double undef = Const().UNDEF8;
    double TIME_DT = undef, TIME_DT_RESTART = undef;
    std::string TIME_DT_UNIT = "SEC", TIME_DT_RESTART_UNIT = "SEC";
    common::ReadNamelist(conf, "PARAM_OCEAN",
                         {{"ACTIVATE_FLAG", p.ACTIVATE_FLAG}, {"TIME_DT", TIME_DT}, {"TIME_DT_UNIT", TIME_DT_UNIT},
                          {"TIME_DT_RESTART", TIME_DT_RESTART}, {"TIME_DT_RESTART_UNIT", TIME_DT_RESTART_UNIT},
                          {"OCEAN_MESH_TYPE", p.OCEAN_MESH_TYPE}, {"OCEAN_DYN_DO", p.OCEAN_DYN_DO}},
                         "Ocean_setup");
    if (TIME_DT != undef) p.dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    if (TIME_DT_RESTART != undef) p.dt_restart = common::CalendarUnitToSec(TIME_DT_RESTART, TIME_DT_RESTART_UNIT);
    return p;
}

OceanComponent::OceanComponent(const common::ProcContext& proc, const std::string& conf, const OceanParams& prm,
                               const atmosphere::HydrometeorTable& hydro, file::FileRestartMeshField& restart,
                               Mode mode)
    : proc_(proc),
      tm_(MakeTimeManager(prm, mode)),
      mesh_(proc, conf, prm.OCEAN_MESH_TYPE),
      vars_(mesh_, conf, restart),
      sfc_flux_(mesh_.Mesh().Mesh2D(), ReadBulkParams(conf), hydro, ReadSaturationParams(conf))
{
    if (mode == Mode::Preprocess) return;
    hist_.emplace(mesh_.Mesh(), "_O");
    file::FileMonitorMeshField::SetDim(mesh_.Mesh(), "OCN3D");
    vars_.RegisterOutput();
    if (prm.OCEAN_DYN_DO) dyn_.emplace(conf, hydro, tm_);
}

void OceanComponent::CalcTendency()
{
    ProfScope prof("OCN_tendency", 1);
    auto& f = vars_.SfcFluxes();
    auto& a = vars_.AtmVars();
    const surface::SfFluxes flux{f[OceanVars::SFLX_MU], f[OceanVars::SFLX_MV], f[OceanVars::SFLX_SH],
                                 f[OceanVars::SFLX_LH], f[OceanVars::SFLX_QV]};
    const surface::SfInput2D in{a[OceanVars::ATM_U],        a[OceanVars::ATM_V],        a[OceanVars::ATM_W],
                                a[OceanVars::ATM_TEMP],     a[OceanVars::ATM_QV],       a[OceanVars::ATM_SFC_DENS],
                                a[OceanVars::ATM_SFC_PRES], a[OceanVars::ATM_ZLEV]};
    sfc_flux_.CalcFlux(flux, f[OceanVars::SFLX_MW], vars_.Aux2DVars()[OceanVars::SFC_TEMP], in);
    CalcHeating();
}

void OceanComponent::CalcHeating()
{
    const double stb = Const().STB;
    const auto elem = mesh_.Elem().DeviceData();
    const size_t nh = static_cast<size_t>(mesh_.Elem().Nfp_v()), top = static_cast<size_t>(mesh_.Elem().Nnode_v()) - 1;
    for (int n = 0; n < mesh_.Mesh().LocalMeshNum(); ++n) {
        const auto& lc = mesh_.Mesh().LocalMesh(n);
        const size_t ne2d = static_cast<size_t>(lc.Ne2D()), ne = static_cast<size_t>(lc.Ne());
        const auto hslice = elem.Hslice;
        const auto zlev = lc.DeviceData().zlev;
        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val; };
        const auto sfc_temp = val(vars_.Aux2DVars()[OceanVars::SFC_TEMP]);
        const auto alb = val(vars_.Aux2DVars()[OceanVars::SFC_ALB_VIS_dir]);
        const auto sw_dn = val(vars_.AtmVars()[OceanVars::ATM_SW_dn]);
        const auto lw_dn = val(vars_.AtmVars()[OceanVars::ATM_LW_dn]);
        const auto sh = val(vars_.SfcFluxes()[OceanVars::SFLX_SH]), lh = val(vars_.SfcFluxes()[OceanVars::SFLX_LH]);
        const auto rhoh = val(vars_.RHOH());
        utility::ParallelFor(rhoh.extent(0), ne, [=](size_t p, size_t ke) {
            const size_t h = p % nh, ke2d = ke % ne2d;  // the nodes and the elements are ordered from the bottom
            const double t2 = sfc_temp(h, ke2d) * sfc_temp(h, ke2d), sw = sw_dn(h, ke2d);
            const double heat_flux =
                sw - alb(h, ke2d) * sw + lw_dn(h, ke2d) - stb * (t2 * t2) - sh(h, ke2d) - lh(h, ke2d);
            const double depth = zlev(static_cast<size_t>(hslice(h, top)), ne - ne2d + ke2d) -
                                 zlev(static_cast<size_t>(hslice(h, 0)), ke2d);
            rhoh(p, ke) = heat_flux * (1.0 / depth);
        });
    }
    utility::Fence();
}

void OceanComponent::Update()
{
    ProfScope prof("OCN_update", 1);
    if (dyn_ && tm_.DoProcess(dyn_->TmProcessId())) {
        for (int i = 0; i < tm_.InnerItrNum(dyn_->TmProcessId()); ++i) dyn_->Update(vars_);
    }
    vars_.SetSfcTemp();
}

void OceanComponent::History() const
{
    if (hist_) vars_.History(*hist_);
}

}  // namespace ScaleDG
