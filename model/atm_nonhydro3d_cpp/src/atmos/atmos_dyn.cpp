/*
 * @par Description
 * See atmos_dyn.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_dyn.hpp"

#include <optional>
#include <stdexcept>

namespace ScaleDG {

using namespace FElib;
namespace fd = FElib::fluid_dyn_solver;
using common::Const;
using common::ReadNamelist;
using data::MeshField2D;
using std::size_t;

namespace {

//! PARAM_ATMOS_DYN, PARAM_ATMOS_DYN_MODALFILTER, PARAM_ATMOS_DYN_BND and, with HEVI,
//! PARAM_ATMOS_DYN_HEVI_VI_SOLVER, to the parameters of the driver.
//! Registers the process ATMOS_DYN, whose step is that of the driver.
fd::DriverNonhydro3DParams ReadDynParams(const std::string& conf, common::TimeManagerComponent& tm, int& process_id)
{
    std::string EQS_TYPE = "NONHYDRO3D_HEVE", TINTEG_TYPE = "ERK_SSP_3s3o", TINTEG_TYPE_TRACER = "ERK_SSP_3s3o";
    double TIME_DT = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC";
    bool MODALFILTER_FLAG = false, NUMDIFF_FLAG = false, SPONGELAYER_FLAG = false, ONLY_TRACERADV_FLAG = false,
         TRACERADV_DISABLE_LIMITER = false, TRACERADV_MODALFILTER_FLAG = false, HIDE_MPI_COMM_FLAG = false;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS_DYN",
                 {NML(EQS_TYPE), NML(TINTEG_TYPE), NML(TINTEG_TYPE_TRACER), NML(TIME_DT), NML(TIME_DT_UNIT),
                  NML(MODALFILTER_FLAG), NML(NUMDIFF_FLAG), NML(SPONGELAYER_FLAG), NML(ONLY_TRACERADV_FLAG),
                  NML(TRACERADV_DISABLE_LIMITER), NML(TRACERADV_MODALFILTER_FLAG), NML(HIDE_MPI_COMM_FLAG)},
                 "AtmosDyn_setup");
#undef NML
    if (NUMDIFF_FLAG || SPONGELAYER_FLAG || ONLY_TRACERADV_FLAG || HIDE_MPI_COMM_FLAG) {
        throw std::invalid_argument(
            "PARAM_ATMOS_DYN: the numerical diffusion, the sponge layer, ONLY_TRACERADV and HIDE_MPI_COMM are not "
            "supported");
    }
    fd::DriverNonhydro3DParams p;
    p.eqs_type = EQS_TYPE;
    p.tint_type = TINTEG_TYPE;
    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_DYN", dt);
    p.dt = tm.ProcessDtSec(process_id);

    p.modal_filter_flag = MODALFILTER_FLAG;
    if (MODALFILTER_FLAG) {
        ReadNamelist(conf, "PARAM_ATMOS_DYN_MODALFILTER",
                     {{"MF_ETAC_h", p.mf_h.etac}, {"MF_ALPHA_h", p.mf_h.alpha}, {"MF_ORDER_h", p.mf_h.order},
                      {"MF_ETAC_v", p.mf_v.etac}, {"MF_ALPHA_v", p.mf_v.alpha}, {"MF_ORDER_v", p.mf_v.order}},
                     "ATMOS_DYN_setup_modalfilter");
    }

    auto& b = p.bnd;
#define BND(name, i) {#name "_vel_bc", b.vel_bc[i]}, {#name "_thermal_bc", b.thermal_bc[i]}, \
                     {#name "_thermal_fixval", b.thermal_fixval[i]}
    ReadNamelist(conf, "PARAM_ATMOS_DYN_BND",
                 {BND(btm, fd::kDomBndBtm), BND(top, fd::kDomBndTop), BND(north, fd::kDomBndNorth),
                  BND(south, fd::kDomBndSouth), BND(east, fd::kDomBndEast), BND(west, fd::kDomBndWest)},
                 "ATMOS_DYN_BND_setup");
#undef BND

    if (EQS_TYPE.find("HEVI") != std::string::npos) {
        ReadNamelist(conf, "PARAM_ATMOS_DYN_HEVI_VI_SOLVER", {{"VI_reuse_lu_flag", p.vi_reuse_lu}},
                     "AtmDynDGM_HEVI_vi_store_Init");
    }
    return p;
}

//! The Coriolis parameter (PARAM_ATMOS_DYN_CORIOLIS; CORIOLIS_type NONE or PLANE).
void SetCoriolis(const std::string& conf, const AtmosMeshRM& am, MeshField2D& coriolis)
{
    const auto& mesh2D = am.Mesh().MeshRect2D();
    std::string CORIOLIS_type = "NONE";
    double CORIOLIS_f0 = 0.0, CORIOLIS_beta = 0.0;
    double CORIOLIS_y0 = 0.5 * (am.Params().dom_ymax + am.Params().dom_ymin);
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS_DYN_CORIOLIS",
                 {NML(CORIOLIS_type), NML(CORIOLIS_f0), NML(CORIOLIS_beta), NML(CORIOLIS_y0)},
                 "AtmosDyn_setup_coriolis");
#undef NML
    if (CORIOLIS_type != "NONE" && CORIOLIS_type != "PLANE") {
        throw std::invalid_argument("PARAM_ATMOS_DYN_CORIOLIS: CORIOLIS_type must be NONE or PLANE");
    }
    const bool plane = (CORIOLIS_type == "PLANE");
    for (int n = 0; n < mesh2D.LocalMeshNum(); ++n) {
        const auto& lc2 = mesh2D.LocalMesh(n);
        const auto pos = lc2.pos_en();
        auto f = coriolis.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lc2.Ne()); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                f(p, ke) = plane ? CORIOLIS_f0 + CORIOLIS_beta * (pos(p, ke, 1) - CORIOLIS_y0) : 0.0;
            }
        }
    }
    coriolis.UpdateDevice();
}

}  // namespace

AtmosDyn::AtmosDyn(const common::ProcContext& proc, const AtmosMeshRM& mesh, const std::string& conf,
                   common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      coriolis_("CORIOLIS", "s-1", mesh.Mesh().MeshRect2D()),
      driver_(proc, mesh.Mesh(), mesh.Op(), ReadDynParams(conf, tm, tm_process_id_))
{
    SetCoriolis(conf, mesh, coriolis_);
}

void AtmosDyn::SetHydrostaticState(AtmosVars& vars)
{
    auto aux = vars.DynAux();
    driver_.SetHydrostaticState(aux);
}

void AtmosDyn::Update(AtmosVars& vars)
{
    common::ProfScope prof("ATM_DYN_update", 1);
    auto prg = vars.DynPrg();
    auto aux = vars.DynAux();
    driver_.Update(prg, aux, vars.DynTends(), coriolis_);
}

}  // namespace ScaleDG
