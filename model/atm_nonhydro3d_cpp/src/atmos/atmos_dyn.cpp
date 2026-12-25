/*
 * @par Description
 * See atmos_dyn.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_dyn.hpp"

#include <optional>
#include <stdexcept>
#include <vector>

#include "atmos/atmos_mesh_gm.hpp"
#include "atmos/atmos_mesh_rm.hpp"

namespace ScaleDG {

using namespace FElib;
namespace fd = FElib::fluid_dyn_solver;
using common::Const;
using common::CoriolisParam;
using common::CoriolisType;
using common::ReadNamelist;
using data::MeshField2D;
using data::MeshField3D;
using std::size_t;

namespace {

//! The group of the parameters of a modal filter (PARAM_ATMOS_DYN_MODALFILTER, PARAM_ATMOS_DYN_TRACER_MODALFILTER).
void ReadModalFilter(const std::string& conf, const std::string& group, const std::string& who,
                     element::ModalFilterParams& h, element::ModalFilterParams& v)
{
    ReadNamelist(conf, group,
                 {{"MF_ETAC_h", h.etac}, {"MF_ALPHA_h", h.alpha}, {"MF_ORDER_h", h.order},
                  {"MF_ETAC_v", v.etac}, {"MF_ALPHA_v", v.alpha}, {"MF_ORDER_v", v.order}},
                 who);
}

//! PARAM_ATMOS_DYN_NUMDIFF
fd::NumdiffParams ReadNumdiffParams(const std::string& conf, double dt)
{
    fd::NumdiffParams p;
    p.dt = dt;
    ReadNamelist(conf, "PARAM_ATMOS_DYN_NUMDIFF",
                 {{"ND_LAPLACIAN_NUM", p.laplacian_num}, {"ND_COEF_h", p.coef_h}, {"ND_COEF_v", p.coef_v},
                  {"ND_DIFFUSE_DENS", p.diffuse_dens}, {"ND_DIFFUSE_QTRC", p.diffuse_qtrc},
                  {"ND_THERM_TYPE", p.therm_type}, {"ND_NSUBSTEP", p.nsubstep}, {"ND_BATCH_SIZE", p.batch_size}},
                 "ATMOS_DYN_setup_numdiff");
    return p;
}

//! PARAM_ATMOS_DYN, PARAM_ATMOS_DYN_MODALFILTER, PARAM_ATMOS_DYN_TRACER_MODALFILTER, PARAM_ATMOS_DYN_BND
//! and, with SPONGELAYER_FLAG, PARAM_ATMOS_DYN_SPONGELAYER and, with HEVI, PARAM_ATMOS_DYN_HEVI_VI_SOLVER,
//! to the parameters of the drivers (that of the tracers: trc),
//! and, with NUMDIFF_FLAG, PARAM_ATMOS_DYN_NUMDIFF to numdiff.
//! Registers the process ATMOS_DYN, whose step is that of the drivers.
fd::DriverNonhydro3DParams ReadDynParams(const std::string& conf, common::TimeManagerComponent& tm, int& process_id,
                                         fd::DriverTrcAdv3DParams& trc, std::optional<fd::NumdiffParams>& numdiff)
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
    if (HIDE_MPI_COMM_FLAG) throw std::invalid_argument("PARAM_ATMOS_DYN: HIDE_MPI_COMM is not supported");
    fd::DriverNonhydro3DParams p;
    p.eqs_type = EQS_TYPE;
    p.tint_type = TINTEG_TYPE;
    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_DYN", dt);
    p.dt = tm.ProcessDtSec(process_id);

    p.modal_filter_flag = MODALFILTER_FLAG;
    if (MODALFILTER_FLAG) {
        ReadModalFilter(conf, "PARAM_ATMOS_DYN_MODALFILTER", "ATMOS_DYN_setup_modalfilter", p.mf_h, p.mf_v);
    }

    p.sponge_layer_flag = SPONGELAYER_FLAG;
    if (SPONGELAYER_FLAG) {
        ReadNamelist(conf, "PARAM_ATMOS_DYN_SPONGELAYER",
                     {{"SL_WDAMP_TAU", p.sponge.wdamp_tau}, {"SL_WDAMP_HEIGHT", p.sponge.wdamp_height},
                      {"SL_WDAMP_LAYER", p.sponge.wdamp_layer}, {"SL_HORIVELDAMP_FLAG", p.sponge.hveldamp}},
                     "ATMOS_DYN_setup_spongelayer");
    }

    trc.tint_type = TINTEG_TYPE_TRACER;
    trc.dt = p.dt;
    trc.only_traceradv = ONLY_TRACERADV_FLAG;
    trc.disable_limiter = TRACERADV_DISABLE_LIMITER;
    trc.modal_filter_flag = TRACERADV_MODALFILTER_FLAG;
    if (TRACERADV_MODALFILTER_FLAG) {
        ReadModalFilter(conf, "PARAM_ATMOS_DYN_TRACER_MODALFILTER", "ATMOS_DYN_TRCADV3D_setup_modalfilter", trc.mf_h,
                        trc.mf_v);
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
    if (NUMDIFF_FLAG) numdiff = ReadNumdiffParams(conf, p.dt);
    return p;
}

//! The Coriolis parameter (PARAM_ATMOS_DYN_CORIOLIS).
void SetCoriolis(const std::string& conf, const AtmosMesh& am, MeshField2D& coriolis)
{
    const auto* rm = dynamic_cast<const AtmosMeshRM*>(&am);
    std::string CORIOLIS_type = "NONE";
    double CORIOLIS_f0 = 0.0, CORIOLIS_beta = 0.0;
    double CORIOLIS_y0 = rm ? 0.5 * (rm->Params().dom_ymax + rm->Params().dom_ymin) : 0.0;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS_DYN_CORIOLIS",
                 {NML(CORIOLIS_type), NML(CORIOLIS_f0), NML(CORIOLIS_beta), NML(CORIOLIS_y0)},
                 "AtmosDyn_setup_coriolis");
#undef NML
    auto cor = CoriolisParam::None();
    switch (common::CoriolisTypeFromName(CORIOLIS_type)) {
        case CoriolisType::kNone: break;
        case CoriolisType::kPlane: cor = CoriolisParam::Plane(CORIOLIS_f0, CORIOLIS_beta, CORIOLIS_y0); break;
        case CoriolisType::kSphere:
            if (rm) throw std::invalid_argument("PARAM_ATMOS_DYN_CORIOLIS: SPHERE is only for the global mesh");
            cor = CoriolisParam::Sphere();
            break;
    }
    for (int n = 0; n < am.Mesh().LocalMeshNum(); ++n) {
        const auto pos = am.Mesh().Mesh2D().LocalMesh(n).pos_en();
        const auto lat = am.Mesh().LocalMesh(n).lat2D();
        const auto f = coriolis.Local(n).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) f(p, ke) = cor(pos(p, ke, 1), lat(p, ke));
        }
    }
    coriolis.UpdateDevice();
}

//! The dynamical core of the mesh.
fd::AtmDynDGMDriverNonhydro3D MakeDriver(const common::ProcContext& proc, const AtmosMesh& mesh,
                                         const fd::DriverNonhydro3DParams& params)
{
    if (const auto* gm = dynamic_cast<const AtmosMeshGM*>(&mesh)) {
        return fd::AtmDynDGMDriverNonhydro3D(proc, gm->Mesh(), mesh.Op(), params);
    }
    return fd::AtmDynDGMDriverNonhydro3D(proc, dynamic_cast<const AtmosMeshRM&>(mesh).Mesh(), mesh.Op(), params);
}

}  // namespace

AtmosDyn::AtmosDyn(const common::ProcContext& proc, const AtmosMesh& mesh, const std::string& conf,
                   common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      coriolis_("CORIOLIS", "s-1", mesh.Mesh().Mesh2D()),
      driver_(MakeDriver(proc, mesh, ReadDynParams(conf, tm, tm_process_id_, trc_params_, numdiff_params_)))
{
    SetCoriolis(conf, mesh, coriolis_);

    std::vector<fd::TracerSpec> tracers;
    for (int iq = 0; iq < common::TracerNum(); ++iq) {
        const auto t = common::TracerGet(iq);
        tracers.push_back({t.name, t.attr.advc != 0, t.attr.mass != 0});
    }
    if (tracers.empty() && trc_params_.only_traceradv) {
        throw std::invalid_argument("PARAM_ATMOS_DYN: ONLY_TRACERADV_FLAG, but no tracer is registered");
    }
    if (tracers.empty() && !numdiff_params_) return;

    const auto* rm = dynamic_cast<const AtmosMeshRM*>(&mesh);
    if (!tracers.empty()) {
        if (rm) {
            trc_driver_.emplace(proc, rm->Mesh(), mesh.Op(), driver_.BoundaryCond(), trc_params_, tracers);
        } else {
            trc_driver_.emplace(proc, dynamic_cast<const AtmosMeshGM&>(mesh).Mesh(), mesh.Op(),
                                driver_.BoundaryCond(), trc_params_, tracers);
        }
    }
    if (numdiff_params_) {
        if (!rm) throw std::invalid_argument("AtmosDyn: NUMDIFF_FLAG is not supported yet on the global mesh");
        numdiff_.emplace(proc, rm->Mesh(), mesh.Op(), driver_.BoundaryCond(), *numdiff_params_, tracers);
    }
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
    if (!trc_params_.only_traceradv) {
        common::ProfScope prof_core("ATM_DYN_core", 2);
        std::optional<fd::TracerMassFlux> mflx;
        if (trc_driver_) mflx.emplace(trc_driver_->MassFlux());
        driver_.Update(prg, aux, vars.DynTends(), coriolis_, mflx ? &*mflx : nullptr);
    }
    std::vector<MeshField3D*> qtrc;
    for (auto& q : vars.Tracers()) qtrc.push_back(&q);
    if (trc_driver_) {
        common::ProfScope prof_trc("ATM_DYN_qtracer", 2);
        std::vector<const MeshField3D*> rhoq_tp;
        for (const auto& t : vars.TracerTends()) rhoq_tp.push_back(&t);
        trc_driver_->Update(qtrc, rhoq_tp, prg, aux);
    }
    if (numdiff_) {
        common::ProfScope prof_nd("ATM_DYN_numfilter", 2);
        numdiff_->Apply(prg, aux, qtrc);
    }
}

}  // namespace ScaleDG
