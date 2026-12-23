/*
 * @par Description
 * The regional atmospheric model (a thin C++ version of scale-dg of
 * model/atm_nonhydro3d, mod_dg_driver), with the dynamical core only, for the
 * test case inertia_gravity_wave.
 *
 * Usage: mpiexec -n NprcX*NprcY ./dg_run run.conf
 *
 * The configuration file is the same as that of scale-dg. The groups read:
 *   PARAM_IO, PARAM_PROF, PARAM_CONST, PARAM_CALENDAR, PARAM_TIME  (Fortran, SCALE / FElib)
 *   PARAM_RESTART                    (file::FileRestartMeshField)
 *   PARAM_FILE_HISTORY, HISTORY_ITEM (SCALE FILE_HISTORY)
 *   PARAM_MONITOR, MONITOR_ITEM      (SCALE MONITOR)
 *   PARAM_ATMOS                      (TIME_DT, TIME_DT_RESTART)
 *   PARAM_ATMOS_MESH                 (AtmosMesh)
 *   PARAM_ATMOS_VARS                 (CHECK_RANGE)
 *   PARAM_ATMOS_DYN, PARAM_ATMOS_DYN_CORIOLIS, PARAM_ATMOS_DYN_BND
 *   PARAM_USER                       (USER_do: the history of PRES_diff)
 * The other groups (e.g. PARAM_EXP, PARAM_MESHFIELD_STATISTICS) are not read.
 *
 * One step of the atmosphere (TIME_DT of PARAM_ATMOS, which must be that of
 * PARAM_TIME) is nint(TIME_DT / TIME_DT of PARAM_ATMOS_DYN) steps of the
 * dynamical core. The order of the operations in a step, and the variables of
 * the history (DDENS, PT, U, W, PRES_diff), the monitor (DDENS, ENGT, ENGP,
 * ENGK, ENGI) and the restart files are those of scale-dg.
 *
 * Differences from scale-dg:
 *  - The range check (CHECK_RANGE) does not write the statistics of U, V, W to
 *    the log; CHECK_TOTAL and the monitor item QTOT are not supported.
 *  - The modal filter, the numerical diffusion and the sponge layer of the
 *    dynamical core, the physics and the tracers are not supported.
 *
 * @author Yuta Kawai, Team SCALE
 */

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

#include "atmos_model.hpp"

namespace {

using namespace FElib;
using namespace FElib::common;
using namespace FElibSample::atm;
using file::FileHistoryMeshField;
using file::FileMonitorMeshField;
using std::size_t;

#ifndef SCALE_DG_VERSION
#define SCALE_DG_VERSION ""
#endif
//! H_SOURCE of the output files, as in Fortran (MODELNAME)
constexpr const char* kAppName = "SCALE-DG ver. " SCALE_DG_VERSION;

//! The settings of the time steps of the atmosphere (PARAM_ATMOS).
struct AtmosParams {
    double TIME_DT = 0.0;          //!< [s]
    double TIME_DT_RESTART = 0.0;  //!< [s]
};

double ToSec(double v, const std::string& unit, const char* who)
{
    if (unit == "SEC" || unit == "sec" || unit == "S" || unit == "s") return v;
    if (unit == "MIN" || unit == "min") return v * 60.0;
    if (unit == "HOUR" || unit == "hour" || unit == "HR" || unit == "hr") return v * 3600.0;
    if (unit == "DAY" || unit == "day") return v * 86400.0;
    throw std::invalid_argument(std::string(who) + ": unsupported unit " + unit);
}

AtmosParams ReadAtmosParams(const std::string& conf)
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
    if (!ACTIVATE_FLAG || !ATMOS_DYN_DO || ATMOS_MESH_TYPE != "REGIONAL" || ATMOS_PHY_SF_DO || ATMOS_PHY_TB_DO ||
        ATMOS_PHY_MP_DO || ATMOS_PHY_MAC_DO || ATMOS_PHY_RD_DO || ATMOS_PHY_CP_DO || ATMOS_PHY_BL_DO || ATMOS_USE_QV) {
        throw std::invalid_argument("PARAM_ATMOS: only the dynamics of the dry atmosphere on the regional mesh");
    }
    const auto st = TimeManagerState();
    AtmosParams p;
    p.TIME_DT = (TIME_DT == undef) ? st.dtsec : ToSec(TIME_DT, TIME_DT_UNIT, "PARAM_ATMOS");
    p.TIME_DT_RESTART =
        (TIME_DT_RESTART == undef) ? st.durationsec : ToSec(TIME_DT_RESTART, TIME_DT_RESTART_UNIT, "PARAM_ATMOS");
    if (std::abs(p.TIME_DT - st.dtsec) > 1.0e-10) {
        throw std::invalid_argument("PARAM_ATMOS: TIME_DT must be TIME_DT of PARAM_TIME");
    }
    return p;
}

//! PARAM_ATMOS_DYN and PARAM_ATMOS_DYN_BND, to the parameters of the driver.
fd::DriverNonhydro3DParams ReadDynParams(const std::string& conf, double atmos_dt)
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
    if (MODALFILTER_FLAG || NUMDIFF_FLAG || SPONGELAYER_FLAG || ONLY_TRACERADV_FLAG || HIDE_MPI_COMM_FLAG) {
        throw std::invalid_argument(
            "PARAM_ATMOS_DYN: the modal filter, the numerical diffusion, the sponge layer, ONLY_TRACERADV and "
            "HIDE_MPI_COMM are not supported");
    }
    fd::DriverNonhydro3DParams p;
    p.eqs_type = EQS_TYPE;
    p.tint_type = TINTEG_TYPE;
    p.dt = (TIME_DT == Const().UNDEF8) ? atmos_dt : ToSec(TIME_DT, TIME_DT_UNIT, "PARAM_ATMOS_DYN");

    auto& b = p.bnd;
    using namespace FElib::fluid_dyn_solver;
#define BND(name, i) {#name "_vel_bc", b.vel_bc[i]}, {#name "_thermal_bc", b.thermal_bc[i]}, \
                     {#name "_thermal_fixval", b.thermal_fixval[i]}
    ReadNamelist(conf, "PARAM_ATMOS_DYN_BND",
                 {BND(btm, kDomBndBtm), BND(top, kDomBndTop), BND(north, kDomBndNorth), BND(south, kDomBndSouth),
                  BND(east, kDomBndEast), BND(west, kDomBndWest)},
                 "ATMOS_DYN_BND_setup");
#undef BND
    return p;
}

//! The Coriolis parameter (PARAM_ATMOS_DYN_CORIOLIS; CORIOLIS_type NONE or PLANE).
void SetCoriolis(const std::string& conf, const AtmosMesh& am, MeshField2D& coriolis)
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

//! The model: the atmosphere with the dynamical core, and its outputs.
class Model {
public:
    Model(const ProcContext& proc, const std::string& conf, file::FileRestartMeshField& restart)
        : proc_(proc),
          restart_(restart),
          atm_prm_(ReadAtmosParams(conf)),
          am_(proc, CheckNprc(ReadMeshParams(conf), proc.nprocs)),
          vars_(am_),
          rst_(restart_, "ATMOS", AtmosVars::kRestartVarNum, am_.Mesh()),
          hist_(am_.Mesh()),
          coriolis_("CORIOLIS", "s-1", am_.Mesh().MeshRect2D()),
          work_("work", "-", am_.Mesh())
    {
        FileMonitorMeshField::SetDim(am_.Mesh(), "ATM3D");

        bool CHECK_RANGE = false, CHECK_TOTAL = false;
        std::string PHY_PREPROC_FILE_BASENAME = "phy_preoperation";
        ReadNamelist(conf, "PARAM_ATMOS_VARS",
                     {{"PHY_PREPROC_FILE_BASENAME", PHY_PREPROC_FILE_BASENAME},
                      {"CHECK_RANGE", CHECK_RANGE},
                      {"CHECK_TOTAL", CHECK_TOTAL}},
                     "AtmosVars_Init");
        if (CHECK_TOTAL) throw std::invalid_argument("PARAM_ATMOS_VARS: CHECK_TOTAL is not supported");
        check_range_ = CHECK_RANGE;

        // the history and the monitor, in the order of the registration of Fortran
        const auto& P = AtmosVars::kPrgInfo;
        const auto& A = AtmosVars::kAuxInfo;
        hst_DDENS_ = FileHistoryMeshField::Reg(P[AtmosVars::DDENS].name, P[AtmosVars::DDENS].desc,
                                               P[AtmosVars::DDENS].unit, "XYZ");
        hst_PT_ = FileHistoryMeshField::Reg(A[AtmosVars::PT].name, A[AtmosVars::PT].desc, A[AtmosVars::PT].unit, "XYZ");
        hst_U_ = FileHistoryMeshField::Reg("U", "velocity u", "m/s", "XYZ");
        hst_W_ = FileHistoryMeshField::Reg("W", "velocity w", "m/s", "XYZ");
        mon_DDENS_ = FileMonitorMeshField::Reg(P[AtmosVars::DDENS].name, P[AtmosVars::DDENS].desc,
                                               std::string(P[AtmosVars::DDENS].unit) + "*m3", "ATM3D");
        mon_ENGT_ = FileMonitorMeshField::Reg("ENGT", "total     energy", "J", "ATM3D");
        mon_ENGP_ = FileMonitorMeshField::Reg("ENGP", "potential energy", "J", "ATM3D");
        mon_ENGK_ = FileMonitorMeshField::Reg("ENGK", "kinetic   energy", "J", "ATM3D");
        mon_ENGI_ = FileMonitorMeshField::Reg("ENGI", "internal  energy", "J", "ATM3D");

        bool USER_do = false;
        ReadNamelist(conf, "PARAM_USER", {{"USER_do", USER_do}}, "USER_setup");
        if (USER_do) hst_PRES_diff_ = FileHistoryMeshField::Reg("PRES_diff", "perturbation of PRES", "Pa", "XYZ");

        // the dynamical core
        dyn_prm_ = ReadDynParams(conf, atm_prm_.TIME_DT);
        dyn_itr_num_ = std::max(static_cast<int>(std::lround(atm_prm_.TIME_DT / dyn_prm_.dt)), 1);
        SetCoriolis(conf, am_, coriolis_);
        dyn_ = std::make_unique<fd::AtmDynDGMDriverNonhydro3D>(proc, am_.Mesh(), am_.Op(), dyn_prm_);

        // as Fortran TIME_manager_component_Init
        const double dt = TimeManagerState().dtsec;
        dstep_restart_ = static_cast<int>(std::lround(atm_prm_.TIME_DT_RESTART / dt));
        if (std::abs(atm_prm_.TIME_DT_RESTART - dstep_restart_ * dt) > 1.0e-6) {
            throw std::invalid_argument("delta t(ATMOS_RESTART) must be a multiple of delta t: " +
                                        std::to_string(atm_prm_.TIME_DT_RESTART) + ", " +
                                        std::to_string(dstep_restart_ * dt));
        }
    }

    //! The component ATMOS of TIME_manager_checkstate: whether the restart data are written at this step.
    void CheckState()
    {
        do_restart_ = false;
        if (++res_step_restart_ == dstep_restart_) {
            do_restart_ = true;
            res_step_restart_ = 0;
        }
    }

    //! Reads the initial state (Fortran restart_read), then puts the history and the monitor.
    void ReadRestart()
    {
        ProfScope prof("ATM_restart_read", 1);
        vars_.ReadRestart(rst_);
        auto aux = vars_.DynAux();
        dyn_->SetHydrostaticState(aux);
        History();
        Monitor();
    }

    //! One step of the atmosphere (Fortran Atmos_update): the steps of the dynamical core.
    void Update()
    {
        ProfScope prof("ATM_update", 1);
        auto prg = vars_.DynPrg();
        auto aux = vars_.DynAux();
        const auto tp = vars_.DynTends();
        for (int i = 0; i < dyn_itr_num_; ++i) dyn_->Update(prg, aux, tp, coriolis_);
        utility::Fence();
        if (check_range_) vars_.CheckRange();
    }

    //! Writes the restart data if it is time (Fortran restart_write).
    void WriteRestart()
    {
        if (!restart_.FlagOutput() || !do_restart_) return;
        ProfScope prof("ATM_restart_write", 1);
        vars_.WriteRestart(rst_, proc_.comm);
    }

    //! The monitor items (Fortran AtmosVars Monitor).
    void Monitor()
    {
        ProfScope prof("ATM_monitor", 1);
        FileMonitorMeshField::Put(mon_DDENS_, vars_.PrgVar(AtmosVars::DDENS));
        const std::pair<int, const char*> items[] = {
            {mon_ENGT_, "ENGT"}, {mon_ENGP_, "ENGP"}, {mon_ENGK_, "ENGK"}, {mon_ENGI_, "ENGI"}};
        for (const auto& it : items) {
            if (it.first <= 0) continue;
            vars_.CalcDiagVar(it.second, work_);
            FileMonitorMeshField::Put(it.first, work_);
        }
    }

    //! The history items (Fortran USER_calc_tendency and AtmosVars History).
    void History()
    {
        ProfScope prof("ATM_history", 1);
        const std::pair<int, const char*> items[] = {
            {hst_PRES_diff_, "PRES_diff"}, {hst_PT_, "PT"}, {hst_U_, "U"}, {hst_W_, "W"}};
        if (hst_DDENS_ > 0 && FileHistoryMeshField::Query(hst_DDENS_)) {
            hist_.Put(hst_DDENS_, vars_.PrgVar(AtmosVars::DDENS));
        }
        for (const auto& it : items) {
            if (it.first <= 0 || !FileHistoryMeshField::Query(it.first)) continue;
            vars_.CalcDiagVar(it.second, work_);
            hist_.Put(it.first, work_);
        }
    }

private:
    static MeshParams CheckNprc(const MeshParams& p, int nprocs)
    {
        if (p.NprcX * p.NprcY != nprocs) {
            throw std::invalid_argument("PARAM_ATMOS_MESH: NprcX * NprcY must be the number of processes");
        }
        return p;
    }

    ProcContext proc_;
    file::FileRestartMeshField& restart_;
    AtmosParams atm_prm_;
    AtmosMesh am_;
    AtmosVars vars_;
    file::FileRestartMeshFieldComponent rst_;
    FileHistoryMeshField hist_;
    MeshField2D coriolis_;
    MeshField3D work_;
    fd::DriverNonhydro3DParams dyn_prm_;
    int dyn_itr_num_ = 1;
    std::unique_ptr<fd::AtmDynDGMDriverNonhydro3D> dyn_;
    bool check_range_ = false;
    int hst_DDENS_ = -1, hst_PT_ = -1, hst_U_ = -1, hst_W_ = -1, hst_PRES_diff_ = -1;
    int mon_DDENS_ = -1, mon_ENGT_ = -1, mon_ENGP_ = -1, mon_ENGK_ = -1, mon_ENGI_ = -1;
    int dstep_restart_ = 0, res_step_restart_ = 0;
    bool do_restart_ = false;
};

}  // namespace

int main(int argc, char** argv)
{
    const std::string conf = (argc > 1) ? argv[1] : "";
    const ProcContext proc = ScaleSetup(kAppName, conf);
    ConstSyncFromFortran();

    const int ret = RunScaleMain("dg_run", [&] {
        ProfScope prof_total("total", 0);
        std::unique_ptr<file::FileRestartMeshField> restart;
        std::unique_ptr<Model> model;
        {
            ProfScope prof("init", 1);
            CalendarSetup();
            restart = std::make_unique<file::FileRestartMeshField>(conf, proc.myrank);
            // the start time from the restart file if TIME_STARTDATE is not given
            TimeManagerInit(true, restart->Info().in_basename);
            FileMonitorMeshField::Setup(TimeManagerState().dtsec);
            model = std::make_unique<Model>(proc, conf, *restart);
            TimeManagerReportIntervals();
        }

        ProfScope prof_main("main", 1);
        while (true) {
            TimeManagerCheckState();
            model->CheckState();
            if (TimeManagerState().doresume) {
                model->ReadRestart();
                FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);
                FileHistoryMeshField::Write();
            }

            TimeManagerAdvance();
            FileHistoryMeshField::SetNowDate();

            model->Update();
            model->Monitor();
            model->WriteRestart();
            FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);
            model->History();
            FileHistoryMeshField::Write();

            if (TimeManagerState().doend) break;
        }

        ProfScope prof("final", 1);
        model.reset();
        FileMonitorMeshField::Finalize();
        FileHistoryMeshField::Finalize();
        TimeManagerFinal();
        return 0;
    });
    ProfReport();
    ScaleFinalize();
    return ret;
}
