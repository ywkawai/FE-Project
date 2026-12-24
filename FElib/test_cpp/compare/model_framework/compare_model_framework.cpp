/*
 * Comparison of the C++ parts to build a model with those of FElib Fortran
 * (compare_model_framework_f.F90). The modes (see the Makefile):
 *   time CONF          TimeManagerComponent and TIME_manager_component: the
 *                      intervals and the flags of every step, in one program
 *   time_error CONF N  the wrong setting N is given to Fortran, which must abort
 *                      (that C++ throws for it is checked in the mode time)
 *   cpp CONF           VarSet          -> history_cpp.*.nc, monitor_cpp.peall
 *   f CONF             ModelVarManager -> history_f.*.nc, monitor_f.peall
 *   cmp NPROCS         compare the files (the history bit for bit, the monitor
 *                      line by line)
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "../compare_netcdf.hpp"
#include "cpp_test_harness.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/mesh_3d.hpp"
#include "felib/model_framework.hpp"

extern "C" {
void felib_cmp_model_tm_init(double dt, int iunit, double dt_restart, int iunit_restart);
int felib_cmp_model_tm_regist(double dt, int iunit);
void felib_cmp_model_tm_check();
void felib_cmp_model_tm_get(double* dtsec, double* dtsec_restart, int* dstep, int* dstep_restart, int* do_step,
                            int* do_restart);
void felib_cmp_model_tm_get_process(int id, double* dtsec, int* dstep, int* inner_itr_num, int* do_step);
void felib_cmp_model_tm_final();
void felib_cmp_model_var_init(int NeGX, int NeGY, int NeGZ, int PolyOrder_h, int PolyOrder_v, int NprcX, int NprcY,
                              double dt);
void felib_cmp_model_var_set(int iv, const double* vals, int Np, int Ne);
void felib_cmp_model_var_put();
}

using namespace FElib;
using namespace FElib::common;
using namespace FElib::test;
using file::FileHistoryMeshField;
using file::FileMonitorMeshField;

namespace {

constexpr const char* kApp = "compare_model_framework";

// ---- the time steps ----------------------------------------------------------------

//! A time and its unit; v < 0: not given.
struct T {
    double v = -1.0;
    int unit = 2;  // 1: MSEC, 2: SEC, 3: MIN, 4: HOUR, 5: DAY
};
struct Setting {
    std::string what;
    T dt, dt_restart;
    std::vector<T> process;
};

std::optional<double> Sec(const T& t)
{
    static const char* const names[] = {"MSEC", "SEC", "MIN", "HOUR", "DAY"};
    if (t.v < 0.0) return std::nullopt;
    return CalendarUnitToSec(t.v, names[t.unit - 1]);
}

TimeManagerComponent MakeCpp(const Setting& s)
{
    const auto st = TimeManagerState();
    TimeManagerComponent tm("COMP", {st.dtsec, st.durationsec}, Sec(s.dt), Sec(s.dt_restart));
    for (const auto& p : s.process) tm.RegistProcess("PROC", Sec(p));
    return tm;
}

void MakeFortran(const Setting& s)
{
    felib_cmp_model_tm_init(s.dt.v, s.dt.unit, s.dt_restart.v, s.dt_restart.unit);
    for (const auto& p : s.process) felib_cmp_model_tm_regist(p.v, p.unit);
}

//! The main loop is of 4 s, 0.2 h (test_*.conf).
const std::vector<Setting> kSettings = {
    {"defaults", {}, {}, {}},
    {"component of 12 s, restart of 1 min", {12.0}, {1.0, 3}, {}},
    {"dynamics of 250 msec (as the inertia gravity wave)", {4.0}, {}, {{250.0, 1}}},
    {"processes of 0.25 s, 8 s, 12 s and the default", {4.0}, {0.1, 4}, {{0.25}, {8.0}, {12.0}, {}}},
    {"inner steps with round-off (0.1 s)", {}, {}, {{0.1}}},
};
const std::vector<Setting> kErrors = {
    {"component of 6 s", {6.0}, {}, {}},
    {"restart of 10 s", {}, {10.0}, {}},
    {"process of 0.3 s", {}, {}, {{0.3}}},
    {"process of 6 s", {}, {}, {{6.0}}},
};

void CompareTime(const Setting& s)
{
    auto tm = MakeCpp(s);
    MakeFortran(s);
    double dt = 0.0, dtr = 0.0;
    int ds = 0, dsr = 0, step = 0, rst = 0;
    felib_cmp_model_tm_get(&dt, &dtr, &ds, &dsr, &step, &rst);
    bool ok = tm.DtSec() == dt && tm.DtSecRestart() == dtr && tm.DStep() == ds && tm.DStepRestart() == dsr;
    bool ok_flags = true;
    int nstep = 0, nrst = 0;
    for (int i = 0; i < TimeManagerState().nstep; ++i) {
        tm.CheckState();
        felib_cmp_model_tm_check();
        felib_cmp_model_tm_get(&dt, &dtr, &ds, &dsr, &step, &rst);
        ok_flags = ok_flags && tm.DoStep() == (step != 0) && tm.DoRestart() == (rst != 0);
        nstep += step;
        nrst += rst;
        for (int p = 0; p < tm.ProcessNum(); ++p) {
            double dtp = 0.0;
            int dsp = 0, inner = 0, dop = 0;
            felib_cmp_model_tm_get_process(p + 1, &dtp, &dsp, &inner, &dop);
            ok = ok && tm.ProcessDtSec(p) == dtp && tm.ProcessDStep(p) == dsp && tm.InnerItrNum(p) == inner;
            ok_flags = ok_flags && tm.DoProcess(p) == (dop != 0);
        }
    }
    felib_cmp_model_tm_final();
    Check(ok, s.what + ": the intervals and the inner steps");
    Check(ok_flags && nrst > 0, s.what + ": the flags of every step (" + std::to_string(nstep) + " steps done, " +
                                    std::to_string(nrst) + " restarts)");
}

int Time(const std::string& conf)
{
    ScaleSetup(kApp, conf);
    ConstSyncFromFortran();
    const int ret = RunScaleMain(kApp, [&] {
        CalendarSetup();
        TimeManagerInit();
        return RunTestMain("compare_model_framework time", [] {
            for (const auto& s : kSettings) CompareTime(s);
            for (const auto& s : kErrors) CheckThrows([&] { MakeCpp(s); }, s.what);
        });
    });
    ScaleFinalize();
    return ret;
}

int TimeError(const std::string& conf, int n)
{
    ScaleSetup(kApp, conf);
    ConstSyncFromFortran();
    CalendarSetup();
    TimeManagerInit();
    MakeFortran(kErrors.at(static_cast<std::size_t>(n)));  // aborts
    ScaleFinalize();
    return 0;
}

// ---- the variables -----------------------------------------------------------------

enum Var { kV1, kV2, kVarNum };

int Write(bool cpp, const std::string& conf)
{
    const ProcContext proc = ScaleSetup(kApp, conf);
    ConstSyncFromFortran();
    const int ret = RunScaleMain(kApp, [&] {
        CalendarSetup();
        TimeManagerInit();
        const double dt = TimeManagerState().dtsec;
        const int nprcy = (proc.nprocs >= 4) ? 2 : 1, nprcx = proc.nprocs / nprcy;
        const element::HexahedralElement elem(3, 2, false);
        const mesh::MeshCubeDom3D mesh(8, 6, 4, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, true, true, false, elem, 1, nprcx, nprcy,
                                       proc.nprocs, proc.myrank);
        model_framework::VarSet3D vars(mesh, {{kV1, "V1", "variable one", "kg/m3", 3, "XYZ", ""},
                                              {kV2, "V2", "variable two", "m/s", 3, "XYZ", ""}});
        std::optional<FileHistoryMeshField> hist;
        if (cpp) {
            hist.emplace(mesh);
            FileMonitorMeshField::Setup(dt);
            FileMonitorMeshField::SetDim(mesh, "ATM3D");
            vars.RegisterHistory(kV1);
            vars.RegisterMonitor(kV1, "ATM3D");
            vars.RegisterHistory(kV2);
        } else {
            felib_cmp_model_var_init(8, 6, 4, 3, 2, nprcx, nprcy, dt);
        }

        const auto put = [&] {
            const double t = TimeManagerState().nowsec;
            const auto& lc = mesh.LocalMesh(0);
            const auto x = lc.pos_en();
            const std::size_t np = x.extent(0), ne = static_cast<std::size_t>(lc.Ne());
            for (int iv = 0; iv < kVarNum; ++iv) {
                auto val = vars[iv].Local(0).val();
                std::vector<double> buf(np * ne);
                for (std::size_t ke = 0; ke < ne; ++ke) {
                    for (std::size_t p = 0; p < np; ++p) {
                        val(p, ke) = std::sin(3.0 * x(p, ke, 0) + iv) * x(p, ke, 1) + x(p, ke, 2) + 0.01 * t + 1.0;
                        buf[p + ke * np] = val(p, ke);
                    }
                }
                vars[iv].UpdateDevice();
                if (!cpp) felib_cmp_model_var_set(iv + 1, buf.data(), static_cast<int>(np), static_cast<int>(ne));
            }
            if (cpp) {
                vars.PutMonitor();
                vars.PutHistory(*hist);
            } else {
                felib_cmp_model_var_put();
            }
            FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);
            FileHistoryMeshField::Write();
        };
        while (true) {
            TimeManagerCheckState();
            if (TimeManagerState().doresume) put();
            TimeManagerAdvance();
            FileHistoryMeshField::SetNowDate();
            put();
            if (TimeManagerState().doend) break;
        }
        FileMonitorMeshField::Finalize();
        FileHistoryMeshField::Finalize();
        TimeManagerFinal();
        return 0;
    });
    ScaleFinalize();
    return ret;
}

std::vector<std::string> ReadLines(const std::string& fname)
{
    std::ifstream ifs(fname);
    if (!ifs) throw std::runtime_error("cannot open " + fname);
    std::vector<std::string> lines;
    for (std::string line; std::getline(ifs, line);) lines.push_back(line);
    return lines;
}

int Compare(int nprocs)
{
    return RunTestMain("compare_model_framework cmp", [&] {
        for (int r = 0; r < nprocs; ++r) {
            char suffix[32];
            std::snprintf(suffix, sizeof(suffix), ".pe%06d.nc", r);
            netcdf_compare::CompareFiles(std::string("history_cpp") + suffix, std::string("history_f") + suffix);
        }
        const auto m1 = ReadLines("monitor_cpp.peall"), m2 = ReadLines("monitor_f.peall");
        Check(m1.size() >= 3 && m1 == m2, "monitor: the same " + std::to_string(m1.size()) + " lines");
        Check(!m1.empty() && m1[0].find("V1") != std::string::npos && m1[0].find("V2") == std::string::npos,
              "monitor: only V1");
    });
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 3 && mode == "time") return Time(argv[2]);
    if (argc == 4 && mode == "time_error") return TimeError(argv[2], std::stoi(argv[3]));
    if (argc == 3 && mode == "cpp") return Write(true, argv[2]);
    if (argc == 3 && mode == "f") return Write(false, argv[2]);
    if (argc == 3 && mode == "cmp") return Compare(std::stoi(argv[2]));
    std::cerr << "usage: see the head of compare_model_framework.cpp\n";
    return 2;
}
