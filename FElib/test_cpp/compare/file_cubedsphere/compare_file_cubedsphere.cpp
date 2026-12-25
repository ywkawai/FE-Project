/*
 * Comparison of the files of the cubed-sphere meshes (history, restart, monitor)
 * written and read by the C++ layer (FElib/src_cpp/file) with those of FElib Fortran
 * (compare_file_cubedsphere_f.F90). The layers themselves are compared in detail by
 * compare/file_{base,history,restart,monitor}; this program is for the mesh.
 *
 * The program is run five times for each case (see the Makefile):
 *   compare_file_cubedsphere cpp  test_cpp.conf CASE NLOCAL   C++ writes the files *_cpp*
 *   compare_file_cubedsphere f    test_f.conf   CASE NLOCAL   Fortran writes the files *_f*
 *   compare_file_cubedsphere rcpp test_rc.conf  CASE NLOCAL   C++ reads the restart files of Fortran
 *   compare_file_cubedsphere rf   test_rf.conf  CASE NLOCAL   Fortran reads those of C++
 *   compare_file_cubedsphere cmp  NPROCS                      compare the files
 * The cases are
 *   2d  MeshCubedSphereDom2D, 4 x 4 elements on each panel, p = 3; q and qs (XY)
 *   3d  MeshCubedSphereDom3D, 3 layers, p_v = 2; q (XYZ), and qs (XY) on the horizontal
 *       plane if the process has one panel, else (XYZ): the files of a 3D mesh have
 *       no room for the 2D fields of several panels
 * with NLOCAL local meshes per process. The panels are split into n x n tiles with
 * nprocs * NLOCAL = 6 n^2; Fortran does not split them if nprocs <= 6, so that the case
 * of 6 processes with NLOCAL = 4 is compared with NLOCAL = 1 of Fortran (the same files).
 *
 * The history and restart files must be the same bit for bit (but the creation time
 * and the rank), the monitor files line by line, and the values read must be the values written.
 */

#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "compare/compare_netcdf.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "file/scale_file_history_meshfield.hpp"
#include "file/scale_file_monitor_meshfield.hpp"
#include "file/scale_file_restart_meshfield.hpp"
#include "mesh/scale_mesh_cubedspheredom2d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

extern "C" {
//! NeGZ = 0: 2D. qs_h: qs is on the horizontal plane (3D).
void felib_cmp_fcs_f_init(int NeG, int NeGZ, int PolyOrder_h, int PolyOrder_v, double RPlanet, double zmin,
                          double zmax, int NLocalMeshPerPrc, int qs_h);
void felib_cmp_fcs_f_set(int ifield, int lcdomID, const double* vals, int n);
void felib_cmp_fcs_f_get(int ifield, int lcdomID, double* vals, int n);
void felib_cmp_fcs_f_out_setup(double dt);
void felib_cmp_fcs_f_out(int nowstep);
void felib_cmp_fcs_f_out_final();
void felib_cmp_fcs_f_restart_write();
void felib_cmp_fcs_f_restart_read();
void felib_cmp_fcs_f_final();
}

using namespace FElib;
using namespace FElib::test;
using file::FileHistoryMeshField;
using file::FileMonitorMeshField;

namespace {

constexpr int kNeG = 4, kNeGZ = 3, kPolyOrder = 3, kPolyOrderV = 2;
constexpr double kRPlanet = 6.37122e6, kZmin = 0.0, kZmax = 1.2e4;
const char* const kTimeLabel = "20000101-000000.500";

//! The values (Np, Ne) of field f (1: q, 2: qs) on local mesh lc at time t.
template <typename LocalMeshT>
std::vector<double> Values(const LocalMeshT& lc, int f, double t)
{
    const auto pos = lc.pos_en();
    const std::size_t np = pos.extent(0), ne = static_cast<std::size_t>(lc.Ne()), nd = pos.extent(2);
    std::vector<double> v(np * ne);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            const double x = pos(p, ke, 0), y = pos(p, ke, 1), z = nd > 2 ? pos(p, ke, 2) / kZmax : 0.0;
            v[p + ke * np] = (f == 1) ? std::sin(3.0 * x - t) * std::cos(2.0 * y) * (1.0 + z) + 10.0 * lc.PanelID()
                                      : 300.0 + std::exp(x * y) + z + t + lc.PanelID() / 3.0;
        }
    }
    return v;
}

template <typename FieldT>
void SetField(FieldT& field, int f, double t)
{
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const std::vector<double> v = Values(field.Mesh().LocalMesh(n), f, t);
        auto val = field.Local(n).val();
        const std::size_t np = val.extent(0);
        for (std::size_t i = 0; i < v.size(); ++i) val(i % np, i / np) = v[i];
    }
    field.UpdateDevice();
}

//! The number of the values of a field that are not those of Values, read by get(n, i).
template <typename MeshT, typename GetFn>
std::size_t CountDiff(const MeshT& mesh, int f, double t, GetFn&& get)
{
    std::size_t nd = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const std::vector<double> v = Values(mesh.LocalMesh(n), f, t);
        const std::vector<double> r = get(n, v.size());
        for (std::size_t i = 0; i < v.size(); ++i) nd += (r[i] != v[i]) ? 1 : 0;
    }
    return nd;
}

template <typename MeshT>
void SetFortran(const MeshT& mesh, int f, double t)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const std::vector<double> v = Values(mesh.LocalMesh(n), f, t);
        felib_cmp_fcs_f_set(f, n, v.data(), static_cast<int>(v.size()));
    }
}

//! FieldT, MeshT: of q; FieldST, MeshST: of qs. dt, dts: their dimension types (the type of the file, the ID).
struct DimType {
    std::string type;
    int id;
};

template <typename FieldT, typename FieldST, typename MeshT, typename MeshST>
void Run(bool cpp, bool write, const std::string& conf, const common::ProcContext& proc, const MeshT& mesh,
         const MeshST& mesh_s, const DimType& dt, const DimType& dts)
{
    const auto step = [] {
        common::TimeManagerCheckState();
        common::TimeManagerAdvance();
    };
    FieldT q("q", "1", mesh);
    FieldST qs("qs", "K", mesh_s);
    const auto now = [] { return common::TimeManagerState().nowsec; };

    if (!write) {
        step();
        step();
        std::size_t nd = 0;
        if (cpp) {
            file::FileRestartMeshField restart(conf, proc.myrank);
            file::FileRestartMeshFieldComponent rs(restart, "ATMOS", 2, mesh);
            rs.Open();
            rs.ReadVar(dt.id, "q", q);
            rs.ReadVar(dts.id, "qs", qs);
            rs.Close();
            const auto get = [](const auto& field) {
                return [&field](int n, std::size_t size) {
                    const auto val = field.Local(n).val();
                    std::vector<double> r(size);
                    for (std::size_t i = 0; i < size; ++i) r[i] = val(i % val.extent(0), i / val.extent(0));
                    return r;
                };
            };
            nd = CountDiff(mesh, 1, now(), get(q)) + CountDiff(mesh_s, 2, now(), get(qs));
        } else {
            felib_cmp_fcs_f_restart_read();
            const auto get = [](int f) {
                return [f](int n, std::size_t size) {
                    std::vector<double> r(size);
                    felib_cmp_fcs_f_get(f, n, r.data(), static_cast<int>(size));
                    return r;
                };
            };
            nd = CountDiff(mesh, 1, now(), get(1)) + CountDiff(mesh_s, 2, now(), get(2));
        }
        Check(nd == 0, std::string(cpp ? "C++" : "Fortran") + " reads the restart data of the other (" +
                           std::to_string(nd) + " values differ)");
        return;
    }

    std::unique_ptr<FileHistoryMeshField> hist;
    int hq = -1, hqs = -1, mq = -1, mqs = -1;
    const double dtsec = common::TimeManagerState().dtsec;
    if (cpp) {
        hist = std::make_unique<FileHistoryMeshField>(mesh);
        hq = FileHistoryMeshField::Reg("q", "q", "1", dt.type);
        hqs = FileHistoryMeshField::Reg("qs", "qs", "K", dts.type);
        FileMonitorMeshField::Setup(dtsec);
        FileMonitorMeshField::SetDim(mesh, "ATM");
        FileMonitorMeshField::SetDim(mesh_s, "ATMS");
        mq = FileMonitorMeshField::Reg("Q", "q", "1", "ATM");
        mqs = FileMonitorMeshField::Reg("QS", "qs", "K", "ATMS");
        // the area and the volume (shallow atmosphere) of the domain
        const double lc = FileMonitorMeshField::LocalMeasure(mesh);
        double total = 0.0;
        MPI_Allreduce(&lc, &total, 1, MPI_DOUBLE, MPI_SUM, proc.comm);
        const double exact = 4.0 * std::acos(-1.0) * kRPlanet * kRPlanet *
                             (std::is_same_v<FieldT, data::MeshField3D> ? kZmax - kZmin : 1.0);
        char msg[96];
        std::snprintf(msg, sizeof(msg), "area or volume: relative error %.1e", std::fabs(total / exact - 1.0));
        Check(std::fabs(total / exact - 1.0) < 1e-6, msg);
    } else {
        felib_cmp_fcs_f_out_setup(dtsec);
    }
    const auto put_write = [&] {
        if (cpp) {
            SetField(q, 1, now());
            SetField(qs, 2, now());
            hist->Put(hq, q);
            hist->Put(hqs, qs);
            FileMonitorMeshField::Put(mq, q);
            FileMonitorMeshField::Put(mqs, qs);
            FileMonitorMeshField::Write("MAIN", common::TimeManagerState().nowstep);
        } else {
            SetFortran(mesh, 1, now());
            SetFortran(mesh_s, 2, now());
            felib_cmp_fcs_f_out(common::TimeManagerState().nowstep);
        }
        FileHistoryMeshField::Write();
    };
    put_write();
    for (int i = 0; i < 2; ++i) {
        step();
        FileHistoryMeshField::SetNowDate();
        put_write();
    }
    Check(common::TimeLabel() == kTimeLabel, "the time label (" + common::TimeLabel() + ")");
    if (cpp) {
        file::FileRestartMeshField restart(conf, proc.myrank);
        file::FileRestartMeshFieldComponent rs(restart, "ATMOS", 2, mesh);
        rs.Create();
        rs.DefVar(q, "variable q", 0, dt.id);
        rs.DefVar(qs, "variable qs", 1, dts.id);
        rs.EndDef();
        rs.WriteVar(0, q);
        rs.WriteVar(1, qs);
        rs.Close();
        FileMonitorMeshField::Finalize();
        FileHistoryMeshField::Finalize();
    } else {
        felib_cmp_fcs_f_restart_write();
        felib_cmp_fcs_f_out_final();
    }
}

int RunMode(const std::string& mode, const std::string& conf, const std::string& tcase, int nlocal)
{
    const std::string app = "compare_file_cubedsphere";  // H_SOURCE (the attribute "source"): the same in both
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const bool cpp = (mode == "cpp" || mode == "rcpp"), write = (mode == "cpp" || mode == "f");
    const int ret = RunTestMain(app + " (" + mode + ", rank " + std::to_string(proc.myrank) + ")", [&] {
        common::CalendarSetup();
        common::TimeManagerInit();
        const bool is3d = (tcase == "3d");
        if (!is3d && tcase != "2d") throw std::invalid_argument("unknown case: " + tcase);
        const bool one_panel = (proc.nprocs >= 6);
        if (!cpp) {
            felib_cmp_fcs_f_init(kNeG, is3d ? kNeGZ : 0, kPolyOrder, kPolyOrderV, kRPlanet, kZmin, kZmax, nlocal,
                                 one_panel ? 1 : 0);
        }
        if (is3d) {
            const DimType xyz{"XYZ", mesh::MeshBase3D::kDimTypeID_XYZ}, xy{"XY", mesh::MeshBase3D::kDimTypeID_XY};
            const element::HexahedralElement elem(kPolyOrder, kPolyOrderV, false);
            const mesh::MeshCubedSphereDom3D mesh(kNeG, kNeG, kNeGZ, kRPlanet, kZmin, kZmax, elem, nlocal, proc.nprocs,
                                                  proc.myrank);
            if (one_panel) {
                Run<data::MeshField3D, data::MeshField2D>(cpp, write, conf, proc, mesh, mesh.Mesh2D(), xyz, xy);
            } else {
                Run<data::MeshField3D, data::MeshField3D>(cpp, write, conf, proc, mesh, mesh, xyz, xyz);
            }
        } else {
            const DimType xy{"XY", mesh::MeshBase2D::kDimTypeID_XY};
            const element::QuadrilateralElement elem(kPolyOrder, false);
            const mesh::MeshCubedSphereDom2D mesh(kNeG, kNeG, kRPlanet, elem, nlocal, proc.nprocs, proc.myrank);
            Run<data::MeshField2D, data::MeshField2D>(cpp, write, conf, proc, mesh, mesh, xy, xy);
        }
        if (!cpp) felib_cmp_fcs_f_final();
        common::TimeManagerFinal();
    });
    common::ScaleFinalize();
    return ret;
}

std::string ReadAll(const std::string& fname)
{
    std::ifstream ifs(fname);
    if (!ifs) throw std::runtime_error("cannot open " + fname);
    return {std::istreambuf_iterator<char>(ifs), std::istreambuf_iterator<char>()};
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 5 && (mode == "cpp" || mode == "f" || mode == "rcpp" || mode == "rf")) {
        return RunMode(mode, argv[2], argv[3], std::stoi(argv[4]));
    }
    if (argc == 3 && mode == "cmp") {
        const int nprocs = std::stoi(argv[2]);
        return RunTestMain("compare_file_cubedsphere", [&] {
            for (int r = 0; r < nprocs; ++r) {
                char suffix[32];
                std::snprintf(suffix, sizeof(suffix), ".pe%06d.nc", r);
                const std::string label = std::string("_") + kTimeLabel + suffix;
                CompareFiles(std::string("history_cpp") + suffix, std::string("history_f") + suffix);
                CompareFiles("restart_cpp" + label, "restart_f" + label);
            }
            const std::string m = ReadAll("monitor_cpp.peall");
            Check(m.size() > 100 && m == ReadAll("monitor_f.peall"), "monitor_cpp.peall == monitor_f.peall");
        });
    }
    std::cerr << "usage: " << argv[0] << " cpp|f|rcpp|rf CONF CASE NLOCAL  or  " << argv[0] << " cmp NPROCS\n";
    return 2;
}
