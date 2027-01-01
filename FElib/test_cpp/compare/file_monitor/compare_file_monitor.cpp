/*
 * Comparison of the monitor files written by the C++ layer
 * (FElib/src_cpp/file/scale_file_monitor_meshfield) with those written by
 * scale_file_monitor_meshfield of FElib Fortran (compare_file_monitor_f.F90),
 * and check of the integrals of the C++ layer against their exact values.
 *
 * The program is run four times for each case (see the Makefile):
 *   compare_file_monitor exact test_cpp.conf CASE  exact integrals (C++ layer)
 *   compare_file_monitor cpp   test_cpp.conf CASE  C++ layer -> monitor_cpp.peall
 *   compare_file_monitor f     test_f.conf   CASE  Fortran   -> monitor_f.peall
 *   compare_file_monitor cmp                       compare the two files
 * The cases are
 *   2d      MeshRectDom2D of [0,1]x[0,2], 8 x 6 elements, p = 3, one local
 *           mesh per process (NprcX x NprcY = 1 x 1 or 2 x 2); dimension type ATM2D
 *   2d_lm2  the same with two local meshes per process, side by side in x
 *   3d      MeshCubeDom3D of [0,1]x[0,2]x[0,3], 8 x 6 x 4 elements, p_h = 3,
 *           p_v = 2, one local mesh per process; dimension types ATM3D, and
 *           ATM2D for its horizontal plane
 *   3d_lm2  the same with two local meshes per process
 * The items are Q (the field q), QT (the field qt, integrated in time:
 * is_tendency), QS (the field qs on the horizontal plane in 3D; q in 2D)
 * and QN, which is not requested in MONITOR_ITEM (its ID must be -1).
 * The time loop is that of the driver of scale-dg (mod_dg_driver): the
 * items are put and written at the initial step (TIME_DOresume) and after
 * each advance of the time; MONITOR_STEP_INTERVAL is 2.
 * The values are computed in C++ and given to both versions. Without
 * OpenMP and OpenACC, the integrals are those of Fortran bit for bit, and so
 * is the monitor file (compared line by line).
 */

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "file/scale_file_monitor_meshfield.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"

extern "C" {
void felib_cmp_monit_f_init2d(int NeGX, int NeGY, int PolyOrder, int NLocalMeshPerPrc, int NprcX, int NprcY,
                              double dt);
void felib_cmp_monit_f_init3d(int NeGX, int NeGY, int NeGZ, int PolyOrder_h, int PolyOrder_v, int NLocalMeshPerPrc,
                              int NprcX, int NprcY, double dt);
void felib_cmp_monit_f_set(int ifield, int lcdomID, const double* vals, int n);
void felib_cmp_monit_f_put(int iitem);
int felib_cmp_monit_f_id(int iitem);
void felib_cmp_monit_f_write(int nowstep);
void felib_cmp_monit_f_final();
}

using namespace FElib;
using namespace FElib::test;
using file::FileMonitorMeshField;

namespace {

constexpr int kNeGX = 8, kNeGY = 6, kNeGZ = 4;
constexpr int kPolyOrder = 3;   // also the horizontal order in 3D
constexpr int kPolyOrderV = 2;  // 3D
constexpr double kLx = 1.0, kLy = 2.0, kLz = 3.0;

//! The mesh of a case, and its arrangement of the tiles.
struct CaseMesh {
    int nlocal = 1, nprcx = 1, nprcy = 1;
    std::unique_ptr<element::QuadrilateralElement> elem2D;
    std::unique_ptr<mesh::MeshRectDom2D> mesh2D;
    std::unique_ptr<element::HexahedralElement> elem3D;
    std::unique_ptr<mesh::MeshCubeDom3D> mesh3D;
};

CaseMesh MakeMesh(const common::ProcContext& proc, const std::string& tcase)
{
    CaseMesh c;
    if (tcase != "2d" && tcase != "2d_lm2" && tcase != "3d" && tcase != "3d_lm2") {
        throw std::invalid_argument("unknown case: " + tcase);
    }
    c.nlocal = (tcase == "2d" || tcase == "3d") ? 1 : 2;
    const int ntile = c.nlocal * proc.nprocs;
    c.nprcy = (ntile >= 4) ? 2 : 1;
    c.nprcx = ntile / c.nprcy;
    if (tcase[0] == '2') {
        c.elem2D = std::make_unique<element::QuadrilateralElement>(kPolyOrder, false);
        c.mesh2D = std::make_unique<mesh::MeshRectDom2D>(kNeGX, kNeGY, 0.0, kLx, 0.0, kLy, true, true, *c.elem2D,
                                                         c.nlocal, c.nprcx, c.nprcy, proc.nprocs, proc.myrank);
    } else {
        c.elem3D = std::make_unique<element::HexahedralElement>(kPolyOrder, kPolyOrderV, false);
        c.mesh3D = std::make_unique<mesh::MeshCubeDom3D>(kNeGX, kNeGY, kNeGZ, 0.0, kLx, 0.0, kLy, 0.0, kLz, true,
                                                         true, false, *c.elem3D, c.nlocal, c.nprcx, c.nprcy,
                                                         proc.nprocs, proc.myrank);
    }
    return c;
}

//! Set the values f(x, y, z) of a field on its local meshes.
template <typename FieldT>
void SetField(FieldT& field, const std::function<double(double, double, double)>& f)
{
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto pos = field.Mesh().LocalMesh(n).pos_en();
        const std::size_t nd = pos.extent(2);
        auto val = field.Local(n).val();
        for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (std::size_t p = 0; p < pos.extent(0); ++p) {
                val(p, ke) = f(pos(p, ke, 0), pos(p, ke, 1), nd > 2 ? pos(p, ke, 2) : 0.0);
            }
        }
    }
    field.UpdateDevice();
}

double SumOverProcesses(const common::ProcContext& proc, double v)
{
    double s = 0.0;
    MPI_Allreduce(&v, &s, 1, MPI_DOUBLE, MPI_SUM, proc.comm);
    return s;
}

void CheckClose(double v, double exact, const std::string& what)
{
    const double rel = std::fabs(v - exact) / std::fabs(exact);
    char msg[128];
    std::snprintf(msg, sizeof(msg), ": %.15g (exact %.15g, relative error %.1e)", v, exact, rel);
    Check(rel < 1e-13, what + msg);
}

// ---- mode exact ------------------------------------------------------------------

//! The area or volume and the integral of a polynomial that the quadrature
//! (LGL, exact up to the degree 2p - 1 in each direction) integrates exactly:
//! x^2 y (z) over [0,1]x[0,2](x[0,3]) = 2/3 (* 9/2).
template <typename MeshT, typename FieldT>
void CheckExact(const common::ProcContext& proc, const MeshT& mesh, const std::string& what)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    const double measure = is3d ? kLx * kLy * kLz : kLx * kLy;
    const double integral = is3d ? (2.0 / 3.0) * 4.5 : 2.0 / 3.0;
    CheckClose(SumOverProcesses(proc, FileMonitorMeshField::LocalMeasure(mesh)), measure, what + ": measure");
    FieldT f("f", "1", mesh);
    SetField(f, [](double x, double y, double z) { return x * x * y * (is3d ? z : 1.0); });
    CheckClose(SumOverProcesses(proc, FileMonitorMeshField::LocalIntegral(f)), integral, what + ": integral of x^2 y" +
                                                                                             (is3d ? " z" : ""));
}

int Exact(const std::string& conf, const std::string& tcase)
{
    const std::string app = "compare_file_monitor";
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_file_monitor exact " + tcase, [&] {
        const CaseMesh c = MakeMesh(proc, tcase);
        if (c.mesh2D) {
            CheckExact<mesh::MeshRectDom2D, data::MeshField2D>(proc, *c.mesh2D, tcase);
        } else {
            CheckExact<mesh::MeshCubeDom3D, data::MeshField3D>(proc, *c.mesh3D, tcase);
            CheckExact<mesh::MeshRectDom2D, data::MeshField2D>(proc, c.mesh3D->MeshRect2D(), tcase + " horizontal");
        }
    });
    common::ScaleFinalize();
    return ret;
}

// ---- modes cpp and f -------------------------------------------------------------

double QValue(double x, double y, double z, double t)
{
    const double pi = std::acos(-1.0);
    return std::sin(2.0 * pi * (x - t)) * std::cos(pi * y) * (1.0 + z) + 0.5 * x * y * (1.0 + 10.0 * t) + std::exp(x * y) * t + 1.0;
}
double QTValue(double x, double y, double z, double t) { return x + 10.0 * y + 100.0 * z + t; }

//! Writes the monitor file of the case with the C++ layer (cpp) or with FElib Fortran.
template <typename MeshT, typename FieldT>
void WriteMonitor(bool cpp, const MeshT& mesh, const std::function<void()>& init_f)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    const std::string dim_type = is3d ? "ATM3D" : "ATM2D";
    FieldT q("q", "1", mesh);
    FieldT qt("qt", "1", mesh);
    std::unique_ptr<data::MeshField2D> qs;  // 3D: on the horizontal plane
    if constexpr (is3d) qs = std::make_unique<data::MeshField2D>("qs", "1", mesh.MeshRect2D());

    int id[4] = {-1, -1, -1, -1};
    if (cpp) {
        FileMonitorMeshField::Setup(common::TimeManagerState().dtsec);
        FileMonitorMeshField::SetDim(mesh, dim_type);
        if constexpr (is3d) FileMonitorMeshField::SetDim(mesh.MeshRect2D(), "ATM2D");
        id[0] = FileMonitorMeshField::Reg("Q", "q", "1", dim_type, false);
        id[1] = FileMonitorMeshField::Reg("QT", "q tendency", "1", dim_type, true);
        id[2] = FileMonitorMeshField::Reg("QS", "q horizontal", "1", "ATM2D", false);
        id[3] = FileMonitorMeshField::Reg("QN", "not requested", "1", dim_type, false);
    } else {
        init_f();
        for (int i = 0; i < 4; ++i) id[i] = felib_cmp_monit_f_id(i + 1);
    }
    if (id[0] <= 0 || id[1] <= 0 || id[2] <= 0 || id[3] != -1) {
        throw std::runtime_error("unexpected IDs of the monitor items: " + std::to_string(id[0]) + " " +
                                 std::to_string(id[1]) + " " + std::to_string(id[2]) + " " + std::to_string(id[3]));
    }

    std::vector<double> buf;
    // Fortran: the values are copied element by element (vals(Np, Ne)).
    const auto set_f = [&](int ifield, const auto& field) {
        for (int n = 0; n < field.LocalMeshNum(); ++n) {
            const auto val = field.Local(n).val();
            const std::size_t np = val.extent(0), ne = static_cast<std::size_t>(field.Mesh().LocalMesh(n).Ne());
            buf.assign(np * ne, 0.0);
            for (std::size_t ke = 0; ke < ne; ++ke) {
                for (std::size_t p = 0; p < np; ++p) buf[p + ke * np] = val(p, ke);
            }
            felib_cmp_monit_f_set(ifield, n, buf.data(), static_cast<int>(buf.size()));
        }
    };
    const auto put_write = [&]() {
        const double t = common::TimeManagerState().nowsec;
        SetField(q, [t](double x, double y, double z) { return QValue(x, y, z, t); });
        SetField(qt, [t](double x, double y, double z) { return QTValue(x, y, z, t); });
        if (qs) SetField(*qs, [t](double x, double y, double) { return QValue(x, y, 0.0, t); });
        if (cpp) {
            FileMonitorMeshField::Put(id[0], q);
            FileMonitorMeshField::Put(id[1], qt);
            if (qs) {
                FileMonitorMeshField::Put(id[2], *qs);
            } else {
                FileMonitorMeshField::Put(id[2], q);
            }
            FileMonitorMeshField::Put(id[3], q);
            FileMonitorMeshField::Write("MAIN", common::TimeManagerState().nowstep);
        } else {
            set_f(1, q);
            set_f(2, qt);
            if (qs) set_f(3, *qs);
            for (int i = 1; i <= 4; ++i) felib_cmp_monit_f_put(i);
            felib_cmp_monit_f_write(common::TimeManagerState().nowstep);
        }
    };

    // the time loop of the driver of scale-dg (mod_dg_driver)
    while (true) {
        common::TimeManagerCheckState();
        if (common::TimeManagerState().doresume) put_write();
        common::TimeManagerAdvance();
        put_write();
        if (common::TimeManagerState().doend) break;
    }

    if (cpp) {
        FileMonitorMeshField::Finalize();
    } else {
        felib_cmp_monit_f_final();
    }
}

int Write(bool cpp, const std::string& conf, const std::string& tcase)
{
    const std::string app = "compare_file_monitor";
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const int ret = common::RunScaleMain(app, [&] {
        common::CalendarSetup();
        common::TimeManagerInit();
        const CaseMesh c = MakeMesh(proc, tcase);
        const double dt = common::TimeManagerState().dtsec;
        if (c.mesh2D) {
            WriteMonitor<mesh::MeshRectDom2D, data::MeshField2D>(cpp, *c.mesh2D, [&] {
                felib_cmp_monit_f_init2d(kNeGX, kNeGY, kPolyOrder, c.nlocal, c.nprcx, c.nprcy, dt);
            });
        } else {
            WriteMonitor<mesh::MeshCubeDom3D, data::MeshField3D>(cpp, *c.mesh3D, [&] {
                felib_cmp_monit_f_init3d(kNeGX, kNeGY, kNeGZ, kPolyOrder, kPolyOrderV, c.nlocal, c.nprcx, c.nprcy,
                                         dt);
            });
        }
        common::TimeManagerFinal();
        return 0;
    });
    common::ScaleFinalize();
    return ret;
}

// ---- mode cmp --------------------------------------------------------------------

std::vector<std::string> ReadLines(const std::string& fname)
{
    std::ifstream ifs(fname);
    if (!ifs) throw std::runtime_error("cannot open " + fname);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(ifs, line)) lines.push_back(line);
    return lines;
}

void CompareFiles(const std::string& f1, const std::string& f2)
{
    const std::vector<std::string> l1 = ReadLines(f1), l2 = ReadLines(f2);
    // the header and at least the lines of the initial step and of one step after it
    Check(l1.size() >= 3, f1 + ": " + std::to_string(l1.size()) + " lines");
    Check(l1.size() == l2.size(), "the same number of lines (" + std::to_string(l1.size()) + " / " +
                                      std::to_string(l2.size()) + ")");
    int ndiff = 0;
    for (std::size_t i = 0; i < std::min(l1.size(), l2.size()); ++i) {
        if (l1[i] != l2[i]) {
            if (ndiff < 5) std::cerr << "    line " << i + 1 << ":\n      " << l1[i] << "\n      " << l2[i] << "\n";
            ++ndiff;
        }
    }
    Check(ndiff == 0, f1 + " == " + f2 + " (line by line)");
    if (!l1.empty()) std::cout << "    " << l1.front() << "\n    " << l1.back() << "\n";
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 4 && mode == "exact") return Exact(argv[2], argv[3]);
    if (argc == 4 && (mode == "cpp" || mode == "f")) return Write(mode == "cpp", argv[2], argv[3]);
    if (argc == 2 && mode == "cmp") {
        return RunTestMain("compare_file_monitor", [&] {
            try {
                CompareFiles("monitor_cpp.peall", "monitor_f.peall");
            } catch (const std::exception& e) {
                Check(false, e.what());
            }
        });
    }
    std::cerr << "usage: " << argv[0] << " exact|cpp|f CONF CASE  or  " << argv[0] << " cmp\n";
    return 2;
}
