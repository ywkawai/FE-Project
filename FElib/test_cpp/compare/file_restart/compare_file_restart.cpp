/*
 * Comparison of the restart files written and read by the C++ layer
 * (FElib/src_cpp/file/scale_file_restart_meshfield) with those of
 * scale_file_restart_meshfield of FElib Fortran (compare_file_restart_f.F90).
 *
 * The program is run five times for each case (see the Makefile):
 *   compare_file_restart cpp test_cpp.conf CASE    C++ writes restart_cpp_LABEL.pe*.nc, rd_cpp.pe*.nc
 *   compare_file_restart f   test_f.conf   FCASE   Fortran writes restart_f_LABEL.pe*.nc, rd_f.pe*.nc
 *   compare_file_restart rcpp test_rc.conf CASE    C++ reads the files of Fortran
 *   compare_file_restart rf  test_rf.conf  FCASE   Fortran reads the files of C++
 *   compare_file_restart cmp NPROCS                compare the files of each process
 * Each run starts the time manager (2000-01-01 00:00:00, dt 0.25 s) and
 * advances it by two steps, so that the time label of the files is
 * 20000101-000000.500 (PARAM_RESTART: IN/OUT_POSTFIX_TIMELABEL).
 * There are three components:
 *   ATMOS  Init1 (the main component of the main file): a (2D: XY, 3D: XYZ)
 *          and as (on the horizontal plane in 3D)
 *   OCEAN  Init1 (the main file, dimensions with the postfix "_oc"): sst on
 *          another 2D mesh, [0,2]x[0,1] with 4 x 2 elements
 *   RD     Init2 (its own file rd_*, no time label, title "RD", REAL4): p on
 *          the mesh of ATMOS
 * The cases are
 *   2d      MeshRectDom2D, 8 x 6 elements on [0,1]x[0,2], p = 3, one local
 *           mesh per process (NprcX x NprcY = 1 x 1 or 2 x 2)
 *   3d      MeshCubeDom3D, 8 x 6 x 4 elements on [0,1]x[0,2]x[0,3], p_h = 3,
 *           p_v = 2, one local mesh per process
 *   3d_lm2  3d with two local meshes per process; only with one process,
 *           compared with the case 3d of Fortran (see the Makefile of file_history)
 * The files are compared bit for bit (dimensions, variables, attributes except
 * those with the creation time and the rank). The values read by each version
 * from the files of the other must be the values written, exactly (p: rounded
 * to REAL4).
 */

#include <cmath>
#include <cstdio>
#include <functional>
#include <iostream>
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
#include "file/scale_file_restart_meshfield.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"

extern "C" {
void felib_cmp_rs_f_init2d(int NeGX, int NeGY, int NeGX_b, int NeGY_b, int PolyOrder, int NLocalMeshPerPrc,
                           int NprcX, int NprcY, const char* rd_basename);
void felib_cmp_rs_f_init3d(int NeGX, int NeGY, int NeGZ, int NeGX_b, int NeGY_b, int PolyOrder_h, int PolyOrder_v,
                           int NLocalMeshPerPrc, int NprcX, int NprcY, const char* rd_basename);
void felib_cmp_rs_f_set(int ifield, int lcdomID, const double* vals, int n);
void felib_cmp_rs_f_get(int ifield, int lcdomID, double* vals, int n);
void felib_cmp_rs_f_write();
void felib_cmp_rs_f_read();
void felib_cmp_rs_f_final();
}

using namespace FElib;
using namespace FElib::test;

namespace {

constexpr int kNeGX = 8, kNeGY = 6, kNeGZ = 4;  // ATMOS, RD
constexpr int kNeGX_b = 4, kNeGY_b = 2;         // OCEAN
constexpr int kPolyOrder = 3;                   // also the horizontal order in 3D
constexpr int kPolyOrderV = 2;                  // 3D
const char* const kTimeLabel = "20000101-000000.500";

enum Field { kA = 1, kAs = 2, kSst = 3, kP = 4 };

//! The value of field f at (x, y, z) on process rank.
double Value(int f, double x, double y, double z, int rank)
{
    const double pi = std::acos(-1.0);
    switch (f) {
    case kA: return std::sin(2.0 * pi * x) * std::cos(pi * y) * (1.0 + z) + 0.1 * rank;
    case kAs: return std::cos(2.0 * pi * x) * std::sin(pi * y) + std::exp(x * y) + 0.01 * rank;
    case kSst: return 300.0 + std::sin(pi * x) * std::cos(2.0 * pi * y) / 3.0 + rank;
    default: return static_cast<double>(static_cast<float>(1.0e5 + std::exp(x) * (1.0 + y) * (2.0 + z) + rank));  // REAL4
    }
}

//! The values (Np, Ne) of field f on local mesh lc.
template <typename LocalMeshT>
std::vector<double> Values(const LocalMeshT& lc, int f, int rank)
{
    const auto pos = lc.pos_en();
    const std::size_t np = pos.extent(0), ne = static_cast<std::size_t>(lc.Ne()), nd = pos.extent(2);
    std::vector<double> v(np * ne);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            v[p + ke * np] = Value(f, pos(p, ke, 0), nd > 1 ? pos(p, ke, 1) : 0.0, nd > 2 ? pos(p, ke, 2) : 0.0, rank);
        }
    }
    return v;
}

template <typename FieldT>
void SetField(FieldT& field, int n, const std::vector<double>& v)
{
    auto val = field.Local(n).val();
    const std::size_t np = val.extent(0);
    for (std::size_t i = 0; i < v.size(); ++i) val(i % np, i / np) = v[i];
}

template <typename FieldT>
std::vector<double> GetField(const FieldT& field, int n, std::size_t size)
{
    const auto val = field.Local(n).val();
    const std::size_t np = val.extent(0);
    std::vector<double> v(size);
    for (std::size_t i = 0; i < size; ++i) v[i] = val(i % np, i / np);
    return v;
}

std::size_t CountDiff(const std::vector<double>& a, const std::vector<double>& b)
{
    std::size_t nd = 0;
    for (std::size_t i = 0; i < a.size(); ++i) nd += (a[i] != b[i]) ? 1 : 0;
    return nd;
}

//! The meshes of a case: mesh (ATMOS, RD; MeshRectDom2D or MeshCubeDom3D) and
//! mesh_b (OCEAN, MeshRectDom2D).
template <typename MeshT>
struct CaseMeshes {
    static constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    const MeshT& mesh;
    const mesh::MeshRectDom2D& mesh_b;

    //! The 2D mesh of as.
    const mesh::MeshRectDom2D& MeshAs() const
    {
        if constexpr (is3d) {
            return mesh.MeshRect2D();
        } else {
            return mesh;
        }
    }
    //! Calls fn(f, n, lc) for every field f and every local mesh n of its mesh lc.
    template <typename Fn>
    void ForEachLocal(Fn&& fn) const
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            fn(int(kA), n, mesh.LocalMesh(n));
            fn(int(kAs), n, MeshAs().LocalMesh(n));
            fn(int(kSst), n, mesh_b.LocalMesh(n));
            fn(int(kP), n, mesh.LocalMesh(n));
        }
    }
};

//! The settings of RD (Init2): its own file rd_basename.
file::RestartFileInfo InfoRD(const std::string& rd_basename)
{
    file::RestartFileInfo info;
    info.in_basename = rd_basename;
    info.in_postfix_timelabel = false;
    info.out_basename = rd_basename;
    info.out_postfix_timelabel = false;
    info.out_title = "RD";
    info.out_dtype = "REAL4";
    return info;
}

//! The C++ version: writes the restart data (write) or reads them and checks the values.
template <typename MeshT, typename FieldT>
void RunCpp(bool write, const std::string& conf, const CaseMeshes<MeshT>& m, int rank, const std::string& rd)
{
    constexpr bool is3d = CaseMeshes<MeshT>::is3d;
    using MB = std::conditional_t<is3d, mesh::MeshBase3D, mesh::MeshBase2D>;
    FieldT a("a", "1", m.mesh), p("p", "Pa", m.mesh);
    data::MeshField2D as("as", "m", m.MeshAs()), sst("sst", "K", m.mesh_b);

    file::FileRestartMeshField restart(conf, rank);  // FILE_restart_meshfield_setup
    file::FileRestartMeshFieldComponent rs_atm(restart, "ATMOS", 2, m.mesh);
    file::FileRestartMeshFieldComponent rs_ocn(restart, "OCEAN", 1, m.mesh_b, "_oc");
    file::FileRestartMeshFieldComponent rs_rd("RD", InfoRD(rd), 1, "", m.mesh, rank);
    Check(rs_atm.IsFileMain() && rs_atm.CompId() == 0 && rs_ocn.IsFileMain() && rs_ocn.CompId() == 1 &&
              !rs_rd.IsFileMain() && rs_rd.CompId() == 0,
          "the components (ATMOS: main file, ID 0; OCEAN: main file, ID 1; RD: own file)");

    const int dt_main = is3d ? mesh::MeshBase3D::kDimTypeID_XYZ : mesh::MeshBase2D::kDimTypeID_XY;
    const int dt_h = MB::kDimTypeID_XY;
    const int dt_b = mesh::MeshBase2D::kDimTypeID_XY;
    if (write) {
        Check(restart.FlagOutput() && restart.Info().out_basename == "restart_cpp" &&
                  restart.Info().out_postfix_timelabel && restart.Info().out_title == "compare_file_restart" &&
                  restart.Info().out_dtype == "DEFAULT",
              "PARAM_RESTART (output)");
        m.ForEachLocal([&](int f, int n, const auto& lc) {
            const std::vector<double> v = Values(lc, f, rank);
            if (f == kA) SetField(a, n, v);
            if (f == kAs) SetField(as, n, v);
            if (f == kSst) SetField(sst, n, v);
            if (f == kP) SetField(p, n, v);
        });
        a.UpdateDevice();
        as.UpdateDevice();
        sst.UpdateDevice();
        p.UpdateDevice();
        // prep
        rs_atm.Create();
        rs_atm.DefVar(a, "variable a", 0, dt_main);
        rs_atm.DefVar(as, "variable as", 1, dt_h);
        rs_ocn.Create();
        rs_ocn.DefVar(sst, "sea surface temperature", 0, dt_b);
        rs_rd.Create();
        rs_rd.DefVar(p, "pressure", 0, dt_main);
        // write
        rs_atm.EndDef();
        rs_atm.WriteVar(0, a);
        rs_atm.WriteVar(1, as);
        rs_ocn.EndDef();
        rs_ocn.WriteVar(0, sst);
        rs_rd.EndDef();
        rs_rd.WriteVar(0, p);
        // post
        rs_atm.Close();
        rs_ocn.Close();
        rs_rd.Close();
        return;
    }

    Check(restart.Info().in_basename == "restart_f" && restart.Info().in_postfix_timelabel,
          "PARAM_RESTART (input)");
    rs_atm.Open();
    rs_atm.ReadVar(dt_main, "a", a);
    rs_atm.ReadVar(dt_h, "as", as);
    rs_atm.Close();
    rs_ocn.Open();
    rs_ocn.ReadVar(dt_b, "sst", sst);
    rs_ocn.Close();
    rs_rd.Open();
    rs_rd.ReadVar(dt_main, "p", p);
    rs_rd.Close();
    std::size_t ndiff = 0, nval = 0;
    m.ForEachLocal([&](int f, int n, const auto& lc) {
        const std::vector<double> v = Values(lc, f, rank);
        std::vector<double> r;
        if (f == kA) r = GetField(a, n, v.size());
        if (f == kAs) r = GetField(as, n, v.size());
        if (f == kSst) r = GetField(sst, n, v.size());
        if (f == kP) r = GetField(p, n, v.size());
        ndiff += CountDiff(r, v);
        nval += v.size();
    });
    Check(ndiff == 0, "C++ reads the restart data written by Fortran (" + std::to_string(nval) + " values, " +
                          std::to_string(ndiff) + " differ)");
}

//! The Fortran version: writes the restart data (write) or reads them and checks the values.
template <typename MeshT>
void RunFortran(bool write, const CaseMeshes<MeshT>& m, int rank)
{
    if (write) {
        m.ForEachLocal([&](int f, int n, const auto& lc) {
            const std::vector<double> v = Values(lc, f, rank);
            felib_cmp_rs_f_set(f, n, v.data(), static_cast<int>(v.size()));
        });
        felib_cmp_rs_f_write();
        return;
    }
    felib_cmp_rs_f_read();
    std::size_t ndiff = 0, nval = 0;
    m.ForEachLocal([&](int f, int n, const auto& lc) {
        const std::vector<double> v = Values(lc, f, rank);
        std::vector<double> r(v.size());
        felib_cmp_rs_f_get(f, n, r.data(), static_cast<int>(r.size()));
        ndiff += CountDiff(r, v);
        nval += v.size();
    });
    Check(ndiff == 0, "Fortran reads the restart data written by C++ (" + std::to_string(nval) + " values, " +
                          std::to_string(ndiff) + " differ)");
}

//! The number of local meshes per process of a case, and the process grid.
struct Tiles {
    int nlocal, nprcx, nprcy;
    Tiles(const std::string& c, int nprocs)
    {
        nlocal = (c == "3d_lm2") ? 2 : 1;
        const int ntile = nlocal * nprocs;
        nprcy = (ntile >= 4) ? 2 : 1;
        nprcx = ntile / nprcy;
    }
};

//! mode: cpp / f (write), rcpp / rf (read).
int Run(const std::string& mode, const std::string& conf, const std::string& tcase)
{
    const std::string app = "compare_file_restart";  // H_SOURCE (the attribute "source"): the same in both
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const bool cpp = (mode == "cpp" || mode == "rcpp");
    const bool write = (mode == "cpp" || mode == "f");
    // RD: the files of the version that writes them (cpp, f) or of the other version
    const std::string rd = (cpp == write) ? "rd_cpp" : "rd_f";
    const auto body = [&] {
        common::CalendarSetup();
        common::TimeManagerInit();
        for (int i = 0; i < 2; ++i) {
            common::TimeManagerCheckState();
            common::TimeManagerAdvance();
        }
        Check(common::TimeLabel() == kTimeLabel, "the time label (" + common::TimeLabel() + ")");

        const Tiles t(tcase, proc.nprocs);
        const element::QuadrilateralElement elem2(kPolyOrder, false);
        const mesh::MeshRectDom2D mesh_b(kNeGX_b, kNeGY_b, 0.0, 2.0, 0.0, 1.0, true, true, elem2, t.nlocal, t.nprcx,
                                         t.nprcy, proc.nprocs, proc.myrank);
        if (tcase == "2d") {
            const mesh::MeshRectDom2D mesh(kNeGX, kNeGY, 0.0, 1.0, 0.0, 2.0, true, true, elem2, t.nlocal, t.nprcx,
                                           t.nprcy, proc.nprocs, proc.myrank);
            const CaseMeshes<mesh::MeshRectDom2D> m{mesh, mesh_b};
            if (cpp) {
                RunCpp<mesh::MeshRectDom2D, data::MeshField2D>(write, conf, m, proc.myrank, rd);
            } else {
                felib_cmp_rs_f_init2d(kNeGX, kNeGY, kNeGX_b, kNeGY_b, kPolyOrder, t.nlocal, t.nprcx, t.nprcy,
                                      rd.c_str());
                RunFortran(write, m, proc.myrank);
                felib_cmp_rs_f_final();
            }
        } else if (tcase == "3d" || tcase == "3d_lm2") {
            const element::HexahedralElement elem3(kPolyOrder, kPolyOrderV, false);
            const mesh::MeshCubeDom3D mesh(kNeGX, kNeGY, kNeGZ, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, true, true, false, elem3,
                                           t.nlocal, t.nprcx, t.nprcy, proc.nprocs, proc.myrank);
            const CaseMeshes<mesh::MeshCubeDom3D> m{mesh, mesh_b};
            if (cpp) {
                RunCpp<mesh::MeshCubeDom3D, data::MeshField3D>(write, conf, m, proc.myrank, rd);
            } else {
                felib_cmp_rs_f_init3d(kNeGX, kNeGY, kNeGZ, kNeGX_b, kNeGY_b, kPolyOrder, kPolyOrderV, t.nlocal,
                                      t.nprcx, t.nprcy, rd.c_str());
                RunFortran(write, m, proc.myrank);
                felib_cmp_rs_f_final();
            }
        } else {
            throw std::invalid_argument("unknown case: " + tcase);
        }
        common::TimeManagerFinal();
    };
    const int ret = RunTestMain(app + " (" + mode + ", rank " + std::to_string(proc.myrank) + ")", body);
    common::ScaleFinalize();
    return ret;
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 4 && (mode == "cpp" || mode == "f" || mode == "rcpp" || mode == "rf")) {
        return Run(mode, argv[2], argv[3]);
    }
    if (argc == 3 && mode == "cmp") {
        const int nprocs = std::stoi(argv[2]);
        return RunTestMain("compare_file_restart", [&] {
            for (int r = 0; r < nprocs; ++r) {
                char suffix[32];
                std::snprintf(suffix, sizeof(suffix), ".pe%06d.nc", r);
                const std::string label = std::string("_") + kTimeLabel;
                for (const auto& [fc, ff] : {std::make_pair("restart_cpp" + label, "restart_f" + label),
                                             std::make_pair(std::string("rd_cpp"), std::string("rd_f"))}) {
                    try {
                        CompareFiles(fc + suffix, ff + suffix);
                    } catch (const std::exception& e) {
                        Check(false, e.what());
                    }
                }
            }
        });
    }
    std::cerr << "usage: " << argv[0] << " cpp|f|rcpp|rf CONF CASE  or  " << argv[0] << " cmp NPROCS\n";
    return 2;
}
