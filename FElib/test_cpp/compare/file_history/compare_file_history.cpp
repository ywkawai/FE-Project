/*
 * Comparison of the history files written by the C++ layer
 * (FElib/src_cpp/file/scale_file_history_meshfield) with those written by
 * scale_file_history_meshfield of FElib Fortran (compare_file_history_f.F90).
 *
 * The program is run three times for each case (see the Makefile):
 *   compare_file_history cpp test_cpp.conf CASE   C++ layer   -> history_cpp.pe*.nc
 *   compare_file_history f   test_f.conf   CASE   Fortran     -> history_f.pe*.nc
 *   compare_file_history cmp NPROCS               compare the files of each process
 * The cases are
 *   1d      MeshLineDom1D, NeG = 8, p = 3, one local mesh (one process only:
 *           see the Makefile); q (dimension type X, REAL8), qx (XT, REAL4)
 *   2d      MeshRectDom2D, 8 x 6 elements, p = 3, one local mesh per process
 *           (NprcX x NprcY = 1 x 1 or 2 x 2); q (XY, REAL8), qx (XYT, REAL4)
 *   2d_lm2  the same with two local meshes per process, side by side in x
 *           (NprcX = 2 * nprocs / NprcY)
 *   3d      MeshCubeDom3D, 8 x 6 x 4 elements, p_h = 3, p_v = 2, one local mesh
 *           per process (NprcX x NprcY as in 2d); q (XYZ, REAL8), qx (XYZT,
 *           REAL4), and qs (XY, REAL8) on the horizontal plane
 *   3d_lm2  the same with two local meshes per process; only with one
 *           process, compared with the files of the case 3d of Fortran (the
 *           same domain on one tile; with more than one local mesh per
 *           process, File_common_meshfield_get_axis3D of FElib Fortran writes
 *           the axes beyond their ends)
 * In 1D and 2D, q is also put as qs (the item of the field of the
 * horizontal plane in 3D; the configuration files are those of all the cases).
 * The first two runs drive the time manager of the C binding as
 * sample/advect1d does, and put the two fields at every step. The values are
 * computed in C++ and given to both versions.
 * The comparison requires the same dimensions, variables, attributes (except
 * those with the creation time and the names of the files) and values, bit
 * for bit.
 */

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <cstring>
#include <functional>
#include <memory>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "compare/compare_netcdf.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "file/scale_file_history_meshfield.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"

extern "C" {
void felib_cmp_hist_f_init1d(int NeG, int PolyOrder);
void felib_cmp_hist_f_init2d(int NeGX, int NeGY, int PolyOrder, int NLocalMeshPerPrc, int NprcX, int NprcY);
void felib_cmp_hist_f_init3d(int NeGX, int NeGY, int NeGZ, int PolyOrder_h, int PolyOrder_v, int NLocalMeshPerPrc,
                             int NprcX, int NprcY);
void felib_cmp_hist_f_set(int ifield, int lcdomID, const double* vals, int n);
void felib_cmp_hist_f_put(int ifield);
void felib_cmp_hist_f_final();
}

using namespace FElib;
using namespace FElib::test;

namespace {

constexpr int kNeG = 8;  // 1D
constexpr int kNeGX = 8, kNeGY = 6;  // 2D, 3D
constexpr int kNeGZ = 4;             // 3D
constexpr int kPolyOrder = 3;        // also the horizontal order in 3D
constexpr int kPolyOrderV = 2;       // 3D

//! Values of q and qx on a local mesh at time t (Np, Ne).
template <typename LocalMeshT>
void SetValues(const LocalMeshT& lc, double t, int rank, std::vector<double>& q, std::vector<double>& qx)
{
    const auto pos = lc.pos_en();
    const std::size_t np = pos.extent(0);
    const std::size_t ne = static_cast<std::size_t>(lc.Ne());
    const std::size_t nd = pos.extent(2);
    q.assign(np * ne, 0.0);
    qx.assign(np * ne, 0.0);
    const double pi = std::acos(-1.0);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            const double x = pos(p, ke, 0);
            const double y = (nd > 1) ? pos(p, ke, 1) : 0.0;
            const double z = (nd > 2) ? pos(p, ke, 2) : 0.0;
            q[p + ke * np] = std::sin(2.0 * pi * (x - t)) * std::cos(pi * y) * (1.0 + z) + 0.1 * rank;
            qx[p + ke * np] = x + 10.0 * y + 100.0 * z + t;
        }
    }
}

//! Writes the history of the case with the C++ layer (cpp) or with FElib Fortran.
template <typename MeshT, typename FieldT>
int WriteHistory(bool cpp, const common::ProcContext& proc, const MeshT& mesh, const std::string& dt_q,
                 const std::string& dt_qx, const std::function<void()>& init_f)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    FieldT q("q", "1", mesh);
    FieldT qx("qx", "m", mesh);
    std::unique_ptr<data::MeshField2D> qs;  // 3D: on the horizontal plane
    if constexpr (is3d) qs = std::make_unique<data::MeshField2D>("qs", "1", mesh.MeshRect2D());

    std::unique_ptr<file::FileHistoryMeshField> hist;  // the C++ version only
    int id_q = -1, id_qx = -1, id_qs = -1;
    if (cpp) {
        hist = std::make_unique<file::FileHistoryMeshField>(mesh);
        id_q = file::FileHistoryMeshField::Reg(q.VarName(), "q", q.Unit(), dt_q);
        id_qx = file::FileHistoryMeshField::Reg(qx.VarName(), "qx", qx.Unit(), dt_qx);
        id_qs = file::FileHistoryMeshField::Reg("qs", "qs", q.Unit(), is3d ? "XY" : dt_q);
    } else {
        init_f();
    }

    std::vector<double> vq, vqx, vdummy;
    const auto put_write = [&]() {
        if constexpr (is3d) {  // qs: the q of the horizontal plane
            for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
                const auto& lc = mesh.MeshRect2D().LocalMesh(n);
                SetValues(lc, common::TimeManagerState().nowsec, proc.myrank, vq, vdummy);
                if (cpp) {
                    auto val = qs->Local(n).val();
                    const int np = static_cast<int>(lc.pos_en().extent(0));
                    for (int ke = 0; ke < lc.Ne(); ++ke) {
                        for (int p = 0; p < np; ++p) val(p, ke) = vq[p + ke * np];
                    }
                } else {
                    felib_cmp_hist_f_set(3, n, vq.data(), static_cast<int>(vq.size()));
                }
            }
        }
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            SetValues(lc, common::TimeManagerState().nowsec, proc.myrank, vq, vqx);
            const int np = static_cast<int>(lc.pos_en().extent(0));
            for (int ifield = 1; ifield <= 2; ++ifield) {
                const std::vector<double>& v = (ifield == 1) ? vq : vqx;
                if (cpp) {
                    auto val = (ifield == 1 ? q : qx).Local(n).val();
                    for (int ke = 0; ke < lc.Ne(); ++ke) {
                        for (int p = 0; p < np; ++p) val(p, ke) = v[p + ke * np];
                    }
                } else {
                    felib_cmp_hist_f_set(ifield, n, v.data(), static_cast<int>(v.size()));
                }
            }
        }
        if (cpp) {
            q.UpdateDevice();
            qx.UpdateDevice();
            hist->Put(id_q, q);
            hist->Put(id_qx, qx);
            if (qs) {
                qs->UpdateDevice();
                hist->Put(id_qs, *qs);
            } else {
                hist->Put(id_qs, q);
            }
        } else {
            felib_cmp_hist_f_put(1);
            felib_cmp_hist_f_put(2);
            felib_cmp_hist_f_put(3);
        }
        file::FileHistoryMeshField::Write();
    };

    // the time loop of sample/advect1d
    while (true) {
        common::TimeManagerCheckState();
        if (common::TimeManagerState().doresume) put_write();
        common::TimeManagerAdvance();
        file::FileHistoryMeshField::SetNowDate();
        put_write();
        if (common::TimeManagerState().doend) break;
    }

    if (cpp) {
        file::FileHistoryMeshField::Finalize();
    } else {
        felib_cmp_hist_f_final();
    }
    return 0;
}

int Write(bool cpp, const std::string& conf, const std::string& tcase)
{
    const std::string app = "compare_file_history";  // H_SOURCE (the attribute "source"): the same in both
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const int ret = common::RunScaleMain(app, [&] {
        common::CalendarSetup();
        common::TimeManagerInit();
        int r = 0;
        if (tcase == "1d") {
            const element::LineElement elem(kPolyOrder, false);
            const mesh::MeshLineDom1D mesh(kNeG, 0.0, 1.0, elem, 1, proc.nprocs, proc.myrank);
            r = WriteHistory<mesh::MeshLineDom1D, data::MeshField1D>(
                cpp, proc, mesh, "X", "XT", [] { felib_cmp_hist_f_init1d(kNeG, kPolyOrder); });
        } else if (tcase == "2d" || tcase == "2d_lm2") {
            const int nlocal = (tcase == "2d") ? 1 : 2;
            const int ntile = nlocal * proc.nprocs;
            const int nprcy = (ntile >= 4) ? 2 : 1;
            const int nprcx = ntile / nprcy;
            const element::QuadrilateralElement elem(kPolyOrder, false);
            const mesh::MeshRectDom2D mesh(kNeGX, kNeGY, 0.0, 1.0, 0.0, 2.0, true, true, elem, nlocal, nprcx, nprcy,
                                           proc.nprocs, proc.myrank);
            r = WriteHistory<mesh::MeshRectDom2D, data::MeshField2D>(cpp, proc, mesh, "XY", "XYT", [&] {
                felib_cmp_hist_f_init2d(kNeGX, kNeGY, kPolyOrder, nlocal, nprcx, nprcy);
            });
        } else if (tcase == "3d" || tcase == "3d_lm2") {
            const int nlocal = (tcase == "3d") ? 1 : 2;
            const int ntile = nlocal * proc.nprocs;
            const int nprcy = (ntile >= 4) ? 2 : 1;
            const int nprcx = ntile / nprcy;
            const element::HexahedralElement elem(kPolyOrder, kPolyOrderV, false);
            const mesh::MeshCubeDom3D mesh(kNeGX, kNeGY, kNeGZ, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, true, true, false, elem,
                                           nlocal, nprcx, nprcy, proc.nprocs, proc.myrank);
            r = WriteHistory<mesh::MeshCubeDom3D, data::MeshField3D>(cpp, proc, mesh, "XYZ", "XYZT", [&] {
                felib_cmp_hist_f_init3d(kNeGX, kNeGY, kNeGZ, kPolyOrder, kPolyOrderV, nlocal, nprcx, nprcy);
            });
        } else {
            throw std::invalid_argument("unknown case: " + tcase);
        }
        common::TimeManagerFinal();
        return r;
    });
    common::ScaleFinalize();
    return ret;
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 4 && (mode == "cpp" || mode == "f")) return Write(mode == "cpp", argv[2], argv[3]);
    if (argc == 3 && mode == "cmp") {
        const int nprocs = std::stoi(argv[2]);
        return RunTestMain("compare_file_history", [&] {
            for (int r = 0; r < nprocs; ++r) {
                char suffix[32];
                std::snprintf(suffix, sizeof(suffix), ".pe%06d.nc", r);
                try {
                    CompareFiles(std::string("history_cpp") + suffix, std::string("history_f") + suffix);
                } catch (const std::exception& e) {
                    Check(false, e.what());
                }
            }
        });
    }
    std::cerr << "usage: " << argv[0] << " cpp|f CONF CASE  or  " << argv[0] << " cmp NPROCS\n";
    return 2;
}
