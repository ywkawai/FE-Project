/*
 * Comparison of the netCDF files written and read by the C++ layer
 * (FElib/src_cpp/file/scale_file_base_meshfield) with those of
 * scale_file_base_meshfield of FElib Fortran (compare_file_base_f.F90).
 *
 * The program is run four times for each case (see the Makefile):
 *   compare_file_base cpp  test_cpp.conf CASE         C++ layer writes base_cpp.pe*.nc
 *   compare_file_base f    test_f.conf   FCASE        Fortran writes   base_f.pe*.nc
 *   compare_file_base read test_r.conf   CASE FCASE   the C++ layer reads base_f.pe*.nc and
 *                                                     Fortran reads base_cpp.pe*.nc
 *   compare_file_base cmp  NPROCS                     compare the files of each process
 * The cases are
 *   1d      MeshLineDom1D, NeG = 8, p = 3 (one process only, as for the history)
 *   1d_lm2  the same with two local meshes
 *   2d      MeshRectDom2D, 8 x 6 elements on [0,1]x[0,2], p = 3, one local mesh
 *           per process (NprcX x NprcY = 1 x 1 or 2 x 2); a second component
 *           (dimension names with the postfix "_b") on [0,2]x[0,1], 4 x 2 elements
 *   2d_lm2  the same with two local meshes per process, side by side in x
 *   2d_lm4  the same with 2 x 2 local meshes (one process)
 *   3d      MeshCubeDom3D, 8 x 6 x 4 elements on [0,1]x[0,2]x[0,3], p_h = 3,
 *           p_v = 2, one local mesh per process; the second component on
 *           [0,2]x[0,1]x[0,1], 4 x 2 x 2 elements
 *   3d_lm2, 3d_lm4  the same with several local meshes per process, as in 2D
 * The variables are q (REAL8), qx (REAL4, with a standard name), qt (with the
 * time interval 0.5 s, written at the two steps [0, 0.5] and [0.5, 1]), qs
 * (3D: on the horizontal plane) and p (the variable of the second component,
 * 2D and 3D). The global time attributes are written for 2000-01-01 00:00:00
 * with subsec 0.25.
 * The files are compared bit for bit (dimensions, variables, attributes
 * except those with the creation time and the rank). The values read by each
 * version from the files of the other must be the values written, exactly
 * (qx: rounded to REAL4); the reading also checks the steps of qt, the
 * reading of a local mesh into an array and (C++) the information of the
 * file and of its variables.
 */

#include <array>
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
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "file/scale_file_base_meshfield.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"

extern "C" {
void felib_cmp_fb_f_init1d(int NeG, int PolyOrder, int NLocalMeshPerPrc);
void felib_cmp_fb_f_init2d(int NeGX, int NeGY, int NeGX_b, int NeGY_b, int PolyOrder, int NLocalMeshPerPrc,
                           int NprcX, int NprcY);
void felib_cmp_fb_f_init3d(int NeGX, int NeGY, int NeGZ, int NeGX_b, int NeGY_b, int NeGZ_b, int PolyOrder_h,
                           int PolyOrder_v, int NLocalMeshPerPrc, int NprcX, int NprcY);
void felib_cmp_fb_f_set(int ifield, int lcdomID, const double* vals, int n);
void felib_cmp_fb_f_get(int ifield, int lcdomID, double* vals, int n);
void felib_cmp_fb_f_create(const char* basename, double timeinv, const int* date, double subsec);
void felib_cmp_fb_f_write(int ifield, double sec_str, double sec_end);
void felib_cmp_fb_f_open(const char* basename);
void felib_cmp_fb_f_read(int ifield, int step);
void felib_cmp_fb_f_read_local(int ifield);
int felib_cmp_fb_f_step_size(int ifield);
void felib_cmp_fb_f_close();
void felib_cmp_fb_f_final();
}

using namespace FElib;
using namespace FElib::test;

namespace {

constexpr int kNeG = 8;                                   // 1D
constexpr int kNeGX = 8, kNeGY = 6, kNeGZ = 4;            // 2D, 3D
constexpr int kNeGX_b = 4, kNeGY_b = 2, kNeGZ_b = 2;      // the second component
constexpr int kPolyOrder = 3;                             // also the horizontal order in 3D
constexpr int kPolyOrderV = 2;                            // 3D
constexpr double kTimeInv = 0.5;                          // qt
constexpr std::array<int, 6> kDate = {2000, 1, 1, 0, 0, 0};
constexpr double kSubsec = 0.25;
const std::string kTitle = "compare_file_base";

enum Field { kQ = 1, kQx = 2, kQt = 3, kQs = 4, kP = 5 };

//! The value of field f at (x, y, z), time t (qt) on process rank.
double Value(int f, double x, double y, double z, double t, int rank)
{
    const double pi = std::acos(-1.0);
    switch (f) {
    case kQ: return std::sin(2.0 * pi * x) * std::cos(pi * y) * (1.0 + z) + 0.1 * rank;
    case kQx: return static_cast<double>(static_cast<float>(x + 10.0 * y + 100.0 * z + 1.0 / 3.0));  // REAL4
    case kQt: return std::sin(2.0 * pi * (x - t)) * std::cos(pi * y) * (1.0 + z) + std::exp(x * y) * t;
    case kQs: return std::cos(2.0 * pi * x) * std::sin(pi * y) + 1.0 + 0.01 * rank;
    default: return 1.0e5 + std::exp(x) * (1.0 + y) * (2.0 + z) + rank;
    }
}

//! The values (Np, Ne) of field f on local mesh lc.
template <typename LocalMeshT>
std::vector<double> Values(const LocalMeshT& lc, int f, double t, int rank)
{
    const auto pos = lc.pos_en();
    const std::size_t np = pos.extent(0), ne = static_cast<std::size_t>(lc.Ne()), nd = pos.extent(2);
    std::vector<double> v(np * ne);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            v[p + ke * np] = Value(f, pos(p, ke, 0), nd > 1 ? pos(p, ke, 1) : 0.0, nd > 2 ? pos(p, ke, 2) : 0.0, t,
                                   rank);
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

//! Counts the values of a which differ from b (bit for bit).
std::size_t CountDiff(const std::vector<double>& a, const std::vector<double>& b)
{
    std::size_t nd = 0;
    for (std::size_t i = 0; i < a.size(); ++i) nd += (a[i] != b[i]) ? 1 : 0;
    return nd;
}

//! The meshes of a case: the main mesh and the mesh of the second component
//! (null in 1D), with the dimension type IDs of the variables.
template <typename MeshT>
struct CaseMeshes {
    const MeshT& mesh;
    const MeshT* mesh_b;
    int dt_main, dt_h;  // dt_h: qs (3D)
};

//! The fields of a case (C++ version).
template <typename MeshT, typename FieldT>
struct Fields {
    static constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    FieldT q, qx, qt;
    std::unique_ptr<data::MeshField2D> qs;
    std::unique_ptr<FieldT> p;
    explicit Fields(const CaseMeshes<MeshT>& m)
        : q("q", "1", m.mesh), qx("qx", "m", m.mesh), qt("qt", "1", m.mesh)
    {
        if constexpr (is3d) qs = std::make_unique<data::MeshField2D>("qs", "1", m.mesh.MeshRect2D());
        if (m.mesh_b) p = std::make_unique<FieldT>("p", "Pa", *m.mesh_b);
    }
};

//! Calls fn(f, n, lc) for every field f of the case and every local mesh n
//! of its mesh lc.
template <typename MeshT, typename Fn>
void ForEachLocal(const CaseMeshes<MeshT>& m, Fn&& fn)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    for (int n = 0; n < m.mesh.LocalMeshNum(); ++n) {
        for (int f : {kQ, kQx, kQt}) fn(f, n, m.mesh.LocalMesh(n));
        if constexpr (is3d) fn(int(kQs), n, m.mesh.MeshRect2D().LocalMesh(n));
        if (m.mesh_b) fn(int(kP), n, m.mesh_b->LocalMesh(n));
    }
}

// ---- writing -----------------------------------------------------------------

template <typename MeshT, typename FieldT>
void WriteCpp(const CaseMeshes<MeshT>& m, int rank)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    Fields<MeshT, FieldT> fld(m);
    file::FileBaseMeshField file(is3d ? 4 : 3, m.mesh, "MAIN", "");
    int comp_b = -1;
    if (m.mesh_b) comp_b = file.RegisterComp("SECOND", 1, *m.mesh_b, "_b");

    file.Create("base_cpp", kTitle, "REAL8", rank);
    file.DefVar(fld.q, "q", 0, m.dt_main, "REAL8");
    file.DefVar(fld.qx, "qx", 1, m.dt_main, "REAL4", "qx_standard");
    file.DefVar(fld.qt, "qt", 2, m.dt_main, "REAL8", "", kTimeInv);
    if (fld.qs) file.DefVar(*fld.qs, "qs", 3, m.dt_h, "REAL8");
    if (fld.p) file.DefVar(*fld.p, "p", 0, m.dt_main, "REAL8", "", std::nullopt, comp_b);
    file.EndDef();
    file.PutGlobalAttributeTime(kDate, kSubsec);

    // q, qx, qs, p at t = 0; qt at its two steps
    const auto set = [&](double t) {
        ForEachLocal(m, [&](int f, int n, const auto& lc) {
            const std::vector<double> v = Values(lc, f, t, rank);
            if (f == kQ) SetField(fld.q, n, v);
            if (f == kQx) SetField(fld.qx, n, v);
            if (f == kQt) SetField(fld.qt, n, v);
            if (f == kQs) SetField(*fld.qs, n, v);
            if (f == kP) SetField(*fld.p, n, v);
        });
        fld.q.UpdateDevice();
        fld.qx.UpdateDevice();
        fld.qt.UpdateDevice();
        if (fld.qs) fld.qs->UpdateDevice();
        if (fld.p) fld.p->UpdateDevice();
    };
    set(kTimeInv);
    file.WriteVar(0, fld.q, 0.0, 0.0);
    file.WriteVar(1, fld.qx, 0.0, 0.0);
    file.WriteVar(2, fld.qt, 0.0, kTimeInv);
    if (fld.qs) file.WriteVar(3, *fld.qs, 0.0, 0.0);
    if (fld.p) file.WriteVar(0, *fld.p, 0.0, 0.0, comp_b);
    set(2.0 * kTimeInv);
    file.WriteVar(2, fld.qt, kTimeInv, 2.0 * kTimeInv);
    file.Close();
}

template <typename MeshT>
void WriteFortran(const CaseMeshes<MeshT>& m, int rank)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    felib_cmp_fb_f_create("base_f", kTimeInv, kDate.data(), kSubsec);
    const auto set = [&](double t) {
        ForEachLocal(m, [&](int f, int n, const auto& lc) {
            const std::vector<double> v = Values(lc, f, t, rank);
            felib_cmp_fb_f_set(f, n, v.data(), static_cast<int>(v.size()));
        });
    };
    set(kTimeInv);
    felib_cmp_fb_f_write(kQ, 0.0, 0.0);
    felib_cmp_fb_f_write(kQx, 0.0, 0.0);
    felib_cmp_fb_f_write(kQt, 0.0, kTimeInv);
    if (is3d) felib_cmp_fb_f_write(kQs, 0.0, 0.0);
    if (m.mesh_b) felib_cmp_fb_f_write(kP, 0.0, 0.0);
    set(2.0 * kTimeInv);
    felib_cmp_fb_f_write(kQt, kTimeInv, 2.0 * kTimeInv);
    felib_cmp_fb_f_close();
}

// ---- reading -----------------------------------------------------------------

//! The C++ layer reads the files of Fortran (base_f).
template <typename MeshT, typename FieldT>
void ReadCpp(const CaseMeshes<MeshT>& m, int rank)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    Fields<MeshT, FieldT> fld(m);
    file::FileBaseMeshField file(is3d ? 4 : 3, m.mesh, "MAIN", "");
    int comp_b = -1;
    if (m.mesh_b) comp_b = file.RegisterComp("SECOND", 1, *m.mesh_b, "_b");
    file.Open("base_f", rank);

    const file::FileBaseMeshField::CommonInfo ci = file.GetCommonInfo();
    Check(ci.title == kTitle, "C++ reads: the title (" + ci.title + ")");
    Check(file.GetVarStepSize("qt") == 2, "C++ reads: two steps of qt");
    const file::FileBaseMeshField::DataInfo di = file.GetDataInfo("qt", 2);
    Check(di.description == "qt" && di.units == "1" && di.time_start == kTimeInv && di.time_end == 2.0 * kTimeInv,
          "C++ reads: the information of qt at step 2 (" + di.description + ", " + di.units + ", " +
              std::to_string(di.time_start) + ", " + std::to_string(di.time_end) + ")");
    const file::FileBaseMeshField::DataInfo dx = file.GetDataInfo("qx");
    Check(dx.units == "m" && dx.standard_name == "qx_standard",
          "C++ reads: the information of qx (" + dx.units + ", " + dx.standard_name + ")");

    // the fields; qt at step 1, then at step 2 (qt2)
    file.ReadVar(m.dt_main, "q", fld.q);
    file.ReadVar(m.dt_main, "qx", fld.qx);
    file.ReadVar(m.dt_main, "qt", fld.qt, 1);
    FieldT qt2("qt", "1", m.mesh);
    file.ReadVar(m.dt_main, "qt", qt2, 2);
    if (fld.qs) file.ReadVar(m.dt_h, "qs", *fld.qs);
    if (fld.p) file.ReadVar(m.dt_main, "p", *fld.p, std::nullopt, std::nullopt, comp_b);
    // q on the first local mesh, into an array (offset 0)
    FieldT ql("ql", "1", m.mesh);
    if constexpr (std::is_same_v<MeshT, mesh::MeshLineDom1D>) {
        file.ReadVar(m.dt_main, "q", m.mesh.LocalMesh(0), 0, ql.Local(0).val());
    } else if constexpr (is3d) {
        file.ReadVar(m.dt_main, "q", m.mesh.LocalMesh(0), 0, 0, 0, ql.Local(0).val());
    } else {
        file.ReadVar(m.dt_main, "q", m.mesh.LocalMesh(0), 0, 0, ql.Local(0).val());
    }
    file.Close();

    std::size_t ndiff = 0, nval = 0;
    ForEachLocal(m, [&](int f, int n, const auto& lc) {
        const double t = (f == kQt) ? kTimeInv : 0.0;
        const std::vector<double> v = Values(lc, f, t, rank);
        std::vector<double> r;
        if (f == kQ) r = GetField(fld.q, n, v.size());
        if (f == kQx) r = GetField(fld.qx, n, v.size());
        if (f == kQt) r = GetField(fld.qt, n, v.size());
        if (f == kQs) r = GetField(*fld.qs, n, v.size());
        if (f == kP) r = GetField(*fld.p, n, v.size());
        ndiff += CountDiff(r, v);
        nval += v.size();
        if (f == kQt) {
            ndiff += CountDiff(GetField(qt2, n, v.size()), Values(lc, f, 2.0 * kTimeInv, rank));
            nval += v.size();
        }
        if (f == kQ && n == 0) {
            ndiff += CountDiff(GetField(ql, n, v.size()), v);
            nval += v.size();
        }
    });
    Check(ndiff == 0, "C++ reads the values written by Fortran (" + std::to_string(nval) + " values, " +
                          std::to_string(ndiff) + " differ)");
}

//! Fortran reads the files of the C++ layer (base_cpp).
template <typename MeshT>
void ReadFortran(const CaseMeshes<MeshT>& m, int rank)
{
    constexpr bool is3d = std::is_same_v<MeshT, mesh::MeshCubeDom3D>;
    felib_cmp_fb_f_open("base_cpp");
    Check(felib_cmp_fb_f_step_size(kQt) == 2, "Fortran reads: two steps of qt");
    std::size_t ndiff = 0, nval = 0;
    const auto check = [&](int f, double t, bool first_local_only) {
        ForEachLocal(m, [&](int g, int n, const auto& lc) {
            if (g != f || (first_local_only && n != 0)) return;
            const std::vector<double> v = Values(lc, f, t, rank);
            std::vector<double> r(v.size());
            felib_cmp_fb_f_get(f, n, r.data(), static_cast<int>(r.size()));
            ndiff += CountDiff(r, v);
            nval += v.size();
        });
    };
    felib_cmp_fb_f_read(kQ, 0);
    check(kQ, 0.0, false);
    felib_cmp_fb_f_read(kQx, 0);
    check(kQx, 0.0, false);
    felib_cmp_fb_f_read(kQt, 1);
    check(kQt, kTimeInv, false);
    felib_cmp_fb_f_read(kQt, 2);
    check(kQt, 2.0 * kTimeInv, false);
    if (is3d) {
        felib_cmp_fb_f_read(kQs, 0);
        check(kQs, 0.0, false);
    }
    if (m.mesh_b) {
        felib_cmp_fb_f_read(kP, 0);
        check(kP, 0.0, false);
    }
    // qx on the first local mesh (its field is set to zero first)
    ForEachLocal(m, [&](int f, int n, const auto& lc) {
        if (f != kQx || n != 0) return;
        const std::vector<double> z(Values(lc, f, 0.0, rank).size(), 0.0);
        felib_cmp_fb_f_set(f, n, z.data(), static_cast<int>(z.size()));
    });
    felib_cmp_fb_f_read_local(kQx);
    check(kQx, 0.0, true);
    felib_cmp_fb_f_close();
    Check(ndiff == 0, "Fortran reads the values written by C++ (" + std::to_string(nval) + " values, " +
                          std::to_string(ndiff) + " differ)");
}

// ---- driver ------------------------------------------------------------------

//! Runs the step (mode cpp, f or read) of a case: cpp_case for the C++
//! layer, f_case for Fortran.
template <typename MeshT, typename FieldT>
void RunCase(const std::string& mode, const CaseMeshes<MeshT>& mc, const CaseMeshes<MeshT>& mf, int rank,
             const std::function<void()>& init_f)
{
    if (mode == "cpp") {
        WriteCpp<MeshT, FieldT>(mc, rank);
        return;
    }
    init_f();
    if (mode == "f") {
        WriteFortran(mf, rank);
    } else {
        ReadCpp<MeshT, FieldT>(mc, rank);
        ReadFortran(mf, rank);
    }
    felib_cmp_fb_f_final();
}

//! The number of local meshes per process of a case, and the process grid.
struct Tiles {
    int nlocal, nprcx, nprcy;
    Tiles(const std::string& c, int nprocs)
    {
        nlocal = (c.size() > 3) ? std::stoi(c.substr(5)) : 1;  // e.g. 2d_lm2
        const int ntile = nlocal * nprocs;
        nprcy = (ntile >= 4) ? 2 : 1;
        nprcx = ntile / nprcy;
    }
};

int Run(const std::string& mode, const std::string& conf, const std::string& cpp_case, const std::string& f_case)
{
    const std::string app = "compare_file_base";  // H_SOURCE (the attribute "source"): the same in both
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const auto body = [&] {
        common::CalendarSetup();
        const std::string dim = cpp_case.substr(0, 2);
        if (f_case.substr(0, 2) != dim) throw std::invalid_argument("the cases differ in dimension");
        const int rank = proc.myrank;
        if (dim == "1d") {
            const element::LineElement elem(kPolyOrder, false);
            const int nlocal = Tiles(cpp_case, proc.nprocs).nlocal;
            const mesh::MeshLineDom1D mesh(kNeG, 0.0, 1.0, elem, nlocal, proc.nprocs, proc.myrank);
            const CaseMeshes<mesh::MeshLineDom1D> m{mesh, nullptr, mesh::MeshBase1D::kDimTypeID_X, -1};
            RunCase<mesh::MeshLineDom1D, data::MeshField1D>(mode, m, m, rank,
                                                            [&] { felib_cmp_fb_f_init1d(kNeG, kPolyOrder, nlocal); });
        } else if (dim == "2d") {
            const element::QuadrilateralElement elem(kPolyOrder, false);
            const auto meshes = [&](const Tiles& t) {
                return std::make_pair(
                    std::make_unique<mesh::MeshRectDom2D>(kNeGX, kNeGY, 0.0, 1.0, 0.0, 2.0, true, true, elem,
                                                          t.nlocal, t.nprcx, t.nprcy, proc.nprocs, proc.myrank),
                    std::make_unique<mesh::MeshRectDom2D>(kNeGX_b, kNeGY_b, 0.0, 2.0, 0.0, 1.0, true, true, elem,
                                                          t.nlocal, t.nprcx, t.nprcy, proc.nprocs, proc.myrank));
            };
            const Tiles tc(cpp_case, proc.nprocs), tf(f_case, proc.nprocs);
            const auto c = meshes(tc), f = meshes(tf);
            const int dt = mesh::MeshBase2D::kDimTypeID_XY;
            RunCase<mesh::MeshRectDom2D, data::MeshField2D>(
                mode, {*c.first, c.second.get(), dt, -1}, {*f.first, f.second.get(), dt, -1}, rank, [&] {
                    felib_cmp_fb_f_init2d(kNeGX, kNeGY, kNeGX_b, kNeGY_b, kPolyOrder, tf.nlocal, tf.nprcx, tf.nprcy);
                });
        } else if (dim == "3d") {
            const element::HexahedralElement elem(kPolyOrder, kPolyOrderV, false);
            const auto meshes = [&](const Tiles& t) {
                return std::make_pair(
                    std::make_unique<mesh::MeshCubeDom3D>(kNeGX, kNeGY, kNeGZ, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, true,
                                                          true, false, elem, t.nlocal, t.nprcx, t.nprcy,
                                                          proc.nprocs, proc.myrank),
                    std::make_unique<mesh::MeshCubeDom3D>(kNeGX_b, kNeGY_b, kNeGZ_b, 0.0, 2.0, 0.0, 1.0, 0.0, 1.0,
                                                          true, true, false, elem, t.nlocal, t.nprcx, t.nprcy,
                                                          proc.nprocs, proc.myrank));
            };
            const Tiles tc(cpp_case, proc.nprocs), tf(f_case, proc.nprocs);
            const auto c = meshes(tc), f = meshes(tf);
            const int dt = mesh::MeshBase3D::kDimTypeID_XYZ, dth = mesh::MeshBase3D::kDimTypeID_XY;
            RunCase<mesh::MeshCubeDom3D, data::MeshField3D>(
                mode, {*c.first, c.second.get(), dt, dth}, {*f.first, f.second.get(), dt, dth}, rank, [&] {
                    felib_cmp_fb_f_init3d(kNeGX, kNeGY, kNeGZ, kNeGX_b, kNeGY_b, kNeGZ_b, kPolyOrder, kPolyOrderV,
                                          tf.nlocal, tf.nprcx, tf.nprcy);
                });
        } else {
            throw std::invalid_argument("unknown case: " + cpp_case);
        }
    };
    int ret = 0;
    if (mode == "read") {
        ret = RunTestMain("compare_file_base (read, rank " + std::to_string(proc.myrank) + ")", body);
    } else {
        ret = common::RunScaleMain(app, [&] {
            body();
            return 0;
        });
    }
    common::ScaleFinalize();
    return ret;
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 4 && (mode == "cpp" || mode == "f")) return Run(mode, argv[2], argv[3], argv[3]);
    if (argc == 5 && mode == "read") return Run(mode, argv[2], argv[3], argv[4]);
    if (argc == 3 && mode == "cmp") {
        const int nprocs = std::stoi(argv[2]);
        return RunTestMain("compare_file_base", [&] {
            for (int r = 0; r < nprocs; ++r) {
                char suffix[32];
                std::snprintf(suffix, sizeof(suffix), ".pe%06d.nc", r);
                try {
                    CompareFiles(std::string("base_cpp") + suffix, std::string("base_f") + suffix);
                } catch (const std::exception& e) {
                    Check(false, e.what());
                }
            }
        });
    }
    std::cerr << "usage: " << argv[0] << " cpp|f CONF CASE  or  " << argv[0] << " read CONF CASE FCASE  or  "
              << argv[0] << " cmp NPROCS\n";
    return 2;
}
