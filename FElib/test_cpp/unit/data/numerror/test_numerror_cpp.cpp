// Unit test of data/scale_meshfield_analysis_numerror (MeshFieldAnalysisNumerror1D and 2D).
#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_analysis_numerror.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"
#include "utility/parallel_for.hpp"

using FElib::data::MeshFieldAnalysisNumerror1D;
using FElib::data::MeshFieldAnalysisNumerror2D;
using FElib::data::MeshFieldAnalysisNumerror3D;
using FElib::data::MeshFieldAnalysisNumerrorBase;
using FElib::data::NumerrorData1D;
using FElib::data::NumerrorData3D;
using FElib::test::Check;
using FElib::test::CheckThrows;

namespace {

void TestFormat()
{
    std::cout << "-- TestFormat\n";
    using B = MeshFieldAnalysisNumerrorBase;
    Check(B::FormatES18_8(2.00025933e-05) == "    2.00025933E-05", "ES18.8 of 2.00025933E-05");
    Check(B::FormatES18_8(0.0) == "    0.00000000E+00", "ES18.8 of 0");
    Check(B::FormatES18_8(-1.0) == "   -1.00000000E+00", "ES18.8 of -1");
    Check(B::FormatES18_8(1.5e-120) == "    1.50000000-120", "ES18.8 of 1.5E-120 (3-digit exponent without E)");
}

std::vector<std::vector<double>> ReadLog(const std::string& path, std::string& header)
{
    std::ifstream ifs(path);
    std::getline(ifs, header);
    std::vector<std::vector<double>> rows;
    std::string line;
    while (std::getline(ifs, line)) {
        std::istringstream is(line.substr(5));  // after "tsec="
        std::vector<double> r;
        double v;
        while (is >> v) r.push_back(v);
        rows.push_back(r);
    }
    return rows;
}

//! Checks the log of TestErrors1D/2D/3D (and removes it unless KEEP_LOG is set):
//! q0 = qexact, q1 = qexact + c1, evaluated at steps 1..6 (tsec = 0.1 step) with
//! log_step_interval 2 and nstep 5.
void VerifyLog(const std::string& base, double c1)
{
    MPI_Barrier(MPI_COMM_WORLD);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank != 0) return;
    std::string header;
    const auto rows = ReadLog(base + ".peall", header);
    if (!std::getenv("KEEP_LOG")) std::remove((base + ".peall").c_str());
    std::string expected;
    for (const char* v : {"q0", "q1"}) {
        for (const char* h : {"L1_error   (", "L2_error   (", "Linf_error (", "Ediss      (", "Edisp      ("}) {
            const std::string col = std::string(h) + v + ")";
            expected += std::string(25 - col.size(), ' ') + col;
        }
    }
    Check(header == expected,
          "the header (A25 per column)");
    // Steps 1 (the first), 3, 5 (every 2 steps) and 6 (after nstep = 5).
    Check(rows.size() == 4, "4 lines: steps 1, 3, 5 and 6");
    bool ok_t = rows.size() == 4, ok0 = true, ok1 = true;
    const double tsecs[] = {0.1, 0.3, 0.5, 0.6};
    for (std::size_t r = 0; r < rows.size() && r < 4; ++r) {
        const auto& v = rows[r];
        if (v.size() != 11) {
            ok0 = ok1 = false;
            continue;
        }
        ok_t = ok_t && std::abs(v[0] - tsecs[r]) < 1e-12;
        for (int k = 1; k <= 5; ++k) ok0 = ok0 && std::abs(v[static_cast<std::size_t>(k)]) < 1e-14;
        ok1 = ok1 && std::abs(v[6] - c1) < 1e-8 && std::abs(v[7] - c1) < 1e-8 && std::abs(v[8] - c1) < 1e-8 &&
              std::abs(v[9] - c1 * c1) < 1e-8 && std::abs(v[10]) < 1e-12;
    }
    Check(ok_t, "tsec of the lines");
    Check(ok0, "q = qexact: all the errors are 0");
    Check(ok1, "q = qexact + c: L1 = L2 = Linf = c, Ediss = c^2, Edisp = 0");
}

//! q = f(x) + c_v, qexact = f(x) (a cubic, exact in the elements of order 3) for two
//! variables (c_0 = 0, c_1 = 0.25):
//! L1 = L2 = Linf = |c|, Ediss = c^2, Edisp = 0.
void TestErrors1D()
{
    std::cout << "-- TestErrors1D\n";
    int rank = 0, nprocs = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    const FElib::element::LineElement elem(3, false);
    const FElib::mesh::MeshLineDom1D mesh(8 * nprocs, 0.0, 2.0, elem, 2, nprocs, rank);
    const std::string base = "test_numerror_tmp";
    const double c1 = 0.25;
    {
        MeshFieldAnalysisNumerror1D a(
            MPI_COMM_WORLD, mesh, elem, 6, base, 2, 5,
            [&](int, const FElib::mesh::LocalMesh1D& lc, double tsec, const NumerrorData1D& d) {
                const auto m = lc.DeviceData();
                const std::size_t np = d.q.extent(0), ni = d.qexact_intrp.extent(0);
                const auto epos = d.intrp_epos;
                const auto q = d.q;
                const auto qe = d.qexact;
                const auto qei = d.qexact_intrp;
                FElib::utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
                    const double x = m.pos_en(p, ke, 0);
                    const double f = x * x * x - 2.0 * x + tsec;
                    qe(p, ke, 0) = f;
                    qe(p, ke, 1) = f;
                    q(p, ke, 0) = f;
                    q(p, ke, 1) = f + c1;
                });
                FElib::utility::ParallelFor(ni, m.Ne, [=](std::size_t i, std::size_t ke) {
                    const double x0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 0);
                    const double x1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 1)), 0);
                    const double x = x0 + 0.5 * (epos(i, 0) + 1.0) * (x1 - x0);
                    const double f = x * x * x - 2.0 * x + tsec;
                    qei(i, ke, 0) = f;
                    qei(i, ke, 1) = f;
                });
            });
        Check(a.Regist("q0", "1") == 0 && a.Regist("q1", "1") == 1 && a.VarNum() == 2, "Regist returns 0, 1");
        Check(a.IntrpNp() == 6, "IntrpNp = PolyOrderErrorCheck");
        for (int step = 1; step <= 6; ++step) a.Evaluate(step, 0.1 * step);
        CheckThrows([&] { a.Regist("q2", "1"); }, "Regist after Evaluate");
    }
    VerifyLog(base, c1);
}

//! The same with a 2D rectangular mesh: f = x^3 - 2 x y^2 + tsec (exact in the
//! elements of order 3), IntrpNp = 6^2.
void TestErrors2D()
{
    std::cout << "-- TestErrors2D\n";
    int rank = 0, nprocs = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    const FElib::element::QuadrilateralElement elem(3, false);
    const FElib::mesh::MeshRectDom2D mesh(4 * nprocs, 3, 0.0, 2.0, 0.0, 1.0, true, true, elem, 1, nprocs, 1, nprocs,
                                          rank);
    const std::string base = "test_numerror2d_tmp";
    const double c1 = 0.25;
    {
        MeshFieldAnalysisNumerror2D a(
            MPI_COMM_WORLD, mesh, elem, 6, base, 2, 5,
            [&](int, const FElib::mesh::LocalMesh2D& lc, double tsec, const NumerrorData1D& d) {
                const auto m = lc.DeviceData();
                const std::size_t np = d.q.extent(0), ni = d.qexact_intrp.extent(0);
                const auto epos = d.intrp_epos;
                const auto q = d.q;
                const auto qe = d.qexact;
                const auto qei = d.qexact_intrp;
                FElib::utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
                    const double x = m.pos_en(p, ke, 0), y = m.pos_en(p, ke, 1);
                    const double f = x * x * x - 2.0 * x * y * y + tsec;
                    qe(p, ke, 0) = f;
                    qe(p, ke, 1) = f;
                    q(p, ke, 0) = f;
                    q(p, ke, 1) = f + c1;
                });
                FElib::utility::ParallelFor(ni, m.Ne, [=](std::size_t i, std::size_t ke) {
                    const double x0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 0);
                    const double x1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 1)), 0);
                    const double y0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 1);
                    const double y1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 2)), 1);
                    const double x = x0 + 0.5 * (epos(i, 0) + 1.0) * (x1 - x0);
                    const double y = y0 + 0.5 * (epos(i, 1) + 1.0) * (y1 - y0);
                    const double f = x * x * x - 2.0 * x * y * y + tsec;
                    qei(i, ke, 0) = f;
                    qei(i, ke, 1) = f;
                });
            });
        Check(a.Regist("q0", "1") == 0 && a.Regist("q1", "1") == 1, "2D: Regist returns 0, 1");
        Check(a.IntrpNp() == 36, "2D: IntrpNp = PolyOrderErrorCheck^2");
        for (int step = 1; step <= 6; ++step) a.Evaluate(step, 0.1 * step);
    }
    VerifyLog(base, c1);
}

//! As TestErrors2D on a 3D box (p_h = 3, p_v = 2) with f = x^3 - 2 x y^2 + z^2 + t.
void TestErrors3D()
{
    std::cout << "-- TestErrors3D\n";
    int rank = 0, nprocs = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    const FElib::element::HexahedralElement elem(3, 2, false);
    const FElib::mesh::MeshCubeDom3D mesh(2 * nprocs, 2, 3, 0.0, 2.0, 0.0, 1.0, 0.0, 1.5, true, true, false, elem, 1,
                                          nprocs, 1, nprocs, rank);
    const std::string base = "test_numerror3d_tmp";
    const double c1 = 0.25;
    {
        MeshFieldAnalysisNumerror3D a(
            MPI_COMM_WORLD, mesh, elem, 5, base, 2, 5,
            [&](int, const FElib::mesh::LocalMesh3D& lc, double tsec, const NumerrorData3D& d) {
                const auto m = lc.DeviceData();
                const std::size_t np = d.q.extent(0), ni = d.qexact_intrp.extent(0);
                const auto epos = d.intrp_epos;
                const auto q = d.q;
                const auto qe = d.qexact;
                const auto qei = d.qexact_intrp;
                FElib::utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
                    const double x = m.pos_en(p, ke, 0), y = m.pos_en(p, ke, 1), z = m.pos_en(p, ke, 2);
                    const double f = x * x * x - 2.0 * x * y * y + z * z + tsec;
                    qe(p, ke, 0) = f;
                    qe(p, ke, 1) = f;
                    q(p, ke, 0) = f;
                    q(p, ke, 1) = f + c1;
                });
                FElib::utility::ParallelFor(ni, m.Ne, [=](std::size_t i, std::size_t ke) {
                    const double x0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 0);
                    const double x1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 1)), 0);
                    const double y0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 1);
                    const double y1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 2)), 1);
                    const double z0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 2);
                    const double z1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 4)), 2);
                    const double x = x0 + 0.5 * (epos(i, 0) + 1.0) * (x1 - x0);
                    const double y = y0 + 0.5 * (epos(i, 1) + 1.0) * (y1 - y0);
                    const double z = z0 + 0.5 * (epos(i, 2) + 1.0) * (z1 - z0);
                    const double f = x * x * x - 2.0 * x * y * y + z * z + tsec;
                    qei(i, ke, 0) = f;
                    qei(i, ke, 1) = f;
                });
            });
        Check(a.Regist("q0", "1") == 0 && a.Regist("q1", "1") == 1, "3D: Regist returns 0, 1");
        Check(a.IntrpNp() == 125, "3D: IntrpNp = PolyOrderErrorCheck^3");
        for (int step = 1; step <= 6; ++step) a.Evaluate(step, 0.1 * step);
    }
    VerifyLog(base, c1);
}

void TestInvalid()
{
    std::cout << "-- TestInvalid\n";
    const FElib::element::LineElement elem(2, false);
    const FElib::mesh::MeshLineDom1D mesh(4, 0.0, 1.0, elem, 1, 1, 0);
    MPI_Comm self = MPI_COMM_SELF;
    CheckThrows([&] { MeshFieldAnalysisNumerror1D(self, mesh, elem, 0, "x", 1, 1, nullptr); },
                "PolyOrderErrorCheck < 1");
    CheckThrows([&] { MeshFieldAnalysisNumerror1D(self, mesh, elem, 3, "x", 0, 1, nullptr); },
                "log_step_interval < 1");
    CheckThrows([&] { MeshFieldAnalysisNumerror1D(self, mesh, elem, 3, "/nonexistent_dir/x", 1, 1, nullptr); },
                "the log cannot be opened");
}

}  // namespace

int main(int argc, char** argv)
{
    return FElib::test::RunMPITestMain("test_numerror_cpp", argc, argv, [] {
        TestFormat();
        TestErrors1D();
        TestErrors2D();
        TestErrors3D();
        TestInvalid();
    });
}
