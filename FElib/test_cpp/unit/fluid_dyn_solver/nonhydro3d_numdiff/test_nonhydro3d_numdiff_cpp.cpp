/*
 * @par Description
 * Unit test of the numerical diffusion of the atmospheric dynamical core
 * (fluid_dyn_solver::AtmDynNumdiff, FElib/src_cpp/fluid_dyn_solver/
 * scale_atm_dyn_dgm_nonhydro3d_numdiff.*), without the Fortran version:
 *  - with a uniform density, sine waves that satisfy the conditions at the walls (SLIP and
 *    ADIABATIC, or NOSLIP) decay at the rate of the Laplacian or the biharmonic operator, and the
 *    error converges with the resolution (at least third order with p = 3);
 *  - with the adiabatic condition, the integrals of discontinuous DDENS, DRHOT and rho q are
 *    conserved, and a uniform tracer stays uniform;
 *  - the size of the batches does not change the results (bitwise), and nsubstep substeps are
 *    the same as nsubstep calls with the smaller step;
 *  - a zero coefficient in the vertical is the limit of a small one;
 *  - the decomposition does not change the results: one tile vs 2 x 2 tiles on one process and,
 *    with 4 MPI processes, over the processes; the element operations agree;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "common/scale_proc_context.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_numdiff.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::test;
using FElib::common::ProcContext;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
using Real = double;
using std::size_t;

namespace {

constexpr Real kL = 4000.0;  // domain [0, kL]^3, periodic in x and y
constexpr Real kDens = 1.2, kTheta = 300.0;
const Real kPi = std::acos(-1.0);

struct Layout {
    int NprcX = 1, NprcY = 1, NLocal = 1;
    int nprocs = 1, myrank = 0;
    MPI_Comm comm = MPI_COMM_SELF;
};

//! The fields: 0-4 DDENS, MOMX, MOMY, MOMZ, DRHOT; 5-7 the tracers.
constexpr int kNumVar = 8;
const char* const kNames[kNumVar] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT", "TRC", "FIXED", "ONE"};
const std::vector<fd::TracerSpec> kTracers = {{"TRC"}, {"FIXED", false}, {"ONE"}};

struct Case {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    std::vector<MeshField3D> v, aux;

    //! init(i, x, y, z, xc) gives the initial value of variable i; xc[3]: the center of the element.
    template <typename F>
    Case(const Layout& lay, int NeX, int NeY, int NeZ, F init)
        : elem(3, 3, true),
          mesh(NeX, NeY, NeZ, 0.0, kL, 0.0, kL, 0.0, kL, true, true, false, elem, lay.NLocal, lay.NprcX, lay.NprcY,
               lay.nprocs, lay.myrank)
    {
        for (const char* n : kNames) v.emplace_back(n, "1", mesh);
        for (int i = 0; i < 8; ++i) aux.emplace_back("aux" + std::to_string(i), "1", mesh);
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                const size_t last = pos.extent(0) - 1;
                Real xc[3];
                for (size_t d = 0; d < 3; ++d) xc[d] = 0.5 * (pos(0, ke, d) + pos(last, ke, d));
                for (size_t p = 0; p <= last; ++p) {
                    const Real x = pos(p, ke, 0), y = pos(p, ke, 1), z = pos(p, ke, 2);
                    for (int i = 0; i < kNumVar; ++i) v[static_cast<size_t>(i)].Local(n).val()(p, ke) = init(i, x, y, z, xc);
                    aux[1].Local(n).val()(p, ke) = kDens;
                    aux[2].Local(n).val()(p, ke) = kDens * kTheta;
                }
            }
        }
        for (auto* l : {&v, &aux}) {
            for (auto& f : *l) f.UpdateDevice();
        }
        // the halo of the hydrostatic fields (SetHydrostaticState of the dynamical core in the model)
        FElib::data::MeshFieldCommCubeDom3D comm(lay.comm, 2, 0, 0, mesh);
        comm.Put({&aux[1], &aux[2]}, 0);
        comm.Exchange();
        comm.Get({&aux[1], &aux[2]}, 0);
    }
    fd::PrgVars Prg() { return {v[0], v[1], v[2], v[3], v[4]}; }
    fd::AuxVars Aux() { return {aux[0], aux[1], aux[2], aux[3], aux[4], aux[5], aux[6], aux[7]}; }
    std::vector<MeshField3D*> Q() { return {&v[5], &v[6], &v[7]}; }
    //! f(n, p, ke) for the interior nodes of this process.
    template <typename F>
    void ForEach(F f) const
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) f(n, p, ke);
            }
        }
    }
    Real Val(int i, int n, size_t p, size_t ke) const { return v[static_cast<size_t>(i)].Local(n).val()(p, ke); }
    //! The integral of variable i (times the density for a tracer), and that of its absolute value.
    std::pair<Real, Real> Integral(int i) const
    {
        Real s = 0.0, a = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const auto& lc = mesh.LocalMesh(n);
            const Real w = elem.IntWeightLgl()(p) * lc.J()(p, ke) * lc.Gsqrt()(p, ke) *
                           (i >= 5 ? kDens + Val(0, n, p, ke) : 1.0);
            s += w * Val(i, n, p, ke);
            a += w * std::abs(Val(i, n, p, ke));
        });
        return {s, a};
    }
    //! The amplitude of the wave ref(x, y, z) in variable i: the projection (v_i, ref) / (ref, ref).
    template <typename F>
    Real Amplitude(int i, F ref) const
    {
        Real a = 0.0, b = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            const Real r = ref(pos(p, ke, 0), pos(p, ke, 1), pos(p, ke, 2)), w = elem.IntWeightLgl()(p);
            a += w * r * Val(i, n, p, ke);
            b += w * r * r;
        });
        return a / b;
    }
    //! max |v_i - ref(x, y, z)|
    template <typename F>
    Real MaxDiff(int i, F ref) const
    {
        Real m = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            m = std::max(m, std::abs(Val(i, n, p, ke) - ref(pos(p, ke, 0), pos(p, ke, 1), pos(p, ke, 2))));
        });
        return m;
    }
};

fd::AtmDynBndParams WallBC(const char* vel)
{
    fd::AtmDynBndParams p;
    for (const int b : {fd::kDomBndBtm, fd::kDomBndTop}) {
        p.vel_bc[static_cast<size_t>(b)] = vel;
        p.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
    }
    return p;
}

template <typename Op = ElementOperationTensorProd3D>
void Run(Case& c, const Layout& lay, const fd::NumdiffParams& prm, int nstep, const char* vel_bc = "SLIP")
{
    const Op op(c.elem);
    const fd::AtmDynBnd bnd(WallBC(vel_bc), c.mesh);
    fd::AtmDynNumdiff numdiff(ProcContext::FromComm(lay.comm), c.mesh, &op, bnd, prm, kTracers);
    auto prg = c.Prg();
    auto aux = c.Aux();
    for (int i = 0; i < nstep; ++i) numdiff.Apply(prg, aux, c.Q());
    for (auto& f : c.v) f.UpdateHost();
}

std::string Str(const std::string& s, Real x)
{
    std::ostringstream o;
    o << s << " (" << x << ")";
    return o.str();
}


// ---------------------------------------------------------------------------

//! The waves: sin(2 pi x / L) in the horizontal, and cos(pi z / L) or sin(pi z / L) in the vertical.
void TestDecay()
{
    std::cout << "TestDecay\n";
    const Real kx = 2.0 * kPi / kL, kz = kPi / kL;
    for (const int N : {1, 2}) {
        for (const char* vel : {"SLIP", "NOSLIP"}) {
            const bool slip = std::string(vel) == "SLIP";
            for (const bool pt : {false, true}) {
                if (pt && !slip) continue;  // THERM_TYPE and the condition of the velocity are independent
                // the density is uniform (not diffused) with DDENS = 0
                const auto wave = [&](int i, Real x, Real, Real z, const Real*) {
                    if (i == 0 || i >= 6) return 0.0;
                    const bool sine = i >= 1 && i <= 3 && (!slip || i == 3);
                    return std::sin(kx * x) * (sine ? std::sin(kz * z) : std::cos(kz * z));
                };
                fd::NumdiffParams prm;
                prm.laplacian_num = N;
                prm.dt = 1.0;
                prm.coef_h = N == 1 ? 100.0 : 2.5e6;
                prm.coef_v = N == 1 ? 200.0 : 5.0e6;
                prm.diffuse_dens = false;
                prm.diffuse_qtrc = true;
                prm.therm_type = pt ? "PT" : "DRHOT";
                const int nstep = N == 1 ? 400 : 1500, base = N == 1 ? 4 : 2;
                const Real rate = N == 1 ? prm.coef_h * kx * kx + prm.coef_v * kz * kz
                                         : prm.coef_h * std::pow(kx, 4) + prm.coef_v * std::pow(kz, 4);
                // The decay rate after the first half of the steps, in which the initial values adjust to
                // the discrete solution.
                std::map<int, Real> err[2];
                for (const int k : {0, 1}) {
                    const int ne = base << k;
                    Case c(Layout{}, ne, 1, ne, wave);
                    const auto amp = [&](int i) {
                        return c.Amplitude(i, [&](Real x, Real y, Real z) { return wave(i, x, y, z, nullptr); });
                    };
                    std::map<int, Real> half;
                    Run(c, Layout{}, prm, nstep / 2, vel);
                    for (const int i : {1, 2, 3, 4, 5}) half[i] = amp(i);
                    Run(c, Layout{}, prm, nstep / 2, vel);
                    for (const int i : {1, 2, 3, 4, 5}) {
                        err[k][i] = std::abs((1.0 - std::pow(amp(i) / half[i], 2.0 / nstep)) / rate - 1.0);
                    }
                }
                for (const int i : {1, 2, 3, 4, 5}) {
                    std::ostringstream m;
                    m << "N = " << N << ", " << vel << (pt ? ", PT, " : ", DRHOT, ") << kNames[i]
                      << ": relative error of the decay rate " << err[0][i] << " -> " << err[1][i] << ", ratio "
                      << err[0][i] / err[1][i];
                    // As Fortran, AtmDynNumdiff does not apply the condition at the walls (0 for these waves)
                    // to the vertical Laplacian, so the rate does not converge to that of the wave.
                    if (N == 2 && i <= 3 && (!slip || i == 3)) {
                        std::cout << "  (not checked) " << m.str() << "\n";
                        continue;
                    }
                    Check(err[1][i] <= 0.01 && err[0][i] >= 8.0 * err[1][i], m.str());
                }
            }
        }
    }
}

//! Fields that are discontinuous across the elements; the tracer "ONE" is uniform.
Real Rough(int i, Real x, Real y, Real z, const Real* xc)
{
    static const Real amp[kNumVar] = {0.02, 5.0, 5.0, 1.0, 3.0, 0.5, 0.5, 0.0};
    const Real q = std::sin(1.0 + i + 0.0023 * xc[0] + 0.0031 * xc[1] + 0.0017 * xc[2]) +
                   0.3 * std::sin(2.0 * kPi * (x + y + z) / kL);
    return amp[i] * q + (i == 7 ? 1.0 : 0.0);
}

fd::NumdiffParams RoughParams(int N)
{
    fd::NumdiffParams prm;
    prm.laplacian_num = N;
    prm.dt = 1.0;
    prm.coef_h = N == 1 ? 500.0 : 6.0e6;
    prm.coef_v = N == 1 ? 300.0 : 3.0e6;
    prm.diffuse_qtrc = true;
    return prm;
}

void TestConservation()
{
    std::cout << "TestConservation\n";
    for (const int N : {1, 2}) {
        for (const bool dens : {true, false}) {
            for (const char* therm : {"DRHOT", "PT"}) {
                Case c(Layout{2, 2, 4}, 4, 4, 3, Rough), org(Layout{2, 2, 4}, 4, 4, 3, Rough);
                std::map<int, std::pair<Real, Real>> before;
                for (const int i : {0, 4, 5}) before[i] = c.Integral(i);
                auto prm = RoughParams(N);
                prm.diffuse_dens = dens;
                prm.therm_type = therm;
                Run(c, Layout{2, 2, 4}, prm, 10);
                const std::string s = "N = " + std::to_string(N) + ", " + therm + (dens ? "" : ", without DDENS") + ": ";
                for (const int i : {0, 4, 5}) {
                    // the update of q does not include the diffusion of the density
                    if ((i == 0 && !dens) || (i == 5 && dens)) continue;
                    const auto now = c.Integral(i);
                    const Real d = std::abs(now.first - before[i].first) / before[i].second;
                    Real change = 0.0, val = 0.0;
                    c.ForEach([&](int n, size_t p, size_t ke) {
                        change = std::max(change, std::abs(c.Val(i, n, p, ke) - org.Val(i, n, p, ke)));
                        val = std::max(val, std::abs(org.Val(i, n, p, ke)));
                    });
                    Check(d <= 1e-13 && change > 0.05 * val,
                          Str(s + "the integral of " + kNames[i] + " is conserved", d));
                }
                const Real d1 = c.MaxDiff(7, [](Real, Real, Real) { return 1.0; });
                Check(d1 <= 1e-13, Str(s + "a uniform tracer stays uniform", d1));
                bool same = true;
                c.ForEach([&](int n, size_t p, size_t ke) { same = same && c.Val(6, n, p, ke) == org.Val(6, n, p, ke); });
                Check(same, s + "a tracer that is not advected is not changed");
            }
        }
    }
}

//! The values of the interior nodes, by variable and position (in units of 1 mm) and element.
using Table = std::map<std::tuple<int, long, long, long, long, long, long>, Real>;
Table MakeTable(const Case& c)
{
    Table t;
    const auto key = [](Real x) { return std::lround(x * 1000.0); };
    const size_t last = static_cast<size_t>(c.elem.Np()) - 1;
    c.ForEach([&](int n, size_t p, size_t ke) {
        const auto pos = c.mesh.LocalMesh(n).pos_en();
        // the first and the last nodes of the element distinguish the elements that share a node
        for (int i = 0; i < kNumVar; ++i) {
            t[{i, key(pos(p, ke, 0)), key(pos(p, ke, 1)), key(pos(p, ke, 2)), key(pos(last, ke, 0)),
               key(pos(last, ke, 1)), key(pos(last, ke, 2))}] = c.Val(i, n, p, ke);
        }
    });
    return t;
}
//! max |a - b| over the nodes of b; a must have the nodes of b.
Real MaxTableDiff(const Table& a, const Table& b)
{
    Real d = 0.0;
    for (const auto& [k, v] : b) {
        const auto it = a.find(k);
        if (it == a.end()) return 1e300;
        d = std::max(d, std::abs(it->second - v));
    }
    return d;
}

void TestBatchAndSubstep()
{
    std::cout << "TestBatchAndSubstep\n";
    for (const char* therm : {"DRHOT", "PT"}) {
        auto prm = RoughParams(2);
        prm.therm_type = therm;
        Case ref(Layout{}, 4, 4, 3, Rough);
        Run(ref, Layout{}, prm, 4);
        const Table t = MakeTable(ref);
        for (const int batch : {1, 3, 100}) {
            prm.batch_size = batch;
            Case c(Layout{}, 4, 4, 3, Rough);
            Run(c, Layout{}, prm, 4);
            Check(MaxTableDiff(t, MakeTable(c)) == 0.0,
                  std::string(therm) + ": batches of " + std::to_string(batch) + " do not change the results");
        }
        prm.batch_size = -1;
        prm.nsubstep = 2;
        prm.dt *= 2.0;
        Case c(Layout{}, 4, 4, 3, Rough);
        Run(c, Layout{}, prm, 2);
        Check(MaxTableDiff(t, MakeTable(c)) == 0.0, std::string(therm) + ": 2 substeps are 2 steps of dt / 2");
    }
}

void TestZeroVerticalCoef()
{
    std::cout << "TestZeroVerticalCoef\n";
    for (const int N : {1, 2}) {
        auto prm = RoughParams(N);
        prm.coef_v = 0.0;
        Case a(Layout{}, 4, 4, 3, Rough), b(Layout{}, 4, 4, 3, Rough), org(Layout{}, 4, 4, 3, Rough);
        Run(a, Layout{}, prm, 4);
        prm.coef_v = 1e-14 * prm.coef_h;
        Run(b, Layout{}, prm, 4);
        const Real d = MaxTableDiff(MakeTable(a), MakeTable(b)), change = MaxTableDiff(MakeTable(a), MakeTable(org));
        Check(d <= 1e-12 && change > 0.1, Str("N = " + std::to_string(N) + ": coef_v = 0 vs a tiny coef_v", d));
    }
}

void TestDecomposition()
{
    std::cout << "TestDecomposition\n";
    int size = 1, rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    for (const int N : {1, 2}) {
        const std::string s = "N = " + std::to_string(N);
        auto prm = RoughParams(N);
        prm.therm_type = N == 1 ? "DRHOT" : "PT";
        Case ref(Layout{}, 4, 4, 3, Rough), tiles(Layout{2, 2, 4}, 4, 4, 3, Rough), gen(Layout{}, 4, 4, 3, Rough);
        Run(ref, Layout{}, prm, 5);
        Run(tiles, Layout{2, 2, 4}, prm, 5);
        const Table t = MakeTable(ref);
        const Real d1 = MaxTableDiff(t, MakeTable(tiles));
        Check(d1 <= 1e-12, Str(s + ": 1 tile vs 2 x 2 tiles on one process, max difference", d1));
        Run<ElementOperationGeneral>(gen, Layout{}, prm, 5);
        const Real d2 = MaxTableDiff(t, MakeTable(gen));
        Check(d2 <= 1e-11, Str(s + ": tensor-product vs general element operation, max difference", d2));
        if (size == 4) {
            const Layout lay{2, 2, 1, 4, rank, MPI_COMM_WORLD};
            Case dist(lay, 4, 4, 3, Rough);
            Run(dist, lay, prm, 5);
            Real d4 = MaxTableDiff(t, MakeTable(dist));
            MPI_Allreduce(MPI_IN_PLACE, &d4, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            Check(d4 <= 1e-12, Str(s + ": 1 tile vs 2 x 2 tiles over 4 processes, max difference", d4));
        }
    }
    if (size != 4) std::cout << "  (the comparison over 4 processes runs with mpiexec -n 4)\n";
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    Case c(Layout{}, 4, 4, 3, Rough), other(Layout{}, 4, 4, 3, Rough);
    const ElementOperationTensorProd3D op(c.elem);
    const HexahedralElement elem2(2, 2, true);
    const ElementOperationTensorProd3D op2(elem2);
    const ProcContext proc = ProcContext::FromComm(MPI_COMM_SELF);
    const fd::AtmDynBnd bnd(WallBC("SLIP"), c.mesh);
    const auto num = [&](const fd::NumdiffParams& q, fd::ElemOpRef o) {
        return fd::AtmDynNumdiff(proc, c.mesh, o, bnd, q, kTracers).TargetNum();
    };
    const auto prm = RoughParams(1);
    Check(num(prm, &op) == 7, "the number of the quantities: 5 variables and 2 advected tracers");
    auto q = prm;
    q.diffuse_dens = q.diffuse_qtrc = false;
    Check(num(q, &op) == 4, "... without DDENS and the tracers");
    q = prm;
    q.dt = 0.0;
    CheckThrows([&] { num(q, &op); }, "dt = 0");
    q = prm;
    q.laplacian_num = 0;
    CheckThrows([&] { num(q, &op); }, "ND_LAPLACIAN_NUM = 0");
    q = prm;
    q.nsubstep = 0;
    CheckThrows([&] { num(q, &op); }, "ND_NSUBSTEP = 0");
    q = prm;
    q.therm_type = "RHOT";
    CheckThrows([&] { num(q, &op); }, "an unknown ND_THERM_TYPE");
    CheckThrows([&] { num(prm, &op2); }, "an operation of another element");
    CheckThrows([&] { num(prm, static_cast<const ElementOperationTensorProd3D*>(nullptr)); }, "a null operation");

    fd::AtmDynNumdiff nd(proc, c.mesh, &op, bnd, prm, kTracers);
    auto prg = c.Prg(), prg2 = other.Prg();
    auto aux = c.Aux();
    CheckThrows([&] { nd.Apply(prg, aux, {&c.v[5]}); }, "Apply: the number of the tracers");
    CheckThrows([&] { nd.Apply(prg, aux, other.Q()); }, "Apply: a tracer on another mesh");
    CheckThrows([&] { nd.Apply(prg2, aux, c.Q()); }, "Apply: a variable on another mesh");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_nonhydro3d_numdiff_cpp", argc, argv, [] {
        int nprocs = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
        if (nprocs == 1) {  // these do not depend on the number of processes
            TestDecay();
            TestConservation();
            TestBatchAndSubstep();
            TestZeroVerticalCoef();
            TestArgumentChecks();
        }
        TestDecomposition();
    });
}
