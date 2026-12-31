/*
 * @par Description
 * Unit test of the driver of the regional nonhydrostatic 3D dynamical core
 * (fluid_dyn_solver::AtmDynDGMDriverNonhydro3D,
 * FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.*),
 * without the Fortran version (the comparison with it is S4c):
 *  - a resting isothermal atmosphere in hydrostatic balance stays at rest;
 *  - a warm bubble in a closed box (SLIP walls) and in a box periodic in x and
 *    y: the integrals of Gsqrt * DDENS and Gsqrt * DRHOT are conserved over the
 *    steps, with and without the modal filter; the bubble starts to rise;
 *  - the decomposition does not change the results: one tile vs 2 x 2 tiles
 *    (4 local meshes) on one process, and, with 4 MPI processes, 2 x 2 tiles
 *    over the processes (compared at the same element positions);
 *  - the tensor-product and the general element operations give the same results;
 *  - the wiring of the variables: one forward-Euler step (ERK_1s1o) of the driver
 *    equals q + dt * tendency, with the tendency computed by the parts called
 *    directly (halo exchange, CalcPressure, AtmDynBnd, RhotHeve::CalTend into fields);
 *  - the order of the time integration (the wiring of the RK stages): with the
 *    third-order ERK_SSP_4s3o, halving dt divides the error by about 8 (the error
 *    against a run with dt / 8; the spatial error is the same in all the runs);
 *  - the modal filter is applied once at the end of the step: one step with the
 *    filter equals one step without it followed by AtmDynModalFilter::Apply and
 *    CalcPressure;
 *  - HEVI (with IMEX_ARK324 and IMEX_ARK232): the state at rest, the conservation, the
 *    decomposition and the element operations as above; the reuse of the LU factors does
 *    not change the results without topography; the difference from HEVE decreases by about
 *    8 when dt is halved (third order);
 *  - EQS_TYPE NONE on the regional and global meshes: the variables change only by the tendencies of the
 *    physical processes, for which the solution is known, and there is no mass flux for the tracers;
 *  - the argument checks.
 * The fields are filled on the host, copied to the device, advanced there and
 * copied back. No profiler backend is registered (common/scale_prof.hpp), so the
 * items of the driver are not measured.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::common::ProcContext;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
using Real = double;
using std::size_t;

namespace {

constexpr Real kL = 4000.0;  // domain [0, kL]^3
constexpr int kNeG[3] = {4, 4, 3};
constexpr Real kT0 = 300.0;  // isothermal base state

enum Prg { DDENS, MOMX, MOMY, MOMZ, THERM, kNumPrg };
enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd_ref, PRES, Rtot, CVtot, CPtot, kNumAux };
const char* kPrgName[kNumPrg] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT"};

struct Layout {
    int NprcX = 1, NprcY = 1, NLocal = 1;
    int nprocs = 1, myrank = 0;
    MPI_Comm comm = MPI_COMM_SELF;
};

struct InitOpt {
    bool bubble = true;    // warm bubble (DRHOT) at the center
    Real u0 = 0.0;         // uniform wind in x
    bool periodic = false; // periodic in x and y (else closed box)
};

fd::AtmDynBndParams SlipBC()
{
    fd::AtmDynBndParams p;
    for (int b = 0; b < fd::kDomBndNum; ++b) {
        p.vel_bc[static_cast<size_t>(b)] = "SLIP";
        p.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
    }
    return p;
}

fd::DriverNonhydro3DParams Params(bool filter)
{
    fd::DriverNonhydro3DParams p;
    p.dt = 0.2;
    p.modal_filter_flag = filter;
    p.mf_h = {2.0 / 3.0, 1.0, 16};
    p.mf_v = {2.0 / 3.0, 1.0, 16};
    p.bnd = SlipBC();
    return p;
}

//! A mesh with the fields of the dynamical core in an initial state.
struct Case {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    std::vector<MeshField3D> prg, aux, tp;
    MeshField2D coriolis;

    Case(int p, const Layout& lay, const InitOpt& opt)
        : elem(p, p, true),
          mesh(kNeG[0], kNeG[1], kNeG[2], 0.0, kL, 0.0, kL, 0.0, kL, opt.periodic, opt.periodic, false, elem,
               lay.NLocal, lay.NprcX, lay.NprcY, lay.nprocs, lay.myrank),
          coriolis("CORIOLIS", "1/s", mesh.MeshRect2D())
    {
        const char* an[kNumAux] = {"PRES_hyd", "DENS_hyd", "THERM_hyd", "PRES_hyd_ref", "PRES", "Rtot", "CVtot", "CPtot"};
        for (int i = 0; i < kNumPrg; ++i) prg.emplace_back(kPrgName[i], "1", mesh);
        for (int i = 0; i < kNumAux; ++i) aux.emplace_back(an[i], "1", mesh);
        for (int i = 0; i < 6; ++i) tp.emplace_back("tp" + std::to_string(i), "1", mesh);
        Init(opt);
    }

    fd::PrgVars Prg() { return {prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[THERM]}; }
    fd::AuxVars AuxV()
    {
        return {aux[PRES_hyd], aux[DENS_hyd], aux[THERM_hyd], aux[PRES_hyd_ref], aux[PRES], aux[Rtot], aux[CVtot],
                aux[CPtot]};
    }
    fd::PhyTends Tp() const { return {tp[0], tp[1], tp[2], tp[3], tp[4], tp[5]}; }

    void Init(const InitOpt& opt)
    {
        const auto& c = Const();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const size_t np = pos.extent(0), ne = static_cast<size_t>(lc.Ne());
            auto ph = aux[PRES_hyd].Local(n).val(), rh = aux[DENS_hyd].Local(n).val();
            auto pr = aux[PRES_hyd_ref].Local(n).val();
            auto rt = aux[Rtot].Local(n).val(), cv = aux[CVtot].Local(n).val(), cp = aux[CPtot].Local(n).val();
            auto mx = prg[MOMX].Local(n).val(), th = prg[THERM].Local(n).val();
            for (size_t ke = 0; ke < ne; ++ke) {
                for (size_t q = 0; q < np; ++q) {
                    const Real x = pos(q, ke, 0), y = pos(q, ke, 1), z = pos(q, ke, 2);
                    const Real p0 = c.PRE00 * std::exp(-c.GRAV * z / (c.Rdry * kT0));
                    const Real d0 = p0 / (c.Rdry * kT0);
                    ph(q, ke) = p0;
                    pr(q, ke) = p0;
                    rh(q, ke) = d0;
                    rt(q, ke) = c.Rdry;
                    cv(q, ke) = c.CVdry;
                    cp(q, ke) = c.CPdry;
                    mx(q, ke) = d0 * opt.u0;
                    if (opt.bubble) {
                        const Real r2 = (x - 0.5 * kL) * (x - 0.5 * kL) + (y - 0.5 * kL) * (y - 0.5 * kL) +
                                        (z - 0.35 * kL) * (z - 0.35 * kL);
                        const Real pt0 = kT0 * std::pow(c.PRE00 / p0, c.Rdry / c.CPdry);
                        th(q, ke) = d0 * pt0 * 0.01 * std::exp(-r2 / (700.0 * 700.0));  // +1 % of theta
                    }
                }
            }
            auto cor = coriolis.Local(n).val();
            for (size_t i = 0; i < cor.extent(0) * cor.extent(1); ++i) cor.data()[i] = 1.0e-4;
        }
        for (auto& f : prg) f.UpdateDevice();
        for (auto& f : aux) f.UpdateDevice();
        for (auto& f : tp) f.UpdateDevice();
        coriolis.UpdateDevice();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            nh::CalcRHOTHyd(aux[THERM_hyd].Local(n), aux[PRES_hyd].Local(n));
        }
        aux[THERM_hyd].UpdateHost();
    }

    //! sum over the interior of w * J * Gsqrt * f (this process).
    Real Integral(const MeshField3D& f) const
    {
        const auto w = elem.IntWeightLgl();
        Real s = 0.0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto J = lc.J();
            const auto g = lc.Gsqrt();
            const auto v = f.Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t q = 0; q < v.extent(0); ++q) s += w(q) * J(q, ke) * g(q, ke) * v(q, ke);
            }
        }
        return s;
    }

    void ToHost()
    {
        for (auto& f : prg) f.UpdateHost();
        aux[PRES].UpdateHost();
    }
};

//! Runs nstep steps of the driver on c.
template <typename Op>
void Run(Case& c, const ProcContext& proc, const fd::DriverNonhydro3DParams& params, int nstep)
{
    const Op op(c.elem);
    fd::AtmDynDGMDriverNonhydro3D drv(proc, c.mesh, &op, params);
    auto aux = c.AuxV();
    drv.SetHydrostaticState(aux);
    auto prg = c.Prg();
    const auto tp = c.Tp();
    for (int i = 0; i < nstep; ++i) drv.Update(prg, aux, tp, c.coriolis);
    c.ToHost();
}

Real MaxAbs(const Case& c, int v)
{
    Real m = 0.0;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto x = c.prg[static_cast<size_t>(v)].Local(n).val();
        const size_t ne = static_cast<size_t>(c.mesh.LocalMesh(n).Ne());
        for (size_t i = 0; i < x.extent(0) * ne; ++i) m = std::max(m, std::abs(x.data()[i]));
    }
    return m;
}

std::string Str(Real x)
{
    std::ostringstream s;
    s << x;
    return s.str();
}

// ---------------------------------------------------------------------------

void TestRestState()
{
    std::cout << "TestRestState\n";
    Case c(3, Layout{2, 2, 4}, InitOpt{false, 0.0, false});
    Run<ElementOperationTensorProd3D>(c, ProcContext::FromComm(MPI_COMM_SELF), Params(false), 10);
    const Real tol[kNumPrg] = {1e-12, 1e-9, 1e-9, 1e-9, 1e-9};
    for (int v = 0; v < kNumPrg; ++v) {
        const Real m = MaxAbs(c, v);
        Check(m <= tol[v], std::string("rest state: max|") + kPrgName[v] + "| after 10 steps = " + Str(m));
    }
}

void CheckConservation(const std::string& name, const InitOpt& opt, const fd::DriverNonhydro3DParams& params)
{
    Case c(3, Layout{2, 2, 4}, opt);
    const Real mass = c.Integral(c.aux[DENS_hyd]);
    const Real d0 = c.Integral(c.prg[DDENS]), t0 = c.Integral(c.prg[THERM]);
    Run<ElementOperationTensorProd3D>(c, ProcContext::FromComm(MPI_COMM_SELF), params, 10);
    const Real dd = std::abs(c.Integral(c.prg[DDENS]) - d0) / mass;
    const Real tscale = c.Integral(c.aux[THERM_hyd]);
    const Real dt = std::abs(c.Integral(c.prg[THERM]) - t0) / tscale;
    Check(dd <= 1e-13, name + ": mass (Gsqrt DDENS) conserved, relative change " + Str(dd));
    Check(dt <= 1e-13, name + ": Gsqrt DRHOT conserved, relative change " + Str(dt));
    if (opt.bubble && opt.u0 == 0.0) {
        Check(MaxAbs(c, MOMZ) > 1e-6, name + ": the bubble sets the air in motion (max|MOMZ| = " +
                                          Str(MaxAbs(c, MOMZ)) + ")");
    }
}

void TestConservation()
{
    std::cout << "TestConservation\n";
    CheckConservation("closed box", InitOpt{true, 0.0, false}, Params(false));
    CheckConservation("closed box, modal filter", InitOpt{true, 0.0, false}, Params(true));
    CheckConservation("periodic in x and y, u0 = 10 m/s", InitOpt{true, 10.0, true}, Params(false));
    CheckConservation("periodic in x and y, u0 = 10 m/s, modal filter", InitOpt{true, 10.0, true}, Params(true));
}

void TestBubbleRises()
{
    std::cout << "TestBubbleRises\n";
    Case c(3, Layout{1, 1, 1}, InitOpt{true, 0.0, false});
    Run<ElementOperationTensorProd3D>(c, ProcContext::FromComm(MPI_COMM_SELF), Params(false), 10);
    // MOMZ at the node nearest to the center of the bubble
    const auto& lc = c.mesh.LocalMesh(0);
    const auto pos = lc.pos_en();
    const auto w = c.prg[MOMZ].Local(0).val();
    Real best = 1e300, wc = 0.0;
    for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
        for (size_t q = 0; q < pos.extent(0); ++q) {
            const Real d = std::hypot(pos(q, ke, 0) - 0.5 * kL, pos(q, ke, 1) - 0.5 * kL, pos(q, ke, 2) - 0.35 * kL);
            if (d < best) {
                best = d;
                wc = w(q, ke);
            }
        }
    }
    Check(wc > 0.0, "the warm bubble rises: MOMZ at its center = " + Str(wc) + " > 0");
}

//! Key of an element: its first node, rounded to 1 mm.
using Key = std::array<long long, 3>;
Key ElemKey(const FElib::mesh::LocalMesh3D& lc, size_t ke)
{
    const auto pos = lc.pos_en();
    return {std::llround(pos(0, ke, 0) * 1e3), std::llround(pos(0, ke, 1) * 1e3), std::llround(pos(0, ke, 2) * 1e3)};
}

//! Max |a - b| / max|a| over the elements of b (matched by position) for each variable.
Real MaxRelDiff(const Case& a, const Case& b)
{
    std::map<Key, std::pair<int, size_t>> amap;
    for (int n = 0; n < a.mesh.LocalMeshNum(); ++n) {
        const auto& lc = a.mesh.LocalMesh(n);
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) amap[ElemKey(lc, ke)] = {n, ke};
    }
    Real worst = 0.0;
    size_t matched = 0;
    for (int v = 0; v < kNumPrg; ++v) {
        const Real scale = std::max(MaxAbs(a, v), 1e-300);
        for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
            const auto& lc = b.mesh.LocalMesh(n);
            const auto xb = b.prg[static_cast<size_t>(v)].Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                const auto it = amap.find(ElemKey(lc, ke));
                if (it == amap.end()) return 1e300;  // no matching element
                ++matched;
                const auto xa = a.prg[static_cast<size_t>(v)].Local(it->second.first).val();
                for (size_t q = 0; q < xb.extent(0); ++q) {
                    worst = std::max(worst, std::abs(xb(q, ke) - xa(q, it->second.second)) / scale);
                }
            }
        }
    }
    return matched > 0 ? worst : 1e300;
}

void TestDecomposition()
{
    std::cout << "TestDecomposition\n";
    const InitOpt opt{true, 10.0, true};
    const auto params = Params(true);
    Case ref(3, Layout{1, 1, 1}, opt);
    Run<ElementOperationTensorProd3D>(ref, ProcContext::FromComm(MPI_COMM_SELF), params, 5);

    Case tiles(3, Layout{2, 2, 4}, opt);
    Run<ElementOperationTensorProd3D>(tiles, ProcContext::FromComm(MPI_COMM_SELF), params, 5);
    const Real d1 = MaxRelDiff(ref, tiles);
    Check(d1 <= 1e-13, "1 tile vs 2 x 2 tiles on one process: max relative difference " + Str(d1));

    int size = 1, rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (size == 4) {
        Case dist(3, Layout{2, 2, 1, 4, rank, MPI_COMM_WORLD}, opt);
        Run<ElementOperationTensorProd3D>(dist, ProcContext::FromComm(MPI_COMM_WORLD), params, 5);
        Real d4 = MaxRelDiff(ref, dist);
        MPI_Allreduce(MPI_IN_PLACE, &d4, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        Check(d4 <= 1e-13, "1 tile vs 2 x 2 tiles over 4 processes: max relative difference " + Str(d4));
    } else {
        std::cout << "  (the comparison over 4 processes runs with mpiexec -n 4)\n";
    }
}

void TestOperations()
{
    std::cout << "TestOperations\n";
    const InitOpt opt{true, 10.0, true};
    Case a(3, Layout{2, 2, 4}, opt), b(3, Layout{2, 2, 4}, opt);
    Run<ElementOperationTensorProd3D>(a, ProcContext::FromComm(MPI_COMM_SELF), Params(true), 5);
    Run<ElementOperationGeneral>(b, ProcContext::FromComm(MPI_COMM_SELF), Params(true), 5);
    const Real d = MaxRelDiff(a, b);
    Check(d <= 1e-12, "tensor-product vs general element operation (with the filter): max relative difference " +
                          Str(d));
}

void TestEulerStep()
{
    std::cout << "TestEulerStep\n";
    const InitOpt opt{true, 10.0, false};  // closed box: the boundary conditions act
    const auto proc = ProcContext::FromComm(MPI_COMM_SELF);
    auto params = Params(false);
    params.tint_type = "ERK_1s1o";
    Case a(3, Layout{2, 2, 4}, opt), b(3, Layout{2, 2, 4}, opt);
    Run<ElementOperationTensorProd3D>(a, proc, params, 1);

    // b: q + dt * tendency, with the parts called directly
    const ElementOperationTensorProd3D op(b.elem);
    FElib::data::MeshFieldCommCubeDom3D comm_prg(MPI_COMM_SELF, 3, 1, 0, b.mesh), comm1(MPI_COMM_SELF, 1, 0, 0, b.mesh),
        comm_hyd(MPI_COMM_SELF, 4, 0, 0, b.mesh);
    comm_hyd.Put({&b.aux[PRES_hyd], &b.aux[DENS_hyd], &b.aux[THERM_hyd], &b.aux[PRES_hyd_ref]}, 0);
    comm_hyd.Exchange();
    comm_hyd.Get({&b.aux[PRES_hyd], &b.aux[DENS_hyd], &b.aux[THERM_hyd], &b.aux[PRES_hyd_ref]}, 0);
    comm_prg.Put({&b.prg[DDENS], &b.prg[THERM], &b.prg[MOMZ], &b.prg[MOMX], &b.prg[MOMY]}, 0);
    comm_prg.Exchange();
    comm_prg.Get({&b.prg[DDENS], &b.prg[THERM], &b.prg[MOMZ], &b.prg[MOMX], &b.prg[MOMY]}, 0);
    MeshField3D dpres("DPRES", "Pa", b.mesh), zero("zero", "1", b.mesh);  // flat: DPhydDx = DPhydDy = 0
    nh::CalcPressure(b.aux[PRES], dpres, b.prg[DDENS], b.prg[MOMX], b.prg[MOMY], b.prg[MOMZ], b.prg[THERM],
                     b.aux[PRES_hyd], b.aux[DENS_hyd], b.aux[THERM_hyd], b.aux[Rtot], b.aux[CVtot], b.aux[CPtot], false);
    comm1.Put({&dpres}, 0);
    comm1.Exchange();
    comm1.Get({&dpres}, 0);
    const fd::AtmDynBnd bnd(params.bnd, b.mesh);
    nh::RhotHeve heve(b.mesh);
    std::vector<MeshField3D> dt;  // DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
    for (int i = 0; i < 5; ++i) dt.emplace_back("dt" + std::to_string(i), "1", b.mesh);
    for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
        bnd.ApplyBCPrgVars(n, b.prg[MOMX].Local(n), b.prg[MOMY].Local(n), b.prg[MOMZ].Local(n));
        const nh::TendViews dt_views{dt[0].Local(n).DeviceVal(), dt[1].Local(n).DeviceVal(),
                                     dt[2].Local(n).DeviceVal(), dt[3].Local(n).DeviceVal(),
                                     dt[4].Local(n).DeviceVal()};
        const nh::TendInput input{
            {b.prg[DDENS].Local(n), b.prg[MOMX].Local(n), b.prg[MOMY].Local(n), b.prg[MOMZ].Local(n),
             b.prg[THERM].Local(n)},
            {b.aux[DENS_hyd].Local(n), b.aux[PRES_hyd].Local(n), b.aux[THERM_hyd].Local(n)},
            dpres.Local(n),
            zero.Local(n), zero.Local(n),  // DPhydDx, DPhydDy
            b.aux[Rtot].Local(n), b.aux[CPtot].Local(n),
            b.coriolis.Local(n),
            {b.tp[0].Local(n), b.tp[1].Local(n), b.tp[2].Local(n), b.tp[3].Local(n), b.tp[4].Local(n),
             b.tp[5].Local(n)}};
        heve.CalTend(dt_views, input, op);
    }
    for (auto& f : dt) f.UpdateHost();
    b.ToHost();
    const int tend_of[kNumPrg] = {0, 1, 2, 3, 4};  // DDENS<-DENS_dt, MOMX<-MOMX_dt, ..., DRHOT<-RHOT_dt
    for (int v = 0; v < kNumPrg; ++v) {
        for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
            auto q = b.prg[static_cast<size_t>(v)].Local(n).val();
            const auto t = dt[static_cast<size_t>(tend_of[v])].Local(n).val();
            for (size_t i = 0; i < q.extent(0) * static_cast<size_t>(b.mesh.LocalMesh(n).Ne()); ++i) {
                q.data()[i] += params.dt * t.data()[i];
            }
        }
    }
    const Real d = MaxRelDiff(b, a);
    Check(d <= 1e-14, "one ERK_1s1o step == q + dt * tendency of the parts called directly (max relative difference " +
                          Str(d) + ")");
}

void TestTimeOrder()
{
    std::cout << "TestTimeOrder\n";
    const InitOpt opt{true, 10.0, true};
    const Real T = 1.6;
    auto run = [&](Real dt) {
        auto c = std::make_unique<Case>(3, Layout{2, 2, 4}, opt);
        auto p = Params(false);
        p.dt = dt;
        Run<ElementOperationTensorProd3D>(*c, ProcContext::FromComm(MPI_COMM_SELF), p,
                                          static_cast<int>(std::lround(T / dt)));
        return c;
    };
    const auto ref = run(0.05);
    const auto c1 = run(0.4), c2 = run(0.2);
    const Real e1 = MaxRelDiff(*ref, *c1), e2 = MaxRelDiff(*ref, *c2);
    const Real ratio = e1 / e2;
    Check(ratio > 6.0 && ratio < 11.0, "ERK_SSP_4s3o: error(dt=0.4) / error(dt=0.2) = " + Str(ratio) +
                                           " (third order: about 8; errors " + Str(e1) + ", " + Str(e2) + ")");
}

void TestFilterAtEndOfStep()
{
    std::cout << "TestFilterAtEndOfStep\n";
    const InitOpt opt{true, 10.0, true};
    const auto proc = ProcContext::FromComm(MPI_COMM_SELF);
    Case a(3, Layout{2, 2, 4}, opt), b(3, Layout{2, 2, 4}, opt);
    const ElementOperationTensorProd3D op(a.elem);

    // a: one step with the filter
    fd::AtmDynDGMDriverNonhydro3D da(proc, a.mesh, &op, Params(true));
    {
        auto aux = a.AuxV();
        auto prg = a.Prg();
        da.SetHydrostaticState(aux);
        da.Update(prg, aux, a.Tp(), a.coriolis);
    }
    // b: one step without it, then the filter and the pressure
    const auto pb = Params(true);
    fd::AtmDynDGMDriverNonhydro3D db(proc, b.mesh, &op, Params(false));
    {
        auto aux = b.AuxV();
        auto prg = b.Prg();
        db.SetHydrostaticState(aux);
        db.Update(prg, aux, b.Tp(), b.coriolis);
        const FElib::element::ModalFilter3DTensorProd filter(b.elem, pb.mf_h, pb.mf_v);
        fd::AtmDynModalFilter apply;
        MeshField3D dpres("DPRES", "Pa", b.mesh);
        for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
            apply.Apply(b.prg[DDENS].Local(n), b.prg[MOMX].Local(n), b.prg[MOMY].Local(n), b.prg[MOMZ].Local(n),
                        b.prg[THERM].Local(n), filter, true);
        }
        nh::CalcPressure(b.aux[PRES], dpres, b.prg[DDENS], b.prg[MOMX], b.prg[MOMY], b.prg[MOMZ], b.prg[THERM],
                         b.aux[PRES_hyd], b.aux[DENS_hyd], b.aux[THERM_hyd], b.aux[Rtot], b.aux[CVtot], b.aux[CPtot],
                         false);
    }
    a.ToHost();
    b.ToHost();
    const Real d = MaxRelDiff(a, b);
    Check(d == 0.0, "one step with the filter == one step without it + filter + pressure (max relative difference " +
                        Str(d) + ")");
    Real dp = 0.0;
    for (int n = 0; n < a.mesh.LocalMeshNum(); ++n) {
        const auto pa = a.aux[PRES].Local(n).val(), pbv = b.aux[PRES].Local(n).val();
        for (size_t i = 0; i < pa.extent(0) * static_cast<size_t>(a.mesh.LocalMesh(n).Ne()); ++i) {
            dp = std::max(dp, std::abs(pa.data()[i] - pbv.data()[i]));
        }
    }
    Check(dp == 0.0, "PRES of the new state is that of the filtered variables (max difference " + Str(dp) + " Pa)");

    // and the filter changes the state
    Case c(3, Layout{2, 2, 4}, opt);
    fd::AtmDynDGMDriverNonhydro3D dc(proc, c.mesh, &op, Params(false));
    {
        auto aux = c.AuxV();
        auto prg = c.Prg();
        dc.SetHydrostaticState(aux);
        dc.Update(prg, aux, c.Tp(), c.coriolis);
    }
    c.ToHost();
    Check(MaxRelDiff(a, c) > 0.0, "the filter changes the state (max relative difference " + Str(MaxRelDiff(a, c)) +
                                      ")");
}

fd::DriverNonhydro3DParams HeviParams(bool filter, const std::string& tint = "IMEX_ARK324")
{
    auto p = Params(filter);
    p.eqs_type = "NONHYDRO3D_HEVI";
    p.tint_type = tint;
    return p;
}

void TestHevi()
{
    std::cout << "TestHevi\n";
    const auto self = ProcContext::FromComm(MPI_COMM_SELF);
    {
        Case c(3, Layout{2, 2, 4}, InitOpt{false, 0.0, false});
        Run<ElementOperationTensorProd3D>(c, self, HeviParams(false), 10);
        const Real tol[kNumPrg] = {1e-12, 1e-9, 1e-9, 1e-9, 1e-9};
        for (int v = 0; v < kNumPrg; ++v) {
            const Real m = MaxAbs(c, v);
            Check(m <= tol[v], std::string("HEVI, rest state: max|") + kPrgName[v] + "| after 10 steps = " + Str(m));
        }
    }
    for (const char* tint : {"IMEX_ARK324", "IMEX_ARK232"}) {
        const std::string name = std::string("HEVI, ") + tint;
        CheckConservation(name + ", closed box", InitOpt{true, 0.0, false}, HeviParams(false, tint));
        CheckConservation(name + ", periodic, u0 = 10 m/s, modal filter", InitOpt{true, 10.0, true},
                          HeviParams(true, tint));
    }

    const InitOpt opt{true, 10.0, true};
    const auto params = HeviParams(true);
    Case ref(3, Layout{1, 1, 1}, opt), tiles(3, Layout{2, 2, 4}, opt), gen(3, Layout{2, 2, 4}, opt),
        noreuse(3, Layout{2, 2, 4}, opt);
    Run<ElementOperationTensorProd3D>(ref, self, params, 5);
    Run<ElementOperationTensorProd3D>(tiles, self, params, 5);
    Run<ElementOperationGeneral>(gen, self, params, 5);
    auto pn = params;
    pn.vi_reuse_lu = false;
    Run<ElementOperationTensorProd3D>(noreuse, self, pn, 5);
    const Real d1 = MaxRelDiff(ref, tiles), d2 = MaxRelDiff(tiles, gen), d3 = MaxRelDiff(tiles, noreuse);
    Check(d1 <= 1e-12, "HEVI, 1 tile vs 2 x 2 tiles on one process: max relative difference " + Str(d1));
    Check(d2 <= 1e-12, "HEVI, tensor-product vs general element operation: max relative difference " + Str(d2));
    Check(d3 <= 1e-12, "HEVI, the LU factors reused vs computed at each stage: max relative difference " + Str(d3));

    int size = 1, rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (size == 4) {
        Case dist(3, Layout{2, 2, 1, 4, rank, MPI_COMM_WORLD}, opt);
        Run<ElementOperationTensorProd3D>(dist, ProcContext::FromComm(MPI_COMM_WORLD), params, 5);
        Real d4 = MaxRelDiff(ref, dist);
        MPI_Allreduce(MPI_IN_PLACE, &d4, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        Check(d4 <= 1e-12, "HEVI, 1 tile vs 2 x 2 tiles over 4 processes: max relative difference " + Str(d4));
    }

    // Against HEVE with a small dt: the two schemes have the same spatial discretization.
    const Real T = 1.6;
    auto run = [&](bool hevi, Real dt) {
        auto c = std::make_unique<Case>(3, Layout{2, 2, 4}, opt);
        auto p = hevi ? HeviParams(false) : Params(false);
        p.dt = dt;
        Run<ElementOperationTensorProd3D>(*c, self, p, static_cast<int>(std::lround(T / dt)));
        return c;
    };
    const auto heve = run(false, 0.05);
    const Real e1 = MaxRelDiff(*heve, *run(true, 0.4)), e2 = MaxRelDiff(*heve, *run(true, 0.2)),
               e3 = MaxRelDiff(*heve, *run(true, 0.1));
    Check(e1 / e2 > 6.0 && e2 / e3 > 6.0 && e3 < 1e-3,
          "HEVI (IMEX_ARK324) approaches HEVE: relative differences " + Str(e1) + ", " + Str(e2) + ", " + Str(e3) +
              " with dt = 0.4, 0.2, 0.1");
}

//! Two steps with NONE from a uniform state with a wind, which is not a solution of the dynamics near the walls.
template <typename Mesh>
void CheckNone(const std::string& name, const Mesh& mesh, const HexahedralElement& elem)
{
    const auto& c = Const();
    const auto make = [&](int num, Real v) {
        std::vector<MeshField3D> f;
        for (int i = 0; i < num; ++i) {
            f.emplace_back("f" + std::to_string(i), "1", mesh);
            for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
                const auto x = f.back().Local(n).val();
                for (size_t k = 0; k < x.extent(0) * x.extent(1); ++k) x.data()[k] = v;
            }
        }
        return f;
    };
    auto prg = make(kNumPrg, 3.0), aux = make(kNumAux, 9.0e4), tp = make(6, 0.0), mflx = make(5, 0.0);
    std::vector<MeshField3D> alph;
    for (int i = 0; i < 2; ++i) alph.emplace_back("alph", "1", mesh, FElib::data::LocalMeshFieldType::kNodesFaceVal);
    const Real val[kNumAux] = {9.0e4, 1.0, 0.0, 9.0e4, 0.0, c.Rdry, c.CVdry, c.CPdry};
    // the tendencies of DENS, MOMX, MOMY, MOMZ, RHOT and the heating at the node i
    const auto tend = [](size_t v, size_t i) {
        const Real scale[6] = {1e-3, 0.2, -0.1, 0.05, 0.0, 100.0};
        return scale[v] * std::sin(0.37 * static_cast<Real>(i) + static_cast<Real>(v));
    };
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const size_t len = static_cast<size_t>(elem.Np()) * static_cast<size_t>(mesh.LocalMesh(n).Ne());
        for (size_t v = 0; v < kNumAux; ++v) {
            for (size_t i = 0; i < len; ++i) aux[v].Local(n).val().data()[i] = val[v];
        }
        for (size_t v = 0; v < 6; ++v) {
            for (size_t i = 0; i < len; ++i) tp[v].Local(n).val().data()[i] = tend(v, i);
        }
    }
    for (auto* fs : {&prg, &aux, &tp}) {
        for (auto& f : *fs) f.UpdateDevice();
    }
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) nh::CalcRHOTHyd(aux[THERM_hyd].Local(n), aux[PRES_hyd].Local(n));
    const MeshField2D coriolis("CORIOLIS", "1/s", mesh.Mesh2D());

    auto params = Params(false);
    params.eqs_type = "NONE";
    const ElementOperationTensorProd3D op(elem);
    fd::AtmDynDGMDriverNonhydro3D drv(ProcContext::FromComm(MPI_COMM_SELF), mesh, &op, params);
    fd::PrgVars p{prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[THERM]};
    fd::AuxVars a{aux[PRES_hyd], aux[DENS_hyd], aux[THERM_hyd], aux[PRES_hyd_ref], aux[PRES], aux[Rtot],
                  aux[CVtot], aux[CPtot]};
    fd::TracerMassFlux trc{mflx[0], mflx[1], mflx[2], mflx[3], mflx[4], alph[0], alph[1]};
    drv.SetHydrostaticState(a);
    for (int i = 0; i < 2; ++i) drv.Update(p, a, {tp[0], tp[1], tp[2], tp[3], tp[4], tp[5]}, coriolis, &trc);

    for (auto* fs : {&prg, &aux, &mflx}) {
        for (auto& f : *fs) f.UpdateHost();
    }
    for (auto& f : alph) f.UpdateHost();
    const Real t = 2.0 * params.dt;
    const Real rhot0 = c.PRE00 / c.Rdry * std::pow(9.0e4 / c.PRE00, c.CVdry / c.CPdry);
    Real err = 0.0, err_p = 0.0, err_trc = 0.0, mass = 0.0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto at = [n](const MeshField3D& f, size_t i) { return f.Local(n).val().data()[i]; };
        for (size_t i = 0; i < static_cast<size_t>(elem.Np()) * static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++i) {
            for (size_t v = 0; v < 4; ++v) err = std::max(err, std::abs(at(prg[v], i) - (3.0 + t * tend(v, i))));
            // the heating at a constant volume: d PRES / dt = R / CV RHOH
            const Real pres0 = c.PRE00 * std::pow(c.Rdry * (rhot0 + 3.0) / c.PRE00, c.CPdry / c.CVdry);
            err_p = std::max(err_p, std::abs(at(aux[PRES], i) - pres0 - t * c.Rdry / c.CVdry * tend(5, i)) / pres0);
            err_trc = std::max({err_trc, std::abs(at(mflx[0], i) - at(prg[DDENS], i)),
                                std::abs(at(mflx[1], i) - (3.0 + 0.5 * t * tend(0, i)))});
            for (size_t v = 2; v < 5; ++v) mass = std::max(mass, std::abs(at(mflx[v], i)));
        }
        for (const auto& f : alph) {
            const auto x = f.Local(n).face_val();
            for (size_t i = 0; i < x.extent(0) * x.extent(1); ++i) mass = std::max(mass, std::abs(x.data()[i]));
        }
    }
    Check(err <= 1e-13, name + ": DDENS and the momentum: max error " + Str(err));
    Check(err_p <= 1e-13, name + ": the pressure after the heating: max relative error " + Str(err_p));
    Check(err_trc <= 1e-13, name + ": DDENS after and before the step for the tracers: max error " + Str(err_trc));
    Check(mass == 0.0, name + ": no mass flux for the tracers");
}

void TestNone()
{
    std::cout << "TestNone\n";
    const HexahedralElement elem(3, 3, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, kL, 0.0, kL, 0.0, kL, false, false, false, elem, 1, 1, 1, 1, 0);
    CheckNone("NONE, regional", mesh, elem);
    const FElib::mesh::MeshCubedSphereDom3D gmesh(2, 2, 2, 1.0e6, 0.0, kL, elem, 6, 1, 0);
    CheckNone("NONE, global", gmesh, elem);
    auto params = Params(false);
    params.eqs_type = "NONE";
    params.tint_type = "IMEX_ARK324";
    const ElementOperationTensorProd3D op(elem);
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(ProcContext::FromComm(MPI_COMM_SELF), mesh, &op, params); },
                "NONE with an IMEX scheme");
}

void TestArgs()
{
    std::cout << "TestArgs\n";
    const auto proc = ProcContext::FromComm(MPI_COMM_SELF);
    Case c(2, Layout{1, 1, 1}, InitOpt{false, 0.0, false});
    const ElementOperationTensorProd3D op(c.elem);
    const HexahedralElement elem3(3, 3, true);
    const ElementOperationTensorProd3D op3(elem3);

    auto with = [&](auto modify) {
        auto p = Params(false);
        modify(p);
        return p;
    };
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, with([](auto& p) { p.eqs_type = "NONHYDRO3D_ETOT_HEVI"; })); },
                "EQS_TYPE NONHYDRO3D_ETOT_HEVI (not supported)");
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, with([](auto& p) { p.eqs_type = "NONHYDRO3D_HEVI"; })); },
                "HEVI with an explicit scheme");
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, with([](auto& p) { p.dt = 0.0; })); },
                "dt = 0");
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, with([](auto& p) { p.tint_type = "IMEX_ARK324"; })); },
                "HEVE with an IMEX scheme");
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, with([](auto& p) { p.tint_type = "NO_SUCH_RK"; })); },
                "an unknown RK scheme");
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, with([](auto& p) { p.bnd.vel_bc[0] = "BAD"; })); },
                "an unknown boundary condition");
    CheckThrows([&] {
        fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, static_cast<const ElementOperationTensorProd3D*>(nullptr),
                                        Params(false));
    }, "a null element operation");
    CheckThrows([&] { fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op3, Params(false)); },
                "an element operation for another element");
    CheckThrows([&] {
        ProcContext bad = proc;
        bad.nprocs = 2;
        fd::AtmDynDGMDriverNonhydro3D d(bad, c.mesh, &op, Params(false));
    }, "a process context that does not match the mesh");

    fd::AtmDynDGMDriverNonhydro3D d(proc, c.mesh, &op, Params(false));
    auto prg = c.Prg();
    auto aux = c.AuxV();
    bool logic = false;
    try {
        d.Update(prg, aux, c.Tp(), c.coriolis);
    } catch (const std::logic_error&) {
        logic = true;
    }
    Check(logic, "Update before SetHydrostaticState throws std::logic_error");

    d.SetHydrostaticState(aux);
    Case other(2, Layout{1, 1, 1}, InitOpt{false, 0.0, false});
    CheckThrows([&] {
        fd::PrgVars p{other.prg[DDENS], c.prg[MOMX], c.prg[MOMY], c.prg[MOMZ], c.prg[THERM]};
        d.Update(p, aux, c.Tp(), c.coriolis);
    }, "a prognostic field on another mesh");
    CheckThrows([&] { d.Update(prg, aux, c.Tp(), other.coriolis); }, "CORIOLIS on another mesh");
    Check(d.Nstage() == 4 && d.Dt() == 0.2, "ERK_SSP_4s3o: 4 stages, dt = 0.2");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_driver_nonhydro3d_cpp", argc, argv, [] {
        int nprocs = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
        if (nprocs == 1) {  // these do not depend on the number of processes
            TestRestState();
            TestConservation();
            TestBubbleRises();
            TestOperations();
            TestEulerStep();
            TestTimeOrder();
            TestFilterAtEndOfStep();
            TestHevi();
            TestNone();
            TestArgs();
        }
        TestDecomposition();
    });
}
