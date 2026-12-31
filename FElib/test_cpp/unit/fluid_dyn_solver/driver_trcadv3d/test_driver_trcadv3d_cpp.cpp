/*
 * @par Description
 * Unit test of the driver of the tracer advection
 * (fluid_dyn_solver::AtmDynDGMDriverTrcAdv3D,
 * FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.*), alone (only_traceradv)
 * and coupled with the dynamical core (HEVE and HEVI), without the Fortran version:
 *  - a prescribed uniform wind translates a smooth tracer, and the error converges with the
 *    horizontal resolution (at least third order with p = 3);
 *  - a uniform tracer stays uniform to rounding (the consistency with the continuity equation) with HEVE
 *    and HEVI, also with the modal filters of the density and of the tracers, with different parameters,
 *    and with that of the density only;
 *  - the tracer mass is conserved and, with the limiter, no value is negative (with a
 *    discontinuous tracer, which becomes negative without the limiter), also with the modal
 *    filters of the dynamical core and of the tracers;
 *  - the output of the mass flux does not change the results of the dynamical core (bitwise);
 *  - the decomposition does not change the results: one tile vs 2 x 2 tiles on one process and,
 *    with 4 MPI processes, over the processes; the element operations agree;
 *  - a tracer that is not advected only receives RHOQ_tp;
 *  - tracers with mass (a vapor and a liquid without a gas constant): the specific heats, the pressure and DRHOT
 *    agree with the tracers after each step, the masses of the tracers and of the air are conserved, and no
 *    value is negative with the limiter (negative fixer); with zero vapor the dynamical core is that of
 *    the dry air (to rounding);
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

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

constexpr Real kL = 4000.0;  // domain [0, kL]^3, periodic in x and y
constexpr int kNeG[3] = {4, 4, 3};
constexpr Real kT0 = 300.0;  // isothermal base state
constexpr Real kU0 = 20.0, kV0 = 10.0;
constexpr Real kDt = 0.2;

struct Layout {
    int NprcX = 1, NprcY = 1, NLocal = 1;
    int nprocs = 1, myrank = 0;
    MPI_Comm comm = MPI_COMM_SELF;
};

struct Opt {
    std::string eqs = "NONHYDRO3D_HEVE";  // "" : only the tracer advection
    bool limiter = true;
    bool dyn_filter = false, trc_filter = false;
    int nstep = 10;
    bool tracers = true;
    std::vector<fd::TracerSpec> specs = {};  // empty: kTracers
};

//! The smooth tracer at time t with the uniform wind (periodic in x and y).
Real Smooth(Real x, Real y, Real z, Real t)
{
    const Real pi = std::acos(-1.0);
    const Real sx = std::sin(pi * ((x - kU0 * t) / kL - 0.5)), sy = std::sin(pi * ((y - kV0 * t) / kL - 0.5));
    const Real dz = (z - 0.5 * kL) / kL;
    return std::exp(-2.0 * (sx * sx + sy * sy) - 8.0 * dz * dz);
}

//! The tracers: 0 smooth, 1 discontinuous (0 or 1), 2 uniform (1), 3 not advected.
constexpr int kNumTrc = 4;
const std::vector<fd::TracerSpec> kTracers = {{"SMOOTH"}, {"STEP"}, {"ONE"}, {"FIXED", false}};
constexpr Real kFixedTp = 0.01;

struct Case {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    MeshField2D coriolis;
    std::vector<MeshField3D> prg, aux, tp, q, qtp;

    Case(const Layout& lay, bool bubble, int refine = 1)
        : elem(3, 3, true),
          mesh(kNeG[0] * refine, kNeG[1] * refine, kNeG[2], 0.0, kL, 0.0, kL, 0.0, kL, true, true, false, elem, lay.NLocal, lay.NprcX,
               lay.NprcY, lay.nprocs, lay.myrank),
          coriolis("CORIOLIS", "1/s", mesh.MeshRect2D())
    {
        const auto add = [&](std::vector<MeshField3D>& f, int num, const std::string& name) {
            for (int i = 0; i < num; ++i) f.emplace_back(name + std::to_string(i), "1", mesh);
        };
        add(prg, 5, "prg");
        add(aux, 8, "aux");
        add(tp, 6, "tp");
        add(q, kNumTrc, "q");
        add(qtp, kNumTrc, "qtp");
        const auto& c = Const();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const auto v = [&](std::vector<MeshField3D>& f, int i) { return f[static_cast<size_t>(i)].Local(n).val(); };
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t p = 0; p < pos.extent(0); ++p) {
                    const Real x = pos(p, ke, 0), y = pos(p, ke, 1), z = pos(p, ke, 2);
                    const Real p0 = c.PRE00 * std::exp(-c.GRAV * z / (c.Rdry * kT0)), d0 = p0 / (c.Rdry * kT0);
                    v(aux, 0)(p, ke) = v(aux, 3)(p, ke) = p0;
                    v(aux, 1)(p, ke) = d0;
                    v(aux, 5)(p, ke) = c.Rdry;
                    v(aux, 6)(p, ke) = c.CVdry;
                    v(aux, 7)(p, ke) = c.CPdry;
                    v(prg, 1)(p, ke) = d0 * kU0;
                    v(prg, 2)(p, ke) = d0 * kV0;
                    if (bubble) {
                        v(prg, 4)(p, ke) = d0 * kT0 * std::pow(c.PRE00 / p0, c.Rdry / c.CPdry) * 0.01 *
                                           Smooth(x, y, z, 0.0);
                    }
                    v(q, 0)(p, ke) = Smooth(x, y, z, 0.0);
                    v(q, 1)(p, ke) = Smooth(x, y, z, 0.0) > 0.4 ? 1.0 : 0.0;
                    v(q, 2)(p, ke) = 1.0;
                    v(q, 3)(p, ke) = x / kL;
                    v(qtp, 3)(p, ke) = kFixedTp;
                }
            }
        }
        for (auto* l : {&prg, &aux, &tp, &q, &qtp}) {
            for (auto& f : *l) f.UpdateDevice();
        }
        coriolis.UpdateDevice();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) nh::CalcRHOTHyd(aux[2].Local(n), aux[0].Local(n));
        aux[2].UpdateHost();
    }
    fd::PrgVars Prg() { return {prg[0], prg[1], prg[2], prg[3], prg[4]}; }
    fd::AuxVars Aux() { return {aux[0], aux[1], aux[2], aux[3], aux[4], aux[5], aux[6], aux[7]}; }
    std::vector<MeshField3D*> Q()
    {
        std::vector<MeshField3D*> l;
        for (auto& f : q) l.push_back(&f);
        return l;
    }
    std::vector<const MeshField3D*> Qtp() const
    {
        std::vector<const MeshField3D*> l;
        for (auto& f : qtp) l.push_back(&f);
        return l;
    }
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
    Real Dens(int n, size_t p, size_t ke) const { return aux[1].Local(n).val()(p, ke) + prg[0].Local(n).val()(p, ke); }
    Real Q(int iq, int n, size_t p, size_t ke) const { return q[static_cast<size_t>(iq)].Local(n).val()(p, ke); }
    //! The mass of tracer iq.
    Real Mass(int iq) const
    {
        Real s = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const auto& lc = mesh.LocalMesh(n);
            s += elem.IntWeightLgl()(p) * lc.J()(p, ke) * lc.Gsqrt()(p, ke) * Dens(n, p, ke) * Q(iq, n, p, ke);
        });
        return s;
    }
    Real Min(int iq) const
    {
        Real m = 1e300;
        ForEach([&](int n, size_t p, size_t ke) { m = std::min(m, Q(iq, n, p, ke)); });
        return m;
    }
    //! max |q - ref(x, y, z)|
    template <typename F>
    Real MaxDiff(int iq, F ref) const
    {
        Real m = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            m = std::max(m, std::abs(Q(iq, n, p, ke) - ref(pos(p, ke, 0), pos(p, ke, 1), pos(p, ke, 2))));
        });
        return m;
    }
};

fd::AtmDynBndParams SlipBC()
{
    fd::AtmDynBndParams p;
    for (auto& b : p.vel_bc) b = "SLIP";
    return p;
}

template <typename Op = ElementOperationTensorProd3D>
void Run(Case& c, const Layout& lay, const Opt& opt)
{
    const Op op(c.elem);
    const ProcContext proc = ProcContext::FromComm(lay.comm);
    fd::DriverNonhydro3DParams dp;
    dp.eqs_type = opt.eqs.empty() ? "NONHYDRO3D_HEVE" : opt.eqs;
    dp.tint_type = opt.eqs == "NONHYDRO3D_HEVI" ? "IMEX_ARK324" : "ERK_SSP_4s3o";
    dp.dt = kDt;
    dp.modal_filter_flag = opt.dyn_filter;
    dp.mf_h = dp.mf_v = {2.0 / 3.0, 1.0, 16};
    dp.bnd = SlipBC();
    fd::AtmDynDGMDriverNonhydro3D dyn(proc, c.mesh, &op, dp);
    fd::DriverTrcAdv3DParams tp;
    tp.dt = kDt;
    tp.only_traceradv = opt.eqs.empty();
    tp.disable_limiter = !opt.limiter;
    tp.modal_filter_flag = opt.trc_filter;
    tp.mf_h = tp.mf_v = {2.0 / 3.0, 0.3, 12};  // differs from that of the dynamical core
    tp.dyn_modal_filter_flag = opt.dyn_filter;
    fd::AtmDynDGMDriverTrcAdv3D trc(proc, c.mesh, &op, dyn.BoundaryCond(), tp,
                                    opt.specs.empty() ? kTracers : opt.specs);

    auto prg = c.Prg();
    auto aux = c.Aux();
    dyn.SetHydrostaticState(aux);
    const fd::PhyTends phy{c.tp[0], c.tp[1], c.tp[2], c.tp[3], c.tp[4], c.tp[5]};
    for (int i = 0; i < opt.nstep; ++i) {
        if (!opt.eqs.empty()) {
            auto mflx = trc.MassFlux();
            dyn.Update(prg, aux, phy, c.coriolis, opt.tracers ? &mflx : nullptr);
        }
        if (opt.tracers) trc.Update(c.Q(), c.Qtp(), prg, aux);
    }
    for (auto& f : c.prg) f.UpdateHost();
    for (auto& f : c.q) f.UpdateHost();
    for (int i = 4; i < 8; ++i) c.aux[static_cast<size_t>(i)].UpdateHost();
}

std::string Str(const std::string& s, Real x)
{
    std::ostringstream o;
    o << s << " (" << x << ")";
    return o.str();
}

// ---------------------------------------------------------------------------

void TestTranslation()
{
    std::cout << "TestTranslation\n";
    for (const bool limiter : {true, false}) {
        const std::string s = std::string("prescribed wind, ") + (limiter ? "limiter" : "no limiter");
        Opt opt{"", limiter};
        opt.nstep = 100;
        const Real t = kDt * opt.nstep;
        Real err[2];
        for (const int i : {0, 1}) {  // 8 and 16 elements in x and y
            Case c(Layout{}, false, 2 << i);
            Run(c, Layout{}, opt);
            err[i] = c.MaxDiff(0, [&](Real x, Real y, Real z) { return Smooth(x, y, z, t); });
            const Real d1 = c.MaxDiff(2, [](Real, Real, Real) { return 1.0; });
            Check(d1 <= 1e-12, Str(s + ": the uniform tracer stays uniform", d1));
            if (i == 0) {
                const Real move = c.MaxDiff(0, [&](Real x, Real y, Real z) { return Smooth(x, y, z, 0.0); });
                Check(err[0] <= 0.02 * move && move > 0.1,
                      Str(s + ": the smooth tracer is translated, error / change", err[0] / move));
            }
        }
        Check(err[0] >= 8.0 * err[1], Str(s + ": convergence, error ratio of 8 and 16 elements", err[0] / err[1]));
    }
}

void TestConservation()
{
    std::cout << "TestConservation\n";
    for (const char* eqs : {"", "NONHYDRO3D_HEVE", "NONHYDRO3D_HEVI"}) {
        for (const int k : {0, 1, 2, 3}) {  // limiter; no limiter; limiter with the modal filters, of the density only
            const bool coupled = std::string(eqs) != "";
            if (!coupled && k == 3) continue;
            Opt opt{eqs, k != 1, k >= 2 && coupled, k == 2};
            Case c(Layout{2, 2, 4}, coupled);
            const Real m0 = c.Mass(0), m1 = c.Mass(1);
            Run(c, Layout{2, 2, 4}, opt);
            const std::string s = std::string(coupled ? eqs : "prescribed wind") +
                                  std::array<const char*, 4>{", limiter", ", no limiter", ", limiter and modal filters",
                                                             ", limiter and modal filter of the dynamics only"}[static_cast<size_t>(k)];
            const Real dm = std::max(std::abs(c.Mass(0) / m0 - 1.0), std::abs(c.Mass(1) / m1 - 1.0));
            Check(dm <= 1e-13, Str(s + ": the tracer mass is conserved, relative change", dm));
            const Real mn = std::min(c.Min(0), c.Min(1));
            // TMAR leaves the rounding error of an element whose tracer mass is 0
            Check(opt.limiter ? mn >= -1e-15 : mn < -1e-3,
                  Str(s + (opt.limiter ? ": no negative value" : ": negative values appear"), mn));
            if (coupled) {
                const Real d1 = c.MaxDiff(2, [](Real, Real, Real) { return 1.0; });
                Check(d1 <= 1e-12, Str(s + ": the uniform tracer stays uniform", d1));
            }
        }
    }
}

void TestDynUnchanged()
{
    std::cout << "TestDynUnchanged\n";
    for (const char* eqs : {"NONHYDRO3D_HEVE", "NONHYDRO3D_HEVI"}) {
        Case a(Layout{}, true), b(Layout{}, true);
        Opt opt{eqs, true, true};
        opt.nstep = 5;
        Run(a, Layout{}, opt);
        opt.tracers = false;
        Run(b, Layout{}, opt);
        bool same = true;
        a.ForEach([&](int n, size_t p, size_t ke) {
            for (size_t v = 0; v < 5; ++v) same = same && a.prg[v].Local(n).val()(p, ke) == b.prg[v].Local(n).val()(p, ke);
        });
        Check(same, std::string(eqs) + ": the dynamical core is bitwise the same with and without the tracers");
    }
}

//! Key of an element: its first node, rounded to 1 mm.
using Key = std::array<long long, 3>;
Key ElemKey(const FElib::mesh::LocalMesh3D& lc, size_t ke)
{
    const auto pos = lc.pos_en();
    return {std::llround(pos(0, ke, 0) * 1e3), std::llround(pos(0, ke, 1) * 1e3), std::llround(pos(0, ke, 2) * 1e3)};
}

//! Max |a - b| of the tracers over the elements of b (matched by position); a has one local mesh.
Real MaxTrcDiff(const Case& a, const Case& b)
{
    std::map<Key, size_t> amap;
    const auto& la = a.mesh.LocalMesh(0);
    for (size_t ke = 0; ke < static_cast<size_t>(la.Ne()); ++ke) amap[ElemKey(la, ke)] = ke;
    Real d = 0.0;
    b.ForEach([&](int n, size_t p, size_t ke) {
        const auto it = amap.find(ElemKey(b.mesh.LocalMesh(n), ke));
        if (it == amap.end()) {
            d = 1e300;
            return;
        }
        for (int iq = 0; iq < kNumTrc; ++iq) d = std::max(d, std::abs(a.Q(iq, 0, p, it->second) - b.Q(iq, n, p, ke)));
    });
    return d;
}

void TestDecomposition()
{
    std::cout << "TestDecomposition\n";
    int size = 1, rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    for (const char* eqs : {"", "NONHYDRO3D_HEVE", "NONHYDRO3D_HEVI"}) {
        const std::string s = std::string(eqs).empty() ? "prescribed wind" : eqs;
        Opt opt{eqs, true, true, true};
        opt.nstep = 5;
        Case ref(Layout{}, true), tiles(Layout{2, 2, 4}, true), gen(Layout{}, true);
        Run(ref, Layout{}, opt);
        Run(tiles, Layout{2, 2, 4}, opt);
        const Real d1 = MaxTrcDiff(ref, tiles);
        Check(d1 <= 1e-13, Str(s + ": 1 tile vs 2 x 2 tiles on one process, max difference", d1));
        Run<ElementOperationGeneral>(gen, Layout{}, opt);
        const Real d2 = MaxTrcDiff(ref, gen);
        Check(d2 <= 1e-11, Str(s + ": tensor-product vs general element operation, max difference", d2));
        if (size == 4) {
            const Layout lay{2, 2, 1, 4, rank, MPI_COMM_WORLD};
            Case dist(lay, true);
            Run(dist, lay, opt);
            Real d4 = MaxTrcDiff(ref, dist);
            MPI_Allreduce(MPI_IN_PLACE, &d4, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            Check(d4 <= 1e-13, Str(s + ": 1 tile vs 2 x 2 tiles over 4 processes, max difference", d4));
        }
    }
    if (size != 4) std::cout << "  (the comparison over 4 processes runs with mpiexec -n 4)\n";
}

void TestNotAdvected()
{
    std::cout << "TestNotAdvected\n";
    Case c(Layout{}, false);
    Opt opt{""};
    Run(c, Layout{}, opt);
    Real d = 0.0;
    c.ForEach([&](int n, size_t p, size_t ke) {
        const Real x = c.mesh.LocalMesh(n).pos_en()(p, ke, 0);
        d = std::max(d, std::abs(c.Q(3, n, p, ke) - (x / kL + kDt * opt.nstep * kFixedTp / c.Dens(n, p, ke))));
    });
    Check(d <= 1e-13, Str("a tracer that is not advected: q + t RHOQ_tp / rho", d));
}

void TestMoist()
{
    std::cout << "TestMoist\n";
    const auto& k = Const();
    // STEP is a vapor, SMOOTH a liquid; ONE and FIXED are passive
    const std::vector<fd::TracerSpec> specs = {{"SMOOTH", true, {true, 0.0, k.CL, k.CL}},
                                               {"STEP", true, {true, k.Rvap, k.CVvap, k.CPvap}},
                                               {"ONE"},
                                               {"FIXED", false}};
    for (const char* eqs : {"NONHYDRO3D_HEVE", "NONHYDRO3D_HEVI"}) {
        for (const bool limiter : {true, false}) {
            Case c(Layout{2, 2, 4}, true);
            for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
                for (const size_t iq : {0, 1}) {
                    auto v = c.q[iq].Local(n).val();
                    for (size_t i = 0; i < v.extent(0) * v.extent(1); ++i) v.data()[i] *= 0.02;
                }
            }
            for (auto& f : c.q) f.UpdateDevice();
            MeshField3D qdry("QDRY", "1", c.mesh);
            std::vector<FElib::atmosphere::TracerThermo> thermo;
            for (const auto& s : specs) thermo.push_back(s.thermo);
            const auto q = c.Q();
            FElib::atmosphere::CalcSpecificHeat(qdry, c.aux[5], c.aux[6], c.aux[7], {q.begin(), q.end()}, thermo);

            const auto air = [&] {
                Real s = 0.0;
                c.ForEach([&](int n, size_t p, size_t ke) {
                    const auto& lc = c.mesh.LocalMesh(n);
                    s += c.elem.IntWeightLgl()(p) * lc.J()(p, ke) * lc.Gsqrt()(p, ke) * c.Dens(n, p, ke);
                });
                return s;
            };
            const Real m0 = c.Mass(0), m1 = c.Mass(1), a0 = air();
            Opt opt{eqs, limiter};
            opt.specs = specs;
            Run(c, Layout{2, 2, 4}, opt);

            const std::string s = std::string(eqs) + (limiter ? ", limiter" : ", no limiter");
            const Real dm = std::max(std::abs(c.Mass(0) / m0 - 1.0), std::abs(c.Mass(1) / m1 - 1.0));
            Check(dm <= 1e-13, Str(s + ": the masses of the tracers are conserved, relative change", dm));
            const Real da = std::abs(air() / a0 - 1.0);
            Check(da <= 1e-13, Str(s + ": the mass of the air is conserved, relative change", da));
            const Real mn = std::min(c.Min(0), c.Min(1));
            Check(limiter ? mn >= 0.0 : mn < -1e-5, Str(s + ": the minimum of the tracers", mn));
            Real dr = 0.0, dp = 0.0;
            c.ForEach([&](int n, size_t p, size_t ke) {
                const auto v = [&](std::vector<MeshField3D>& f, size_t i) { return f[i].Local(n).val()(p, ke); };
                const Real ql = v(c.q, 0), qv = v(c.q, 1), qd = 1.0 - ql - qv;
                const Real r = qd * k.Rdry + qv * k.Rvap, cv = qd * k.CVdry + ql * k.CL + qv * k.CVvap;
                const Real cp = qd * k.CPdry + ql * k.CL + qv * k.CPvap;
                dr = std::max({dr, std::abs(v(c.aux, 5) / r - 1.0), std::abs(v(c.aux, 6) / cv - 1.0),
                               std::abs(v(c.aux, 7) / cp - 1.0)});
                const Real pres = k.PRE00 * std::pow(r / k.PRE00 * (v(c.aux, 2) + v(c.prg, 4)), cp / cv);
                dp = std::max(dp, std::abs(v(c.aux, 4) / pres - 1.0));
            });
            Check(dr <= 1e-13, Str(s + ": Rtot, CVtot, CPtot of the tracers, relative difference", dr));
            Check(dp <= 1e-12, Str(s + ": PRES of DRHOT and the specific heats, relative difference", dp));
        }
    }

    // zero vapor: only the rounding error of DRHOT in the fixer
    Case a(Layout{}, true), b(Layout{}, true);
    for (auto* c : {&a, &b}) {
        for (const size_t iq : {0, 1}) {
            auto v = c->q[iq].Local(0).val();
            for (size_t i = 0; i < v.extent(0) * v.extent(1); ++i) v.data()[i] = 0.0;
            c->q[iq].UpdateDevice();
        }
    }
    Opt opt{"NONHYDRO3D_HEVE"};
    opt.nstep = 5;
    Run(a, Layout{}, opt);
    opt.specs = specs;
    Run(b, Layout{}, opt);
    Real d = 0.0;
    a.ForEach([&](int n, size_t p, size_t ke) {
        for (size_t i = 0; i < 5; ++i) {
            d = std::max(d, std::abs(a.prg[i].Local(n).val()(p, ke) - b.prg[i].Local(n).val()(p, ke)));
        }
    });
    Check(d <= 1e-9, Str("zero vapor vs passive tracers: the prognostic variables, max difference", d));
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    Case c(Layout{}, false), other(Layout{}, false);
    const ElementOperationTensorProd3D op(c.elem);
    const ProcContext proc = ProcContext::FromComm(MPI_COMM_SELF);
    const fd::AtmDynBnd bnd(SlipBC(), c.mesh);
    fd::DriverTrcAdv3DParams p;
    p.dt = kDt;
    p.only_traceradv = true;
    const auto make = [&](const fd::DriverTrcAdv3DParams& q, const std::vector<fd::TracerSpec>& t) {
        fd::AtmDynDGMDriverTrcAdv3D drv(proc, c.mesh, &op, bnd, q, t);
        return drv.AdvectedTracerNum();
    };
    Check(make(p, kTracers) == 3, "the number of the advected tracers");
    auto q = p;
    q.dt = 0.0;
    CheckThrows([&] { make(q, kTracers); }, "dt = 0");
    q = p;
    q.tint_type = "IMEX_ARK324";
    CheckThrows([&] { make(q, kTracers); }, "an IMEX scheme");
    q.tint_type = "ERK_RK4";
    CheckThrows([&] { make(q, kTracers); }, "the limiter with a scheme that is not in the Shu-Osher form");
    q.disable_limiter = true;
    Check(make(q, kTracers) == 3, "ERK_RK4 without the limiter");

    auto prg = c.Prg();
    auto aux = c.Aux();
    fd::AtmDynDGMDriverTrcAdv3D drv(proc, c.mesh, &op, bnd, p, kTracers);
    CheckThrows([&] { drv.Update({&c.q[0]}, c.Qtp(), prg, aux); }, "Update: the number of the tracers");
    CheckThrows([&] { drv.Update(other.Q(), c.Qtp(), prg, aux); }, "Update: a tracer on another mesh");
    p.only_traceradv = false;
    fd::AtmDynDGMDriverTrcAdv3D drv2(proc, c.mesh, &op, bnd, p, kTracers);
    CheckThrows([&] { drv2.Update(c.Q(), c.Qtp(), prg, aux); }, "Update: without the mass flux of the dynamical core");
    fd::AtmDynDGMDriverTrcAdv3D drv0(proc, c.mesh, &op, bnd, p, {});
    drv0.MassFlux();
    drv0.Update({}, {}, prg, aux);
    Check(drv0.TracerNum() == 0, "no tracer: nothing is done");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_driver_trcadv3d_cpp", argc, argv, [] {
        int nprocs = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
        if (nprocs == 1) {  // these do not depend on the number of processes
            TestTranslation();
            TestConservation();
            TestDynUnchanged();
            TestNotAdvected();
            TestMoist();
            TestArgumentChecks();
        }
        TestDecomposition();
    });
}
