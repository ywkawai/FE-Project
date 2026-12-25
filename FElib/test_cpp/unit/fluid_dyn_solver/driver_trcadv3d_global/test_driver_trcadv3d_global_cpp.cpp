/*
 * @par Description
 * Unit test of the driver of the tracer advection on the cubed sphere
 * (fluid_dyn_solver::AtmDynDGMDriverTrcAdv3D on MeshCubedSphereDom3D), alone (only_traceradv)
 * and coupled with the global dynamical core (HEVE and HEVI), without the Fortran version:
 *  - a prescribed solid-body rotation whose axis is tilted, across the edges of all the
 *    panels, carries a smooth tracer, and the error converges with the resolution;
 *  - over a topography, the tracer mass is conserved and, with the limiter, no value is negative
 *    (with a discontinuous tracer, which becomes negative without the limiter);
 *  - a uniform tracer stays uniform with the dynamical core: to rounding with HEVE without a
 *    topography, and otherwise approximately, because the stabilization terms of the density and
 *    the tracers differ in the vertical direction, as in Fortran (HEVI: the sound speed is not
 *    included in that of the tracers; topography: it is not multiplied by the metrics there);
 *  - the division into tiles and processes does not change the results;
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
#include <utility>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::common::ProcContext;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubedSphereDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr Real kZTop = 6000.0;
constexpr Real kT0 = 300.0;  // isothermal base state
constexpr Real kU0 = 40.0;   // speed of the rotation at its equator [m/s]
constexpr Real kTilt = 0.7;  // angle between the axes of the rotation and of the sphere [rad]

const std::vector<fd::TracerSpec> kTracers = {{"SMOOTH"}, {"STEP"}, {"ONE"}};
constexpr int kNumTrc = 3;

std::string Str(const std::string& s, Real x)
{
    std::ostringstream o;
    o << s << " (" << x << ")";
    return o.str();
}

struct Setup {
    int p = 3, NeG = 3, NeGZ = 2, nlocal = 6;
    bool topo = false;
};

struct Opt {
    std::string scheme;  //< "": only the tracer advection, "HEVE", "HEVI"
    Real dt;
    int nstep;
    bool limiter = true;
};

//! The smooth tracer at the time t: a bump rotating around the axis (-sin(kTilt), 0, cos(kTilt)).
Real Smooth(Real lon, Real lat, Real z, Real t)
{
    const Real x[3] = {std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon), std::sin(lat)};
    const Real a[3] = {-std::sin(kTilt), 0.0, std::cos(kTilt)};
    // rotates x backward by the angle th
    const Real th = -kU0 * t / Const().RADIUS, c = std::cos(th), s = std::sin(th);
    const Real ax = a[0] * x[0] + a[1] * x[1] + a[2] * x[2];
    const Real cr[3] = {a[1] * x[2] - a[2] * x[1], a[2] * x[0] - a[0] * x[2], a[0] * x[1] - a[1] * x[0]};
    Real y[3];
    for (int i = 0; i < 3; ++i) y[i] = c * x[i] + s * cr[i] + (1.0 - c) * ax * a[i];
    // the center is near a corner of the panels
    const Real cc = (y[0] + y[1] + y[2]) / std::sqrt(3.0);
    return std::exp(3.0 * (cc - 1.0)) * (1.0 + 0.3 * std::sin(std::acos(-1.0) * z / kZTop));
}

struct Case {
    HexahedralElement elem;
    MeshCubedSphereDom3D mesh;
    ElementOperationTensorProd3D op;
    MeshField2D coriolis;
    std::vector<MeshField3D> prg, aux, tp, q, qtp;
    MPI_Comm comm;

    Case(const Setup& s, const ProcContext& proc)
        : elem(s.p, s.p, true),
          mesh(s.NeG, s.NeG, s.NeGZ, Const().RADIUS, 0.0, kZTop, elem, s.nlocal, proc.nprocs, proc.myrank),
          op(elem),
          coriolis("CORIOLIS", "1/s", mesh.Mesh2D()),
          comm(proc.comm)
    {
        const auto add = [&](std::vector<MeshField3D>& f, int num, const std::string& name) {
            for (int i = 0; i < num; ++i) f.emplace_back(name + std::to_string(i), "1", mesh);
        };
        add(prg, 5, "prg");
        add(aux, 8, "aux");
        add(tp, 6, "tp");
        add(q, kNumTrc, "q");
        add(qtp, kNumTrc, "qtp");
        if (s.topo) SetTopography();
        Init();
    }
    fd::PrgVars Prg() { return {prg[0], prg[1], prg[2], prg[3], prg[4]}; }
    fd::AuxVars Aux() { return {aux[0], aux[1], aux[2], aux[3], aux[4], aux[5], aux[6], aux[7]}; }

    void SetTopography()
    {
        const auto& mesh2 = mesh.MeshCubedSphere2D();
        MeshField2D topo("topo", "m", mesh2);
        for (int n = 0; n < mesh2.LocalMeshNum(); ++n) {
            const auto lon = mesh2.LocalMesh(n).lon(), lat = mesh2.LocalMesh(n).lat();
            const auto v = topo.Local(n).val();
            for (size_t ke = 0; ke < lon.extent(1); ++ke) {
                for (size_t p = 0; p < lon.extent(0); ++p) {
                    v(p, ke) = 400.0 * (1.0 + std::cos(lat(p, ke)) * std::sin(lon(p, ke)) * std::sin(lat(p, ke)));
                }
            }
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommCubedSphereDom2D comm2(comm, 1, 0, 0, mesh2);
        comm2.Put({&topo}, 0);
        comm2.Exchange();
        comm2.Get({&topo}, 0);
        topo.UpdateHost();
        MeshField3D gv("GsqrtV", "1", mesh), zlev("zlev", "m", mesh), g13("G13", "1", mesh), g23("G23", "1", mesh);
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            vc::GetMetric(g13.Local(n).val(), g23.Local(n).val(), zlev.Local(n).val(), gv.Local(n).val(),
                          topo.Local(n).val(), kZTop, vc::kTerrainFollowingID, mesh.LocalMesh(n), mesh2.LocalMesh(n));
        }
        // G13 and G23 in the lateral halo are not used by the solvers (nz = 0)
        FElib::data::MeshFieldCommCubedSphereDom3D comm3(comm, 4, 0, 0, mesh);
        for (auto* x : {&gv, &zlev, &g13, &g23}) x->UpdateDevice();
        comm3.Put({&gv, &zlev, &g13, &g23}, 0);
        comm3.Exchange();
        comm3.Get({&gv, &zlev, &g13, &g23}, 0);
        for (auto* x : {&gv, &zlev, &g13, &g23}) x->UpdateHost();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            mesh.SetGeometricWithVCoord(n, gv.Local(n).val(), zlev.Local(n).val(), g13.Local(n).val(),
                                        g23.Local(n).val());
        }
    }

    void Init()
    {
        const auto& c = Const();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const auto z = lc.zlev();
            const FElib::common::CubedSphereCoordCnv cnv(lc.PanelID());
            const auto v = [&](std::vector<MeshField3D>& f, int i) { return f[static_cast<size_t>(i)].Local(n).val(); };
            ForEachNode(n, [&](size_t p, size_t ke, Real lon, Real lat) {
                const Real p0 = c.PRE00 * std::exp(-c.GRAV * z(p, ke) / (c.Rdry * kT0)), d0 = p0 / (c.Rdry * kT0);
                v(aux, 0)(p, ke) = v(aux, 3)(p, ke) = p0;
                v(aux, 1)(p, ke) = d0;
                v(aux, 5)(p, ke) = c.Rdry;
                v(aux, 6)(p, ke) = c.CVdry;
                v(aux, 7)(p, ke) = c.CPdry;
                // the components in (lon, lat) are not defined at the poles: there, those of a point nearby
                const Real alp = pos(p, ke, 0) + (std::cos(lat) < 1.0e-6 ? 1.0e-5 : 0.0), bet = pos(p, ke, 1);
                const auto ll = cnv.CS2LonLatPos(alp, bet, 1.0);
                const Real u = kU0 * (std::cos(kTilt) * std::cos(ll.v2) +
                                      std::sin(kTilt) * std::cos(ll.v1) * std::sin(ll.v2));
                const Real vv = -kU0 * std::sin(kTilt) * std::sin(ll.v1);
                const auto uv = cnv.LonLat2CSVec(alp, bet, 1.0, {u, vv}, ll.v2);
                v(prg, 1)(p, ke) = d0 * uv.v1;
                v(prg, 2)(p, ke) = d0 * uv.v2;
                const Real s = Smooth(lon, lat, pos(p, ke, 2), 0.0);
                v(q, 0)(p, ke) = s;
                v(q, 1)(p, ke) = s > 0.4 ? 1.0 : 0.0;
                v(q, 2)(p, ke) = 1.0;
            });
        }
        for (auto* l : {&prg, &aux, &tp, &q, &qtp}) {
            for (auto& f : *l) f.UpdateDevice();
        }
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) nh::CalcRHOTHyd(aux[2].Local(n), aux[0].Local(n));
    }

    //! f(p, ke, lon, lat) for the interior nodes of the local mesh n.
    template <typename F>
    void ForEachNode(int n, F f) const
    {
        const auto& lc = mesh.LocalMesh(n);
        const auto h2d = elem.IndexH2Dto3D();
        const auto lon = lc.lon2D(), lat = lc.lat2D();
        const auto emap = lc.EMap3Dto2D();
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) {
                const size_t h = static_cast<size_t>(h2d(p)), ke2 = static_cast<size_t>(emap(ke));
                f(p, ke, lon(h, ke2), lat(h, ke2));
            }
        }
    }
    Real Q(int iq, int n, size_t p, size_t ke) const { return q[static_cast<size_t>(iq)].Local(n).val()(p, ke); }

    //! The mass of tracer iq (on this process).
    Real Mass(int iq) const
    {
        Real s = 0.0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto w = elem.IntWeightLgl();
            const auto J = lc.J(), g = lc.Gsqrt();
            const auto dh = aux[1].Local(n).val(), dd = prg[0].Local(n).val();
            ForEachNode(n, [&](size_t p, size_t ke, Real, Real) {
                s += w(p) * J(p, ke) * g(p, ke) * (dh(p, ke) + dd(p, ke)) * Q(iq, n, p, ke);
            });
        }
        return s;
    }
    Real Min(int iq) const
    {
        Real m = 1e300;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            ForEachNode(n, [&](size_t p, size_t ke, Real, Real) { m = std::min(m, Q(iq, n, p, ke)); });
        }
        return m;
    }
    //! max |q - ref(lon, lat, z)|; NaN gives 1e300
    template <typename F>
    Real MaxDiff(int iq, F ref) const
    {
        Real m = 0.0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            ForEachNode(n, [&](size_t p, size_t ke, Real lon, Real lat) {
                const Real d = std::abs(Q(iq, n, p, ke) - ref(lon, lat, pos(p, ke, 2)));
                m = d <= 1e300 ? std::max(m, d) : 1e300;
            });
        }
        return m;
    }
};

void Run(Case& c, const ProcContext& proc, const Opt& opt)
{
    fd::DriverNonhydro3DParams dp;
    const bool hevi = opt.scheme == "HEVI";
    dp.eqs_type = hevi ? "GLOBALNONHYDRO3D_HEVI" : "GLOBALNONHYDRO3D_HEVE";
    dp.tint_type = hevi ? "IMEX_ARK324" : "ERK_SSP_4s3o";
    dp.dt = opt.dt;
    for (const size_t b : {size_t{4}, size_t{5}}) {  // bottom, top
        dp.bnd.vel_bc[b] = "SLIP";
        dp.bnd.thermal_bc[b] = "ADIABATIC";
    }
    fd::AtmDynDGMDriverNonhydro3D dyn(proc, c.mesh, &c.op, dp);
    fd::DriverTrcAdv3DParams tp;
    tp.dt = opt.dt;
    tp.only_traceradv = opt.scheme.empty();
    tp.disable_limiter = !opt.limiter;
    fd::AtmDynDGMDriverTrcAdv3D trc(proc, c.mesh, &c.op, dyn.BoundaryCond(), tp, kTracers);

    auto prg = c.Prg();
    auto aux = c.Aux();
    dyn.SetHydrostaticState(aux);
    const fd::PhyTends phy{c.tp[0], c.tp[1], c.tp[2], c.tp[3], c.tp[4], c.tp[5]};
    std::vector<MeshField3D*> q;
    std::vector<const MeshField3D*> qtp;
    for (auto& f : c.q) q.push_back(&f);
    for (auto& f : c.qtp) qtp.push_back(&f);
    for (int i = 0; i < opt.nstep; ++i) {
        if (!opt.scheme.empty()) {
            auto mflx = trc.MassFlux();
            dyn.Update(prg, aux, phy, c.coriolis, &mflx);
        }
        trc.Update(q, qtp, prg, aux);
    }
    for (auto& f : c.prg) f.UpdateHost();
    for (auto& f : c.q) f.UpdateHost();
}

// ---------------------------------------------------------------------------

void TestRotation()
{
    std::cout << "TestRotation\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    const Opt opt{"", 1500.0, 40};  // 0.38 rad
    Real err[2];
    for (const int i : {0, 1}) {
        Case c(Setup{3, 4 << i, 1}, self);
        const Real move =
            c.MaxDiff(0, [&](Real lon, Real lat, Real z) { return Smooth(lon, lat, z, opt.dt * opt.nstep); });
        Run(c, self, opt);
        err[i] = c.MaxDiff(0, [&](Real lon, Real lat, Real z) { return Smooth(lon, lat, z, opt.dt * opt.nstep); });
        if (i == 0) {
            Check(move > 0.2 && err[0] <= 0.05 * move, Str("the tracer is carried, error / change", err[0] / move));
        }
    }
    // about third order in the maximum norm, whose largest errors are near the corners of the panels
    Check(err[0] >= 6.0 * err[1], Str("convergence, error ratio of 4 and 8 elements", err[0] / err[1]));
}

void TestConservation()
{
    std::cout << "TestConservation\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    for (const Opt& base : {Opt{"", 1500.0, 10}, Opt{"HEVE", 0.3, 10}, Opt{"HEVI", 100.0, 10}}) {
        for (const bool limiter : {true, false}) {
            Opt opt = base;
            opt.limiter = limiter;
            Case c(Setup{3, 3, 2, 6, true}, self);
            const Real m0 = c.Mass(0), m1 = c.Mass(1);
            Run(c, self, opt);
            const std::string s = (opt.scheme.empty() ? "prescribed flow" : opt.scheme) + " over a topography, " +
                                  (limiter ? "limiter" : "no limiter");
            const Real dm = std::max(std::abs(c.Mass(0) / m0 - 1.0), std::abs(c.Mass(1) / m1 - 1.0));
            Check(dm <= 1e-13, Str(s + ": the tracer mass is conserved, relative change", dm));
            const Real mn = std::min(c.Min(0), c.Min(1));
            if (limiter) {  // TMAR leaves the rounding error of an element whose tracer mass is 0
                Check(mn >= -1e-15, Str(s + ": no negative value", mn));
            } else {
                Check(mn < -1e-7, Str(s + ": negative values appear", mn));
            }
            if (!opt.scheme.empty()) {
                const Real d1 = c.MaxDiff(2, [](Real, Real, Real) { return 1.0; });
                Check(d1 <= 1e-5, Str(s + ": the uniform tracer stays nearly uniform", d1));
            }
        }
    }
    Case c(Setup{3, 3, 2, 6, false}, self);
    Run(c, self, Opt{"HEVE", 0.3, 10});
    const Real d1 = c.MaxDiff(2, [](Real, Real, Real) { return 1.0; });
    Check(d1 <= 1e-12, Str("HEVE without a topography: the uniform tracer stays uniform", d1));
}

//! 24 tiles over the processes against 6 tiles on one process.
void TestDecomposition()
{
    std::cout << "TestDecomposition\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF), world = ProcContext::FromComm(MPI_COMM_WORLD);
    if (24 % world.nprocs != 0) return;
    using Key = std::array<long long, 4>;
    const auto key = [](const FElib::mesh::LocalMesh3D& lc, size_t ke) {
        const auto pos = lc.pos_en();
        return Key{lc.PanelID(), std::llround(pos(0, ke, 0) * 1e6), std::llround(pos(0, ke, 1) * 1e6),
                   std::llround(pos(0, ke, 2) * 1e3)};
    };
    for (const Opt& opt : {Opt{"", 1500.0, 3}, Opt{"HEVE", 0.3, 3}, Opt{"HEVI", 100.0, 3}}) {
        Setup s{3, 4, 2, 6, true};
        Case a(s, self);
        s.nlocal = 24 / world.nprocs;
        Case b(s, world);
        Run(a, self, opt);
        Run(b, world, opt);
        std::map<Key, std::pair<int, size_t>> amap;
        for (int n = 0; n < a.mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(a.mesh.LocalMesh(n).Ne()); ++ke) {
                amap[key(a.mesh.LocalMesh(n), ke)] = {n, ke};
            }
        }
        Real worst = 0.0;
        bool found = amap.size() == 6 * 4 * 4 * 2;
        for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
            b.ForEachNode(n, [&](size_t p, size_t ke, Real, Real) {
                const auto it = amap.find(key(b.mesh.LocalMesh(n), ke));
                if (it == amap.end()) {
                    found = false;
                    return;
                }
                for (int iq = 0; iq < kNumTrc; ++iq) {
                    const Real d = std::abs(a.Q(iq, it->second.first, p, it->second.second) - b.Q(iq, n, p, ke));
                    worst = d <= 1e300 ? std::max(worst, d) : 1e300;
                }
            });
        }
        MPI_Allreduce(MPI_IN_PLACE, &worst, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        Check(found && worst <= 1e-12, Str((opt.scheme.empty() ? "prescribed flow" : opt.scheme) + ": 24 tiles on " +
                                               std::to_string(world.nprocs) + " process(es) vs 6 tiles, max difference",
                                           worst));
    }
}

void TestArgs()
{
    std::cout << "TestArgs\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    Case c(Setup{2, 1, 1}, self), other(Setup{2, 1, 1}, self);
    const fd::AtmDynBnd bnd(fd::AtmDynBndParams{}, c.mesh);
    fd::DriverTrcAdv3DParams p;
    p.dt = 1.0;
    p.only_traceradv = true;
    fd::AtmDynDGMDriverTrcAdv3D trc(self, c.mesh, &c.op, bnd, p, {{"Q"}});
    auto prg = c.Prg();
    auto aux = c.Aux();
    CheckThrows([&] { trc.Update({&other.q[0]}, {&c.qtp[0]}, prg, aux); }, "a tracer on another mesh");
    CheckThrows([&] { trc.Update({&c.q[0], &c.q[1]}, {&c.qtp[0], &c.qtp[1]}, prg, aux); }, "too many fields");
    ProcContext two = self;
    two.nprocs = 2;
    CheckThrows([&] { fd::AtmDynDGMDriverTrcAdv3D d(two, c.mesh, &c.op, bnd, p, {{"Q"}}); },
                "a process context that does not match the mesh");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_driver_trcadv3d_global_cpp", argc, argv, [] {
        int nprocs = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
        if (nprocs == 1) {
            TestRotation();
            TestConservation();
            TestArgs();
        }
        TestDecomposition();
    });
}
