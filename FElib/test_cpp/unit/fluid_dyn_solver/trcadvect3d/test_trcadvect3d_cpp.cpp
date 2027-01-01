/*
 * @par Description
 * Unit test of the tracer advection coupled with the nonhydrostatic 3D dynamical
 * cores (fluid_dyn_solver::trcadvect3d,
 * FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.*) and of the modal
 * filter of tracers, without the Fortran version (the comparison with it is
 * FElib/test_cpp/compare/trcadvect_tend). Periodic box, pseudo-random fields:
 *  - consistency with the continuity equation: for q = 1 the tendency of rho q is that of the
 *    density by RhotHeve (flat box, uniform DENS_hyd);
 *  - conservation: the integral of the tendency vanishes, with and without the limiter;
 *  - the limiter: after a forward Euler step with q >= 0, the element means are not
 *    negative, and some are without the limiter;
 *  - Tmar and the modal filter keep the tracer mass of each element; Tmar removes the
 *    negative values and keeps a uniform q;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"

using namespace FElib::test;
using namespace FElib::element;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace trc = FElib::fluid_dyn_solver::trcadvect3d;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr Real kXmax = 3000.0, kYmax = 2000.0, kZtop = 2000.0;

//! Deterministic pseudo-random values in [lo, hi) in the interior of f.
void FillRandom(MeshField3D& f, unsigned seed, double lo, double hi)
{
    auto v = f.Local(0).val();
    const size_t n = v.extent(0) * static_cast<size_t>(f.Local(0).Mesh().Ne());
    unsigned s = seed * 2654435761u + 12345u;
    for (size_t i = 0; i < n; ++i) {
        s = s * 1664525u + 1013904223u;
        v.data()[i] = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
    }
}

//! Copies the fields to the device and fills their halos (both sides are then up to date).
void Exchange(const MeshCubeDom3D& mesh, const std::vector<MeshField3D*>& f)
{
    for (auto* x : f) x->UpdateDevice();
    FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, static_cast<int>(f.size()), 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    for (auto* x : f) x->UpdateHost();
}

void SetTopography(MeshCubeDom3D& mesh)
{
    MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
    MeshField2D topo("topo", "m", mesh.MeshRect2D());
    const auto& lc2 = mesh.MeshRect2D().LocalMesh(0);
    const auto pos = lc2.pos_en();
    auto v = topo.Local(0).val();
    const Real pi = std::acos(-1.0);
    for (size_t ke = 0; ke < pos.extent(1); ++ke) {
        for (size_t p = 0; p < pos.extent(0); ++p) {
            // smooth part plus an offset per element, so that the metrics jump across the faces
            v(p, ke) = 150.0 +
                       100.0 * std::sin(2.0 * pi * pos(p, ke, 0) / kXmax) * std::cos(2.0 * pi * pos(p, ke, 1) / kYmax) +
                       20.0 * std::sin(1.7 * static_cast<Real>(ke) + 0.3);
        }
    }
    topo.UpdateDevice();
    FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
    comm.Put({&topo}, 0);
    comm.Exchange();
    comm.Get({&topo}, 0);
    topo.UpdateHost();
    vc::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(), GsqrtV.Local(0).val(),
                  topo.Local(0).val(), kZtop, vc::kTerrainFollowingID, mesh.LocalMesh(0), lc2);
    Exchange(mesh, {&G13, &G23, &zlev, &GsqrtV});
    mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(),
                                G23.Local(0).val());
}

//! The fields, the averaged mass flux of one stage and the work arrays of the advection.
struct Setup {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    MeshField3D ddens, momx, momy, momz, dpres, dens_hyd, pres_hyd, q, zero, fct, mx, my, mz;
    size_t np, ne, nea, nfp;
    FElib::utility::DualArray<Real> bnd, cflx, tend;

    Setup(int ph, int pv, bool topography)
        : elem(ph, pv, true), mesh(3, 2, 2, 0.0, kXmax, 0.0, kYmax, 0.0, kZtop, true, true, true, elem, 1, 1, 1, 1, 0),
          ddens("DDENS", "", mesh), momx("MOMX", "", mesh), momy("MOMY", "", mesh), momz("MOMZ", "", mesh),
          dpres("DPRES", "", mesh), dens_hyd("DENS_hyd", "", mesh), pres_hyd("PRES_hyd", "", mesh), q("Q", "", mesh),
          zero("zero", "", mesh), fct("FCT", "", mesh), mx("mx", "", mesh), my("my", "", mesh), mz("mz", "", mesh),
          np(static_cast<size_t>(elem.Np())), ne(static_cast<size_t>(mesh.LocalMesh(0).Ne())),
          nea(static_cast<size_t>(mesh.LocalMesh(0).NeA())), nfp(static_cast<size_t>(elem.NfpTot())),
          bnd(nfp * ne * 7), cflx(np * ne * 3), tend(np * ne)
    {
        if (topography) SetTopography(mesh);
        FillRandom(ddens, 1, -0.01, 0.01);
        FillRandom(momx, 2, -10.0, 10.0);
        FillRandom(momy, 3, -10.0, 10.0);
        FillRandom(momz, 4, -5.0, 5.0);
        FillRandom(dpres, 5, -100.0, 100.0);
        FillRandom(dens_hyd, 6, 1.0, 1.0);
        FillRandom(pres_hyd, 7, 9.0e4, 9.0e4);
        FillRandom(zero, 8, 0.0, 0.0);
        Exchange(mesh, {&ddens, &momx, &momy, &momz, &dpres, &dens_hyd, &pres_hyd, &zero});
    }
    trc::BndView Bnd(size_t i) { return trc::BndView(bnd.DeviceData() + nfp * ne * i, nfp, ne); }
    trc::BndView Cflx(size_t i) { return trc::BndView(cflx.DeviceData() + np * ne * i, np, ne); }
    trc::MassFluxViews Mflx() { return {Bnd(0), Bnd(1), Bnd(2), Cflx(0), Cflx(1), Cflx(2)}; }

    void SetQ(unsigned seed, Real lo, Real hi)
    {
        FillRandom(q, seed, lo, hi);
        Exchange(mesh, {&q});
    }
    //! The tendency of rho q with the momenta as the mass flux (on the host in tend).
    template <typename Op>
    void CalTend(const Op& op, Real dt, bool disable_limiter)
    {
        const auto& unused = zero.Local(0);  // DRHOT and THERM_hyd
        trc::SaveMassFlux({mx.Local(0), my.Local(0), mz.Local(0)}, {Bnd(3), Bnd(4)}, trc::BndView(),
                          {ddens.Local(0), momx.Local(0), momy.Local(0), momz.Local(0), unused},
                          {dens_hyd.Local(0), pres_hyd.Local(0), unused}, dpres.Local(0), 0, 1.0, 1.0, false);
        for (auto* x : {&mx, &my, &mz}) x->UpdateHost();
        Exchange(mesh, {&mx, &my, &mz});
        trc::PrepMassFlux(Mflx(), mx.Local(0), my.Local(0), mz.Local(0));
        trc::TrcAdvect3DHeve solver(mesh);
        solver.CalcFctCoef(fct.Local(0), {Bnd(5), Bnd(6)}, q.Local(0), Mflx(), {Bnd(3), Bnd(4)}, zero.Local(0),
                           {dens_hyd.Local(0), ddens.Local(0), ddens.Local(0)}, 0.0, dt, disable_limiter);
        fct.UpdateHost();
        Exchange(mesh, {&fct});
        solver.CalTend(tend.DeviceView<2>(np, ne), q.Local(0), Mflx(), {Bnd(5), Bnd(6)}, fct.Local(0), zero.Local(0),
                       op);
        tend.UpdateHost();
    }
    //! The integral of val(p, ke) over element ke.
    template <typename F>
    Real Integral(size_t ke, F val) const
    {
        const auto& lc = mesh.LocalMesh(0);
        Real s = 0.0;
        for (size_t p = 0; p < np; ++p) s += lc.Gsqrt()(p, ke) * lc.J()(p, ke) * elem.IntWeightLgl()(p) * val(p, ke);
        return s;
    }
    Real Dens(size_t p, size_t ke) const { return dens_hyd.Local(0).val()(p, ke) + ddens.Local(0).val()(p, ke); }
};

std::string Str(const std::string& s, Real v)
{
    std::ostringstream m;
    m << s << " (" << v << ")";
    return m.str();
}

template <typename Op>
void TestContinuity(const std::string& name, int ph, int pv)
{
    Setup s(ph, pv, false);
    const Op op(s.elem);
    s.SetQ(1, 1.0, 1.0);
    s.CalTend(op, 1.0, true);

    MeshField2D cor("CORIOLIS", "", s.mesh.MeshRect2D());
    cor.UpdateDevice();
    MeshField3D one("one", "", s.mesh), d0("d0", "", s.mesh), d1("d1", "", s.mesh), d2("d2", "", s.mesh),
        d3("d3", "", s.mesh), d4("d4", "", s.mesh);
    FillRandom(one, 1, 300.0, 300.0);
    Exchange(s.mesh, {&one});
    fd::nonhydro3d::RhotHeve heve(s.mesh);
    const auto& z = s.zero.Local(0);
    const auto& o = one.Local(0);
    const fd::nonhydro3d::TendViews dt{d0.Local(0).DeviceVal(), d1.Local(0).DeviceVal(), d2.Local(0).DeviceVal(),
                                       d3.Local(0).DeviceVal(), d4.Local(0).DeviceVal()};
    const fd::nonhydro3d::TendInput input{
        {s.ddens.Local(0), s.momx.Local(0), s.momy.Local(0), s.momz.Local(0), z},  // DRHOT = 0
        {s.dens_hyd.Local(0), s.pres_hyd.Local(0), o},                             // THERM_hyd
        s.dpres.Local(0),
        z, z,  // DPhydDx, DPhydDy
        o, o,  // Rtot, CPtot
        cor.Local(0),
        {z, z, z, z, z, z}};
    heve.CalTend(dt, input, op);
    d0.UpdateHost();
    Real d = 0.0, m = 0.0;
    for (size_t i = 0; i < s.np * s.ne; ++i) {
        d = std::max(d, std::abs(s.tend.HostData()[i] - d0.Local(0).val().data()[i]));
        m = std::max(m, std::abs(d0.Local(0).val().data()[i]));
    }
    Check(d <= 1.0e-12 * m && m > 0.0, Str(name + ": the tendency for q = 1 is that of the density", d / m));
}

template <typename Op, typename Filter>
void TestLimiter(const std::string& name, int ph, int pv)
{
    Setup s(ph, pv, true);
    const Op op(s.elem);
    const Real dt = 10.0;
    s.SetQ(11, -1.0, 1.0);
    {
        // q >= 0, with many zeros, so that the outward fluxes can exceed the mass of an element
        auto v = s.q.Local(0).val();
        for (size_t i = 0; i < s.np * s.ne; ++i) v.data()[i] = std::max(0.0, v.data()[i]);
        Exchange(s.mesh, {&s.q});
    }
    for (const bool disable : {false, true}) {
        s.CalTend(op, dt, disable);
        const auto q = s.q.Local(0).val();
        const auto t = [&](size_t p, size_t ke) { return s.tend.HostData()[p + s.np * ke]; };
        Real sum = 0.0, abs_sum = 0.0, qmin = 1.0e30;
        for (size_t ke = 0; ke < s.ne; ++ke) {
            sum += s.Integral(ke, t);
            abs_sum += std::abs(s.Integral(ke, t));
            qmin = std::min(qmin, s.Integral(ke, [&](size_t p, size_t e) { return s.Dens(p, e) * q(p, e) + dt * t(p, e); }) /
                                      s.Integral(ke, [&](size_t p, size_t e) { return s.Dens(p, e); }));
        }
        const std::string n = name + (disable ? ", no limiter" : ", limiter");
        Check(std::abs(sum) <= 1.0e-12 * abs_sum && abs_sum > 0.0, Str(n + ": the tracer mass is conserved", sum / abs_sum));
        if (disable) {
            Check(qmin < -1.0e-3, Str(n + ": an element mean becomes negative", qmin));
        } else {
            Check(qmin >= -1.0e-12, Str(n + ": no element mean becomes negative", qmin));
        }
    }

    // Tmar and the modal filter
    const ModalFilterParams mfp{0.3, 2.0, 4};
    const Filter filter(s.elem, mfp, mfp);
    fd::AtmDynModalFilter mf;
    for (const bool uniform : {false, true}) {
        for (const bool tmar : {true, false}) {
            s.SetQ(12, uniform ? 0.7 : -0.3, uniform ? 0.7 : 1.0);
            const auto v = s.q.Local(0).val();
            const std::vector<Real> q0(v.data(), v.data() + s.np * s.nea);
            if (tmar) {
                trc::Tmar(s.q.Local(0), s.dens_hyd.Local(0), s.ddens.Local(0));
            } else {
                mf.ApplyTracer(s.q.Local(0), s.dens_hyd.Local(0), s.ddens.Local(0), s.ddens.Local(0), filter);
            }
            s.q.UpdateHost();
            Real dm = 0.0, dq = 0.0, qmin = 1.0e30, halo = 0.0;
            for (size_t ke = 0; ke < s.ne; ++ke) {
                const Real a = s.Integral(ke, [&](size_t p, size_t e) { return s.Dens(p, e) * v(p, e); });
                const Real b = s.Integral(ke, [&](size_t p, size_t e) { return s.Dens(p, e) * q0[p + s.np * e]; });
                dm = std::max(dm, std::abs(a - b) / std::abs(b));
            }
            for (size_t i = 0; i < s.np * s.nea; ++i) {
                Real& d = i < s.np * s.ne ? dq : halo;
                d = std::max(d, std::abs(v.data()[i] - q0[i]));
                if (i < s.np * s.ne) qmin = std::min(qmin, v.data()[i]);
            }
            const std::string n = name + (tmar ? ", Tmar" : ", modal filter") + (uniform ? " (uniform q)" : "");
            Check(dm <= 1.0e-12, Str(n + ": the tracer mass of each element is kept", dm));
            Check(halo == 0.0, n + ": the halo is not changed");
            if (tmar) Check(qmin >= 0.0, Str(n + ": no negative value", qmin));
            if (!uniform) Check(dq > 1.0e-2, Str(n + ": q is changed", dq));
            if (uniform) Check(dq <= 1.0e-14, Str(n + ": q is kept", dq));
        }
    }
}

void TestArgumentChecks()
{
    Setup s(2, 2, false);
    s.SetQ(1, 0.0, 1.0);
    const HexahedralElement elem3(3, 3, true);
    MeshCubeDom3D other(3, 2, 2, 0.0, kXmax, 0.0, kYmax, 0.0, kZtop, true, true, true, s.elem, 1, 1, 1, 1, 0);
    MeshField3D q2("q2", "", other);
    CheckThrows([&] { trc::Tmar(q2.Local(0), s.dens_hyd.Local(0), s.ddens.Local(0)); },
                                       "Tmar: fields on different meshes");
    CheckThrows(
        [&] {
            trc::CalAlphDensAdvtest({trc::BndView(s.bnd.DeviceData(), s.np, s.ne), s.Bnd(1)}, s.ddens.Local(0),
                                    s.momx.Local(0), s.momy.Local(0), s.momz.Local(0), s.dens_hyd.Local(0));
        },
        "CalAlphDensAdvtest: a view of a wrong shape");
    CheckThrows(
        [&] {
            trc::PrepMassFlux({s.Bnd(0), s.Bnd(1), s.Bnd(2), s.Cflx(0), s.Cflx(1), trc::BndView()}, s.momx.Local(0),
                              s.momy.Local(0), s.momz.Local(0));
        },
        "PrepMassFlux: an empty view");
    CheckThrows([&] { s.CalTend(ElementOperationGeneral(elem3), 1.0, false); },
                                       "CalTend: the operator of another element");
    fd::AtmDynModalFilter mf;
    const ModalFilterParams mfp{0.3, 2.0, 4};
    CheckThrows(
        [&] {
            mf.ApplyTracer(s.q.Local(0), s.dens_hyd.Local(0), s.ddens.Local(0), s.ddens.Local(0),
                           ModalFilter3DGeneral(elem3, mfp, mfp));
        },
        "ApplyTracer: the filter of another element");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_trcadvect3d_cpp", argc, argv, [] {
        TestContinuity<ElementOperationTensorProd3D>("tensor-product, p = 3", 3, 3);
        TestContinuity<ElementOperationGeneral>("general, p_h = 3, p_v = 2", 3, 2);
        TestLimiter<ElementOperationTensorProd3D, ModalFilter3DTensorProd>("tensor-product, p = 3", 3, 3);
        TestLimiter<ElementOperationGeneral, ModalFilter3DGeneral>("general, p_h = 3, p_v = 2", 3, 2);
        TestArgumentChecks();
    });
}
