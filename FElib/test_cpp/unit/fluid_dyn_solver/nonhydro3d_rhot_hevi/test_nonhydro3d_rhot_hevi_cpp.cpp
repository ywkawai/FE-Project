/*
 * @par Description
 * Unit test of the implicit part of fluid_dyn_solver::nonhydro3d::RhotHevi (CalVi) without
 * the Fortran version (compare/hevi_tend compares the results with Fortran):
 *  - the linearization: for perturbations of size eps around a state at rest in a
 *    hydrostatic pressure field over a topography, the solution q of the implicit stage
 *    satisfies q - q_s = impl_fac F(q) (F: CalVi with impl_fac = 0) up to O(eps^2);
 *  - the conservation of mass and heat in each column (no flux through the walls);
 *  - the reuse of the LU factors: the same bits without the topography, and the same
 *    results after Release() as those of a new object;
 *  - the last block of columns, which is not full, and the wrong arguments.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::test;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
using Real = double;
using std::size_t;

namespace {

constexpr int kNVar = 5;  // DDENS, MOMX, MOMY, MOMZ, DRHOT
const char* const kNames[kNVar] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT"};
const Real kScale[kNVar] = {1.0, 100.0, 100.0, 100.0, 300.0};

using State = std::vector<MeshField3D>;

State NewState(const MeshCubeDom3D& mesh)
{
    State s;
    s.reserve(kNVar);
    for (const char* n : kNames) s.emplace_back(n, "1", mesh);
    return s;
}

Real& At(MeshField3D& f, size_t p, size_t ke) { return f.Local(0).val()(p, ke); }

struct Setup {
    MeshCubeDom3D& mesh;
    size_t np, ne;
    MeshField3D dens, pres, therm, rtot, cvtot, cptot;

    explicit Setup(MeshCubeDom3D& m)
        : mesh(m),
          np(static_cast<size_t>(m.LocalMesh(0).RefElem3D().Np())),
          ne(static_cast<size_t>(m.LocalMesh(0).Ne())),
          dens("DENS_hyd", "1", m),
          pres("PRES_hyd", "1", m),
          therm("THERM_hyd", "1", m),
          rtot("Rtot", "1", m),
          cvtot("CVtot", "1", m),
          cptot("CPtot", "1", m)
    {
        const auto& c = FElib::common::Const();
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t p = 0; p < np; ++p) {
                const Real z = m.LocalMesh(0).pos_en()(p, ke, 2);
                At(dens, p, ke) = 1.2 - 0.8e-4 * z;
                At(therm, p, ke) = At(dens, p, ke) * (300.0 + 3.0e-3 * z);
                At(rtot, p, ke) = c.Rdry;
                At(cvtot, p, ke) = c.CVdry;
                At(cptot, p, ke) = c.CPdry;
                At(pres, p, ke) = c.PRE00 * std::pow(c.Rdry * At(therm, p, ke) / c.PRE00, c.CPdry / c.CVdry);
            }
        }
        for (auto* f : {&dens, &pres, &therm, &rtot, &cvtot, &cptot}) f->UpdateDevice();
    }

    void CalVi(nh::RhotHevi& vi, State& dt, State& qs, State& q0, Real impl_fac)
    {
        const auto d = [&](State& s, size_t v) { return s[v].Local(0).DeviceData().val; };
        vi.CalVi({d(dt, 0), d(dt, 1), d(dt, 2), d(dt, 3), d(dt, 4)},
                 {{qs[0].Local(0), qs[1].Local(0), qs[2].Local(0), qs[3].Local(0), qs[4].Local(0)},
                  {dens.Local(0), pres.Local(0), therm.Local(0)},
                  {d(q0, 0), d(q0, 1), d(q0, 2), d(q0, 3), d(q0, 4)}, rtot.Local(0), cvtot.Local(0), cptot.Local(0)},
                 impl_fac);
        for (auto& f : dt) f.UpdateHost();
    }
};

void FillRandom(State& s, unsigned seed, Real eps)
{
    unsigned r = seed * 2654435761u + 12345u;
    for (size_t v = 0; v < kNVar; ++v) {
        auto a = s[v].Local(0).val();
        const size_t ne = static_cast<size_t>(s[v].Local(0).Mesh().Ne());
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t p = 0; p < a.extent(0); ++p) {
                r = r * 1664525u + 1013904223u;
                a(p, ke) = eps * kScale[v] * (2.0 * static_cast<Real>(r >> 8) / static_cast<Real>(1u << 24) - 1.0);
            }
        }
        s[v].UpdateDevice();
    }
}

void SetTopography(MeshCubeDom3D& mesh, Real ztop)
{
    MeshField3D gsv("GsqrtV", "1", mesh), zlev("zlev", "m", mesh), g13("G13", "1", mesh), g23("G23", "1", mesh);
    const auto& lc = mesh.LocalMesh(0);
    const auto pos = lc.pos_en();
    const size_t np = gsv.Local(0).val().extent(0), nea = gsv.Local(0).val().extent(1);
    for (size_t ke = 0; ke < nea; ++ke) {
        for (size_t p = 0; p < np; ++p) {
            At(gsv, p, ke) = 1.0;
            if (ke >= static_cast<size_t>(lc.Ne())) continue;
            const Real x = 2.0e-3 * pos(p, ke, 0), y = 2.0e-3 * pos(p, ke, 1), z = pos(p, ke, 2);
            const Real h = 200.0 * std::sin(x) * std::cos(y);
            const Real gs = 1.0 - h / ztop;
            At(gsv, p, ke) = gs;
            At(zlev, p, ke) = h + gs * z;
            At(g13, p, ke) = -(1.0 - z / ztop) * 0.4 * std::cos(x) * std::cos(y) / gs;
            At(g23, p, ke) = (1.0 - z / ztop) * 0.4 * std::sin(x) * std::sin(y) / gs;
        }
    }
    mesh.SetGeometricWithVCoord(0, gsv.Local(0).val(), zlev.Local(0).val(), g13.Local(0).val(), g23.Local(0).val());
}

void CheckValue(const std::string& what, Real v, Real tol)
{
    std::ostringstream s;
    s << what << ": " << v;
    Check(v <= tol, s.str());
}

void TestOrder(int ph, int pv, bool topo)
{
    const std::string name =
        "p_h=" + std::to_string(ph) + " p_v=" + std::to_string(pv) + (topo ? " topography" : " flat");
    const Real ztop = 3000.0, fac = 0.4;
    const HexahedralElement elem(ph, pv, true);
    MeshCubeDom3D mesh(3, 1, 4, 0.0, 3000.0, 0.0, 1000.0, 0.0, ztop, true, true, false, elem, 1, 1, 1, 1, 0);
    if (topo) SetTopography(mesh, ztop);
    Setup s(mesh);
    State q0 = NewState(mesh), qs = NewState(mesh), q = NewState(mesh), dt = NewState(mesh), dt2 = NewState(mesh);
    nh::RhotHevi vi(mesh, true);

    // --- linearization ---
    Real res[2];
    for (int it = 0; it < 2; ++it) {
        const Real eps = it == 0 ? 1.0e-4 : 1.0e-5;
        FillRandom(q0, 1, eps);
        FillRandom(qs, 2, eps);
        vi.Release();
        s.CalVi(vi, dt, qs, q0, fac);
        for (size_t v = 0; v < kNVar; ++v) {
            for (size_t ke = 0; ke < s.ne; ++ke)
                for (size_t p = 0; p < s.np; ++p) At(q[v], p, ke) = At(qs[v], p, ke) + fac * At(dt[v], p, ke);
            q[v].UpdateDevice();
        }
        vi.Release();
        s.CalVi(vi, dt2, q, q, 0.0);
        res[it] = 0.0;
        for (size_t v = 0; v < kNVar; ++v) {
            for (size_t ke = 0; ke < s.ne; ++ke)
                for (size_t p = 0; p < s.np; ++p)
                    res[it] = std::max(res[it], std::abs(At(dt[v], p, ke) - At(dt2[v], p, ke)) / kScale[v]);
        }
        if (it == 1) {
            // --- conservation: the sum over a column of w GsqrtV d/dt = 0 ---
            const auto& lc = mesh.LocalMesh(0);
            const auto w = elem.IntWeightLgl();
            const size_t nh2 = static_cast<size_t>(elem.Nfp_v()), ne2 = static_cast<size_t>(lc.Ne2D());
            for (const size_t v : {size_t{0}, size_t{4}}) {
                Real err = 0.0, ref = 0.0;
                for (size_t c = 0; c < nh2 * ne2; ++c) {
                    Real sum = 0.0, sabs = 0.0;
                    for (size_t kz = 0; kz < s.ne / ne2; ++kz) {
                        for (size_t p = c % nh2; p < s.np; p += nh2) {
                            const size_t ke = c / nh2 + ne2 * kz;
                            const Real a = w(p) * lc.Gsqrt()(p, ke) * lc.J()(p, ke) * At(dt[v], p, ke);
                            sum += a;
                            sabs += std::abs(a);
                        }
                    }
                    err = std::max(err, std::abs(sum));
                    ref = std::max(ref, sabs);
                }
                CheckValue(name + ": column sum of the tendency of " + kNames[v] + " (relative)", err / ref, 1.0e-11);
            }
        }
    }
    {
        std::ostringstream m;
        m << name << ": the residual of the implicit stage is O(eps^2): " << res[0] << " (eps=1e-4), " << res[1]
          << " (eps=1e-5)";
        Check(res[1] < 0.02 * res[0], m.str());
    }

    // --- reuse ---
    State q2 = NewState(mesh);
    FillRandom(q0, 3, 1.0e-2);
    FillRandom(qs, 4, 1.0e-2);
    FillRandom(q2, 5, 1.0e-2);
    const auto same = [&] {
        bool ok = true;
        for (size_t v = 0; v < kNVar; ++v) {
            const Real *a = dt[v].Local(0).val().data(), *b = dt2[v].Local(0).val().data();
            ok = ok && std::equal(a, a + s.np * s.ne, b);
        }
        return ok;
    };
    nh::RhotHevi no_reuse(mesh, false);
    vi.Release();
    s.CalVi(vi, dt, qs, q0, fac);
    s.CalVi(no_reuse, dt2, qs, q0, fac);
    Check(same(), name + ": first stage, the same bits with and without the reuse");
    s.CalVi(vi, dt, q2, q0, fac);
    s.CalVi(no_reuse, dt2, q2, q0, fac);
    if (!topo) Check(same(), name + ": second stage, the same bits with and without the reuse");
    vi.Release();
    s.CalVi(vi, dt, q2, q0, fac);
    Check(same(), name + ": after Release()");
}

void TestErrors()
{
    const HexahedralElement elem(2, 2, true);
    MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, false, elem, 1, 1, 1, 1, 0);
    MeshCubeDom3D other(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, false, elem, 1, 1, 1, 1, 0);
    Setup s(mesh);
    State q = NewState(mesh), dt = NewState(mesh), qo = NewState(other);
    nh::RhotHevi vi(mesh);
    bool thrown = false;
    try {
        s.CalVi(vi, dt, qo, q, 0.1);
    } catch (const std::invalid_argument&) {
        thrown = true;
    }
    Check(thrown, "fields on different meshes: std::invalid_argument");

    const auto d = [&](State& a, size_t v) { return a[v].Local(0).DeviceData().val; };
    thrown = false;
    try {
        vi.CalVi({d(dt, 0), d(dt, 1), d(dt, 2), d(dt, 3), {}},
                 {{q[0].Local(0), q[1].Local(0), q[2].Local(0), q[3].Local(0), q[4].Local(0)},
                  {s.dens.Local(0), s.pres.Local(0), s.therm.Local(0)},
                  {d(q, 0), d(q, 1), d(q, 2), d(q, 3), d(q, 4)}, s.rtot.Local(0), s.cvtot.Local(0), s.cptot.Local(0)},
                 0.1);
    } catch (const std::invalid_argument&) {
        thrown = true;
    }
    Check(thrown, "an empty tendency array: std::invalid_argument");
}

}  // namespace

int main()
{
    return RunTestMain("test_nonhydro3d_rhot_hevi", [] {
        for (const bool topo : {false, true}) {
            TestOrder(3, 3, topo);  // 48 columns: 3 full blocks
            TestOrder(4, 4, topo);  // 75 columns
            TestOrder(2, 5, topo);  // 27 columns
        }
        TestOrder(1, 1, false);
        TestErrors();
    });
}
