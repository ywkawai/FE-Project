/*
 * @par Description
 * Unit test of the vertical diffusion of the boundary layer turbulence (bl_turbulence::AtmPhyBlDgmVDiff,
 * FElib/src_cpp/bl_turbulence), without the Fortran version:
 *  - random states, coefficients and GsqrtV: the solution of the dense system assembled from the weak form of the
 *    symmetric interior penalty method, and the conservation of the column integrals, for Nnode_v = 2..12;
 *  - the decay of cos(pi z / H) with GsqrtV /= 1, which converges to the exact rate of the backward Euler method;
 *  - no tendency of a linear profile away from the bounds, and none without diffusion;
 *  - the errors for invalid arguments.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "bl_turbulence/scale_atm_phy_bl_dgm_common.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::test;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::element::LineElement;
using FElib::mesh::MeshCubeDom3D;
namespace bl = FElib::bl_turbulence;
using Real = double;
using std::size_t;

namespace {

constexpr Real kH = 1000.0;  // the height of the domain in the computational coordinate

std::string Str(Real v)
{
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << v;
    return os.str();
}

struct Case {
    int nez;
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    MeshField3D DDENS{"DDENS", "1", mesh}, DENS_hyd{"DENS_hyd", "1", mesh}, MOMX{"MOMX", "1", mesh},
        MOMY{"MOMY", "1", mesh}, PT{"PT", "K", mesh}, Q1{"Q1", "1", mesh}, Q2{"Q2", "1", mesh}, Nu{"Nu", "m2/s", mesh},
        Kh{"Kh", "m2/s", mesh}, GsqrtV{"GsqrtV", "1", mesh};
    MeshField3D tu{"tu", "1", mesh}, tv{"tv", "1", mesh}, tt{"tt", "1", mesh}, t1{"t1", "1", mesh}, t2{"t2", "1", mesh};

    // p_h = 2: 9 columns per element, 36 of a local mesh, not a multiple of the lanes
    Case(int porder_v, int nez_)
        : nez(nez_), elem(2, porder_v, true),
          mesh(4, 2, nez_, 0.0, 400.0, 0.0, 200.0, 0.0, kH, true, true, false, elem, 2, 2, 1, 1, 0)
    {
    }

    size_t Nh2() const { return static_cast<size_t>(elem.Nfp_v()); }
    size_t Nv() const { return static_cast<size_t>(elem.Nnode_v()); }

    //! f(i, z): the values of (dens, dens_hyd, momx, momy, pt, q1, q2, nu, kh, GsqrtV) at a node, z: 0..kH
    template <typename F>
    void Set(F&& f)
    {
        MeshField3D* const dst[10] = {&DDENS, &DENS_hyd, &MOMX, &MOMY, &PT, &Q1, &Q2, &Nu, &Kh, &GsqrtV};
        MeshField3D zero("zero", "1", mesh), zlev("zlev", "m", mesh);
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto g = GsqrtV.Local(n).val();
            std::fill(g.data(), g.data() + g.size(), 1.0);  // also the halos
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) {
                    Real v[10];
                    f(v, lc.pos_en()(p, ke, 2));
                    v[0] -= v[1];
                    for (size_t i = 0; i < 10; ++i) dst[i]->Local(n).val()(p, ke) = v[i];
                }
            }
            mesh.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), zero.Local(n).val(),
                                        zero.Local(n).val());
        }
        for (auto* x : dst) x->UpdateDevice();
    }

    void Run(Real c_ip, Real dt)
    {
        bl::AtmPhyBlDgmVDiff vdiff(mesh, {c_ip});
        vdiff.CalcTendency({tu, tv, tt, {&t1, &t2}}, {DDENS, MOMX, MOMY, PT, DENS_hyd, {&Q1, &Q2}}, Nu, Kh, dt);
        for (auto* x : {&tu, &tv, &tt, &t1, &t2}) x->UpdateHost();
    }

    //! The values of a field in the column (ij, ke2d) from the bottom.
    std::vector<Real> Column(const MeshField3D& f, int n, size_t ij, size_t ke2d) const
    {
        const size_t ne2d = static_cast<size_t>(mesh.LocalMesh(n).Ne2D());
        std::vector<Real> r;
        for (size_t kz = 0; kz < static_cast<size_t>(nez); ++kz) {
            for (size_t k = 0; k < Nv(); ++k) r.push_back(f.Local(n).val()(ij + Nh2() * k, ke2d + ne2d * kz));
        }
        return r;
    }

    template <typename F>
    void ForEachColumn(F&& f) const
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke2d = 0; ke2d < static_cast<size_t>(mesh.LocalMesh(n).Ne2D()); ++ke2d) {
                for (size_t ij = 0; ij < Nh2(); ++ij) f(n, ij, ke2d);
            }
        }
    }
};

//! The solution of the dense system a x = b (column-major), by the Gaussian elimination with partial pivoting.
std::vector<Real> SolveDense(std::vector<Real> a, std::vector<Real> b)
{
    const size_t n = b.size();
    for (size_t k = 0; k < n; ++k) {
        size_t ip = k;
        for (size_t i = k + 1; i < n; ++i) {
            if (std::abs(a[i + n * k]) > std::abs(a[ip + n * k])) ip = i;
        }
        for (size_t j = 0; j < n; ++j) std::swap(a[k + n * j], a[ip + n * j]);
        std::swap(b[k], b[ip]);
        for (size_t i = k + 1; i < n; ++i) {
            const Real l = a[i + n * k] / a[k + n * k];
            for (size_t j = k; j < n; ++j) a[i + n * j] -= l * a[k + n * j];
            b[i] -= l * b[k];
        }
    }
    for (size_t k = n; k-- > 0;) {
        for (size_t j = k + 1; j < n; ++j) b[k] -= a[k + n * j] * b[j];
        b[k] /= a[k + n * k];
    }
    return b;
}

//! X^{n+1} of a column from the weak form: for all the test functions v, with mu = rho K,
//!   int v G (X^{n+1} - X^n) + dt a(v, X^{n+1} / rho) = 0,
//!   a(v, q) = int mu/G v' q' - sum_faces ( {mu/G v'} [q] + [v] {mu/G q'} - sigma [v] [q] ).
std::vector<Real> DenseStep(const LineElement& line, size_t nez, const std::vector<Real>& x,
                            const std::vector<Real>& rho, const std::vector<Real>& K, const std::vector<Real>& G,
                            Real c_ip, Real dt)
{
    const size_t nv = static_cast<size_t>(line.Np()), n = x.size();
    const Real jac = 0.5 * kH / static_cast<Real>(nez);
    std::vector<Real> S(n * n, 0.0), b(n, 0.0);
    for (size_t kz = 0; kz < nez; ++kz) {
        const size_t o = nv * kz;
        for (size_t i = 0; i < nv; ++i) {
            for (size_t j = 0; j < nv; ++j) {
                const Real m = jac * line.M()(i, j) * G[o + j];
                S[o + i + n * (o + j)] += m;
                b[o + i] += m * x[o + j];
                for (size_t q = 0; q < nv; ++q) {
                    S[o + i + n * (o + j)] += dt * line.IntWeightLgl()(q) / jac * rho[o + q] * K[o + q] / G[o + q] *
                                              line.Dx1()(q, i) * line.Dx1()(q, j) / rho[o + j];
                }
            }
        }
    }
    for (size_t kz = 0; kz + 1 < nez; ++kz) {
        // the jump (lower - upper) and the mean flux as functionals of the 2 nv nodal values
        const size_t o = nv * kz, a = o + nv - 1, c = o + nv;
        std::vector<Real> jump(2 * nv, 0.0), flux(2 * nv);
        jump[nv - 1] = 1.0;
        jump[nv] = -1.0;
        for (size_t j = 0; j < nv; ++j) {
            flux[j] = 0.5 * rho[a] * K[a] / G[a] * line.Dx1()(nv - 1, j) / jac;
            flux[nv + j] = 0.5 * rho[c] * K[c] / G[c] * line.Dx1()(0, j) / jac;
        }
        const Real sigma = c_ip * static_cast<Real>(nv * nv) * std::max(rho[a] * K[a], rho[c] * K[c]);
        for (size_t i = 0; i < 2 * nv; ++i) {
            for (size_t j = 0; j < 2 * nv; ++j) {
                S[o + i + n * (o + j)] +=
                    dt * (sigma * jump[i] * jump[j] - flux[i] * jump[j] - jump[i] * flux[j]) / rho[o + j];
            }
        }
    }
    return SolveDense(std::move(S), std::move(b));
}

void TestRandom(int porder_v, int nez, Real c_ip)
{
    Case t(porder_v, nez);
    unsigned s = 12345u;
    const auto rnd = [&](Real lo, Real hi) {
        s = s * 1664525u + 1013904223u;
        return lo + (hi - lo) * static_cast<Real>(s >> 8) / static_cast<Real>(1u << 24);
    };
    t.Set([&](Real* v, Real z) {
        v[0] = std::exp(-z / 8000.0) * rnd(0.9, 1.1);
        v[1] = 1.0;
        v[2] = rnd(-10.0, 10.0);
        v[3] = rnd(-1.0, 5.0);
        v[4] = 300.0 + rnd(-5.0, 5.0);
        v[5] = rnd(0.0, 0.02);
        v[6] = rnd(0.0, 1.0);
        v[7] = std::max(rnd(-20.0, 100.0), 0.0);
        v[8] = std::max(rnd(-20.0, 100.0), 0.0);
        v[9] = rnd(0.5, 1.2);
    });
    const Real dt = 180.0;
    t.Run(c_ip, dt);

    const LineElement line(porder_v, false);
    const size_t nv = t.Nv();
    const MeshField3D* const q[5] = {&t.MOMX, &t.MOMY, &t.PT, &t.Q1, &t.Q2};
    const MeshField3D* const tend[5] = {&t.tu, &t.tv, &t.tt, &t.t1, &t.t2};
    Real err = 0.0, mass = 0.0, tmax = 0.0;
    t.ForEachColumn([&](int n, size_t ij, size_t ke2d) {
        const auto G = t.Column(t.GsqrtV, n, ij, ke2d);
        std::vector<Real> rho = t.Column(t.DDENS, n, ij, ke2d);
        for (auto& r : rho) r += 1.0;
        // all the conservations; the dense solution for a part of the columns
        const bool dense = (ij + 3 * ke2d + 5 * static_cast<size_t>(n)) % 7 == 0;
        for (size_t iv = 0; iv < 5; ++iv) {
            auto x = t.Column(*q[iv], n, ij, ke2d);
            if (iv >= 2) {
                for (size_t k = 0; k < x.size(); ++k) x[k] *= rho[k];
            }
            const auto y = t.Column(*tend[iv], n, ij, ke2d);
            Real sum = 0.0, sum_abs = 0.0, xmax = 0.0;
            for (size_t k = 0; k < x.size(); ++k) {
                const Real w = line.IntWeightLgl()(k % nv) * G[k];
                sum += w * y[k];
                sum_abs += w * std::abs(x[k]) / dt;
                xmax = std::max(xmax, std::abs(x[k]));
                tmax = std::max(tmax, std::abs(y[k]) * dt / xmax);
            }
            mass = std::max(mass, std::abs(sum) / sum_abs);
            if (!dense) continue;
            const auto K = t.Column(iv < 2 ? t.Nu : t.Kh, n, ij, ke2d);
            const auto x1 = DenseStep(line, static_cast<size_t>(t.nez), x, rho, K, G, c_ip, dt);
            for (size_t k = 0; k < x.size(); ++k) err = std::max(err, std::abs(x[k] + dt * y[k] - x1[k]) / xmax);
        }
    });
    std::ostringstream w;
    w << "random, Nnode_v = " << nv << ", NeZ = " << nez << ", C_IP = " << c_ip << ": ";
    // the rounding errors are multiplied by the condition number, up to 1e7 for Nnode_v = 12
    Check(tmax > 1e-3 && err < 2e-9, w.str() + "the dense system " + Str(err));
    Check(mass < 2e-10, w.str() + "conservation " + Str(mass));
}

//! The relative error of the decay of cos(pi z / H) in a step.
Real DecayError(int porder_v, int nez, Real c_ip)
{
    const Real pi = std::acos(-1.0), K = 100.0, G = 0.7, dt = 180.0;
    Case t(porder_v, nez);
    t.Set([&](Real* v, Real z) {
        const Real c = std::cos(pi * z / kH);
        const Real val[10] = {0.8, 1.0, c, 2.0 * c, c, c, c, K, 0.5 * K, G};
        std::copy(val, val + 10, v);
    });
    t.Run(c_ip, dt);
    const Real rate = std::pow(pi / (G * kH), 2);
    Real err = 0.0;
    const MeshField3D* const x[5] = {&t.MOMX, &t.MOMY, &t.PT, &t.Q1, &t.Q2};
    const MeshField3D* const y[5] = {&t.tu, &t.tv, &t.tt, &t.t1, &t.t2};
    t.ForEachColumn([&](int n, size_t ij, size_t ke2d) {
        for (size_t iv = 0; iv < 5; ++iv) {
            const Real a = dt * rate * (iv < 2 ? K : 0.5 * K), amp = (iv == 1 ? 2.0 : iv < 2 ? 1.0 : 0.8);
            const auto q = t.Column(*x[iv], n, ij, ke2d), r = t.Column(*y[iv], n, ij, ke2d);
            for (size_t k = 0; k < q.size(); ++k) {
                const Real ex = -a / (1.0 + a) / dt * q[k] * (iv < 2 ? 1.0 : 0.8);
                err = std::max(err, std::abs(r[k] - ex) / (a / (1.0 + a) / dt * amp));
            }
        }
    });
    return err;
}

void TestLinear()
{
    const int nez = 12;
    Case t(7, nez);
    const auto run = [&](Real K, Real dt) {
        t.Set([&](Real* v, Real z) {
            const Real q = z / kH;
            const Real val[10] = {1.0, 1.0, q, -q, q, q, 1.0, K, K, 1.0};
            std::copy(val, val + 10, v);
        });
        t.Run(1.0, dt);
    };
    run(1.0, 1.0e-3);  // short: the effect of the bounds spreads by a fraction per element
    Real inner = 0.0, wall = 0.0, uniform = 0.0;
    t.ForEachColumn([&](int n, size_t ij, size_t ke2d) {
        for (const MeshField3D* f : {&t.tu, &t.tv, &t.tt, &t.t1}) {
            const auto y = t.Column(*f, n, ij, ke2d);
            for (size_t k = 0; k < y.size(); ++k) {
                Real& m = k >= 5 * t.Nv() && k < 7 * t.Nv() ? inner : wall;
                m = std::max(m, std::abs(y[k]));
            }
        }
        for (const Real y : t.Column(t.t2, n, ij, ke2d)) uniform = std::max(uniform, std::abs(y));
    });
    Check(wall > 1e-5 && inner < 1e-9 * wall,
          "linear profile, far from the bounds: " + Str(inner) + " of " + Str(wall));
    Check(uniform < 1e-12, "uniform profile " + Str(uniform));
    run(0.0, 1.0);
    Real none = 0.0;
    t.ForEachColumn([&](int n, size_t ij, size_t ke2d) {
        for (const MeshField3D* f : {&t.tu, &t.tv, &t.tt, &t.t1, &t.t2}) {
            for (const Real y : t.Column(*f, n, ij, ke2d)) none = std::max(none, std::abs(y));
        }
    });
    Check(none == 0.0, "no diffusion for Nu = Kh = 0");
}

template <typename F>
void CheckThrows(F&& f, const std::string& what)
{
    bool thrown = false;
    try {
        f();
    } catch (const std::invalid_argument&) {
        thrown = true;
    }
    Check(thrown, "invalid_argument: " + what);
}

void TestErrors()
{
    Case t(2, 2), other(2, 2);
    bl::AtmPhyBlDgmVDiff vdiff(t.mesh, {});
    const bl::BlVDiffInput in{t.DDENS, t.MOMX, t.MOMY, t.PT, t.DENS_hyd, {&t.Q1}};
    CheckThrows([&] { vdiff.CalcTendency({t.tu, t.tv, t.tt, {&t.t1}}, in, t.Nu, t.Kh, 0.0); }, "dt = 0");
    CheckThrows([&] { vdiff.CalcTendency({t.tu, t.tv, t.tt, {}}, in, t.Nu, t.Kh, 1.0); }, "the number of tracers");
    CheckThrows([&] { vdiff.CalcTendency({t.tu, t.tv, t.tt, {&t.t1}}, in, other.Nu, t.Kh, 1.0); }, "another mesh");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_vdiff_cpp", argc, argv, [] {
        for (int p = 1; p <= 11; ++p) TestRandom(p, 4, 1.0);
        TestRandom(7, 1, 1.0);
        TestRandom(7, 2, 0.01);
        TestRandom(3, 6, 0.01);
        for (const Real c_ip : {0.01, 1.0}) {
            const Real e2 = DecayError(3, 2, c_ip), e4 = DecayError(3, 4, c_ip), e8 = DecayError(3, 8, c_ip);
            Check(e2 > 4.0 * e4 && e4 > 4.0 * e8 && e8 < 1e-3,
                  "decay, p = 3, C_IP = " + Str(c_ip) + ": " + Str(e2) + ", " + Str(e4) + ", " + Str(e8));
            const Real e = DecayError(7, 4, c_ip);
            Check(e < 1e-7, "decay, p = 7, C_IP = " + Str(c_ip) + ": " + Str(e));
        }
        TestLinear();
        TestErrors();
    });
}
