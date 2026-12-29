/*
 * @par Description
 * Unit test of the coordinate conversions of the cubed sphere and of the
 * geographic coordinate (FElib/src_cpp/common/scale_cubedsphere_coord_cnv.hpp,
 * scale_geographic_coord_cnv.hpp). The references do not use the formulas under
 * test: the vectors and the metrics are compared with the numerical Jacobian of
 * the Cartesian position, whose panels are checked with their centers and edges.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "common/scale_polynomial.hpp"
#include "cpp_test_harness.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using namespace FElib::test;
using namespace FElib::common;
namespace geo = FElib::common::geographic_coord_cnv;
using geo::Vec3;
using Real = double;

namespace {

const Real PI = Const().PI;
const Real R = Const().RADIUS;

Real Dist(const Vec3& a, const Vec3& b)
{
    return std::sqrt((a.v1 - b.v1) * (a.v1 - b.v1) + (a.v2 - b.v2) * (a.v2 - b.v2) + (a.v3 - b.v3) * (a.v3 - b.v3));
}
Real Dot(const Vec3& a, const Vec3& b) { return a.v1 * b.v1 + a.v2 * b.v2 + a.v3 * b.v3; }

//! Angles over a panel including the edges. n even: without the center (the poles).
std::vector<Real> Angles(int n)
{
    std::vector<Real> a(n);
    for (int i = 0; i < n; ++i) a[i] = -0.25 * PI + 0.5 * PI * i / (n - 1);
    return a;
}

//! d(position)/d(alpha) (dir = 0) or d(beta) (dir = 1): 6th-order central difference.
Vec3 Jac(const CubedSphereCoordCnv& c, Real a, Real b, Real gam, int dir)
{
    const Real h = 5.0e-3, w[3] = {45.0 / 60.0, -9.0 / 60.0, 1.0 / 60.0};
    Vec3 d{0.0, 0.0, 0.0};
    for (int k = 1; k <= 3; ++k) {
        const Real da = dir == 0 ? k * h : 0.0, db = dir == 1 ? k * h : 0.0;
        const Vec3 p = c.CS2CartPos(a + da, b + db, gam), m = c.CS2CartPos(a - da, b - db, gam);
        d.v1 += w[k - 1] * (p.v1 - m.v1) / h;
        d.v2 += w[k - 1] * (p.v2 - m.v2) / h;
        d.v3 += w[k - 1] * (p.v3 - m.v3) / h;
    }
    return d;
}

void TestGeographic()
{
    std::cout << "geographic coordinate\n";
    Real e_pos = 0.0, e_vec = 0.0, e_unit = 0.0;
    for (Real lon = -3.1; lon < 3.14; lon += 0.31) {
        for (Real lat = -1.5; lat < 1.51; lat += 0.25) {
            const Vec3 g{lon, lat, 2.0};
            const Vec3 x = geo::GeoToOrthPos(g);
            e_pos = std::max(e_pos, Dist(geo::OrthToGeoPos(x, PI), g));
            const Vec3 v{0.3, -1.2, 0.7};
            const Vec3 vo = geo::GeoToOrthVec(v, g);
            e_vec = std::max(e_vec, Dist(geo::OrthToGeoVec(vo, g), v));
            // radial, eastward and northward unit vectors
            e_unit = std::max({e_unit, std::abs(Dot(vo, x) / 2.0 - v.v3),
                               std::abs(-std::sin(lon) * vo.v1 + std::cos(lon) * vo.v2 - v.v1),
                               std::abs(Dot(vo, vo) - Dot(v, v))});
        }
    }
    Check(e_pos < 1.0e-13, "position: round trip");
    Check(e_vec < 1.0e-14, "vector: round trip");
    Check(e_unit < 1.0e-14, "vector: radial and eastward components, norm");

    Check(geo::OrthToGeoPos({0.0, 2.0, 0.0}, PI).v1 == 0.5 * PI, "x = 0, y > 0: lon = PI/2");
    Check(geo::OrthToGeoPos({0.0, -2.0, 0.0}, PI).v1 == -0.5 * PI, "x = 0, y < 0: lon = -PI/2");
    Check(geo::OrthToGeoPos({-2.0, 0.0, 0.0}, PI).v1 == PI, "x < 0, y = 0: lon = PI");
    const Vec3 np = geo::OrthToGeoPos({0.0, 0.0, 2.0}, PI);
    Check(np.v1 == 0.0 && np.v2 == std::asin(1.0) && np.v3 == 2.0, "north pole: lon = 0");

    const Real q = 0.5 * PI;
    Check(Dist(geo::RotateX({0, 1, 0}, q), {0, 0, 1}) < 1e-15, "RotateX: y to z");
    Check(Dist(geo::RotateY({0, 0, 1}, q), {1, 0, 0}) < 1e-15, "RotateY: z to x");
    Check(Dist(geo::RotateZ({1, 0, 0}, q), {0, 1, 0}) < 1e-15, "RotateZ: x to y");
}

void TestPositions()
{
    std::cout << "positions on the panels\n";
    const Vec3 center[6] = {{R, 0, 0}, {0, R, 0}, {-R, 0, 0}, {0, -R, 0}, {0, 0, R}, {0, 0, -R}};
    const Real lon_c[4] = {0.0, 0.5 * PI, PI, 1.5 * PI};
    const Real q = 0.25 * PI;
    for (int panel = 0; panel < 6; ++panel) {
        const CubedSphereCoordCnv c(panel);
        const std::string s = "panel " + std::to_string(panel) + ": ";
        Check(Dist(c.CS2CartPos(0.0, 0.0, 1.0), center[panel]) == 0.0, s + "center");
        const Vec2 ll = c.CS2LonLatPos(0.0, 0.0, 1.0);
        Check(panel < 4 ? (ll.v1 == lon_c[panel] && ll.v2 == 0.0) : std::abs(ll.v2) == std::asin(1.0),
              s + "lon, lat of the center");

        Real e_ll = 0.0, e_rt = 0.0, e_neg = 0.0, e_gam = 0.0;
        bool range = true;
        for (const Real a : Angles(12)) {
            for (const Real b : Angles(12)) {
                const Vec2 p = c.CS2LonLatPos(a, b, 1.1);
                e_ll = std::max(e_ll, Dist(geo::GeoToOrthPos({p.v1, p.v2, 1.1 * R}), c.CS2CartPos(a, b, 1.1)) / R);
                range = range && p.v1 >= 0.0 && p.v1 <= 2.0 * PI;
                const Vec2 r = c.LonLat2CSPos(p.v1, p.v2);
                e_rt = std::max({e_rt, std::abs(r.v1 - a), std::abs(r.v2 - b)});
                // lon in [-PI, PI] is accepted too
                const Vec2 n = c.LonLat2CSPos(p.v1 > PI ? p.v1 - 2.0 * PI : p.v1, p.v2);
                e_neg = std::max({e_neg, std::abs(n.v1 - a), std::abs(n.v2 - b)});
                const Vec2 g = c.CS2LonLatPos(a, b, 1.0);
                e_gam = std::max({e_gam, std::abs(g.v1 - p.v1), std::abs(g.v2 - p.v2)});
            }
        }
        Check(e_ll < 1.0e-14, s + "(lon, lat) and the Cartesian position are the same point");
        Check(range, s + "lon in [0, 2PI]");
        Check(e_rt < 1.0e-14, s + "round trip of the position");
        Check(e_neg < 1.0e-14, s + "round trip with lon in [-PI, PI]");
        Check(e_gam < 1.0e-14, s + "(lon, lat) does not depend on gam");
    }
    // The points of the shared edges, from both panels
    const CubedSphereCoordCnv c0(0), c1(1), c2(2), c3(3), c4(4), c5(5);
    Real e = 0.0;
    for (const Real t : Angles(9)) {
        for (int i = 0; i < 4; ++i) {
            const CubedSphereCoordCnv w(i), east((i + 1) % 4);
            e = std::max(e, Dist(w.CS2CartPos(q, t, 1.0), east.CS2CartPos(-q, t, 1.0)));
        }
        const Vec3 north[4] = {c4.CS2CartPos(t, -q, 1.0), c4.CS2CartPos(q, t, 1.0), c4.CS2CartPos(-t, q, 1.0),
                               c4.CS2CartPos(-q, -t, 1.0)};
        const Vec3 south[4] = {c5.CS2CartPos(t, q, 1.0), c5.CS2CartPos(q, -t, 1.0), c5.CS2CartPos(-t, -q, 1.0),
                               c5.CS2CartPos(-q, t, 1.0)};
        const CubedSphereCoordCnv* eq[4] = {&c0, &c1, &c2, &c3};
        for (int i = 0; i < 4; ++i) {
            e = std::max({e, Dist(eq[i]->CS2CartPos(t, q, 1.0), north[i]), Dist(eq[i]->CS2CartPos(t, -q, 1.0), south[i])});
        }
    }
    Check(e < 1.0e-14 * R, "the 12 shared edges are the same points on both panels");

    // A point just outside of the western edge of panel 0 by a rounding error
    const Real lon = std::nextafter(1.75 * PI, 0.0);
    Check(std::abs(c0.LonLat2CSPos(lon, 0.1).v1 + q) < 1.0e-14, "panel 0: lon slightly smaller than 7PI/4");
}

void TestVectorsAndMetrics()
{
    std::cout << "vectors and metrics\n";
    const Real gam = 1.05, r = R * gam;
    const Vec2 v{1.7e-6, -0.9e-6};
    for (int panel = 0; panel < 6; ++panel) {
        const CubedSphereCoordCnv c(panel);
        Real e_ll = 0.0, e_ll2 = 0.0, e_inv = 0.0, e_inv2 = 0.0, e_cart = 0.0, e_orth = 0.0, e_orth_inv = 0.0;
        Real e_G = 0.0, e_I = 0.0, e_J = 0.0;
        for (const Real a : Angles(8)) {
            for (const Real b : Angles(8)) {
                const Vec3 ea = Jac(c, a, b, gam, 0), eb = Jac(c, a, b, gam, 1);
                const Vec3 x{ea.v1 * v.v1 + eb.v1 * v.v2, ea.v2 * v.v1 + eb.v2 * v.v2, ea.v3 * v.v1 + eb.v3 * v.v2};
                const Real vabs = std::sqrt(Dot(x, x)), wabs = 1.7e-6;

                const Vec2 ll = c.CS2LonLatPos(a, b, gam);
                const Vec3 ref = geo::OrthToGeoVec(x, {ll.v1, ll.v2, r});
                const Vec2 u = c.CS2LonLatVec(a, b, gam, v), u2 = c.CS2LonLatVec(a, b, gam, v, ll.v2);
                e_ll = std::max({e_ll, std::abs(u.v1 - ref.v1) / vabs, std::abs(u.v2 - ref.v2) / vabs});
                e_ll2 = std::max({e_ll2, std::abs(u2.v1 - u.v1) / vabs, std::abs(u2.v2 - u.v2) / vabs});
                const Vec2 w = c.LonLat2CSVec(a, b, gam, u), w2 = c.LonLat2CSVec(a, b, gam, u, ll.v2);
                e_inv = std::max({e_inv, std::abs(w.v1 - v.v1) / wabs, std::abs(w.v2 - v.v2) / wabs});
                e_inv2 = std::max({e_inv2, std::abs(w2.v1 - v.v1) / wabs, std::abs(w2.v2 - v.v2) / wabs});
                const Vec2 wc = c.Cart2CSVec(a, b, gam, x);
                e_cart = std::max({e_cart, std::abs(wc.v1 - v.v1) / wabs, std::abs(wc.v2 - v.v2) / wabs});

                // Second vector of the local orthogonal basis: along eb
                const Vec2 o = CS2LocalOrthVecAlpha(a, b, r, v);
                const Real o2 = Dot(x, eb) / std::sqrt(Dot(eb, eb));
                e_orth = std::max({e_orth, std::abs(o.v2 - o2) / vabs,
                                   std::abs(std::sqrt(o.v1 * o.v1 + o.v2 * o.v2) - vabs) / vabs});
                const Vec2 oi = LocalOrth2CSVecAlpha(a, b, r, o);
                e_orth_inv = std::max({e_orth_inv, std::abs(oi.v1 - v.v1) / wabs, std::abs(oi.v2 - v.v2) / wabs});

                const CubedSphereMetric m = CubedSphereGetMetric(a, b, r);
                const Real g[2][2] = {{Dot(ea, ea), Dot(ea, eb)}, {Dot(eb, ea), Dot(eb, eb)}};
                for (int i = 0; i < 2; ++i) {
                    for (int j = 0; j < 2; ++j) {
                        e_G = std::max(e_G, std::abs(m.G_ij[i][j] - g[i][j]) / (r * r));
                        const Real id = m.G_ij[i][0] * m.GIJ[0][j] + m.G_ij[i][1] * m.GIJ[1][j];
                        e_I = std::max(e_I, std::abs(id - (i == j ? 1.0 : 0.0)));
                    }
                }
                e_J = std::max(e_J, std::abs(m.Gsqrt - std::sqrt(g[0][0] * g[1][1] - g[0][1] * g[1][0])) / (r * r));
            }
        }
        const std::string s = "panel " + std::to_string(panel) + ": ";
        const Real tol_fd = 1.0e-11, tol = 1.0e-13;  // with and without the numerical Jacobian
        Check(e_ll < tol_fd, s + "vector to (lon, lat)");
        Check(e_ll2 < tol, s + "vector to (lon, lat), with lat given");
        Check(e_inv < tol, s + "vector from (lon, lat)");
        Check(e_inv2 < tol, s + "vector from (lon, lat), with lat given");
        Check(e_cart < tol_fd, s + "vector from the Cartesian components");
        Check(e_orth < tol_fd, s + "vector to the local orthogonal basis");
        Check(e_orth_inv < tol, s + "vector from the local orthogonal basis");
        Check(e_G < tol_fd, s + "G_ij");
        Check(e_I < tol, s + "G_ij GIJ = I");
        Check(e_J < tol_fd, s + "Gsqrt");
    }

    for (int panel = 4; panel < 6; ++panel) {
        const CubedSphereCoordCnv c(panel);
        // A uniform flow across the pole, at the pole and around it (within rounding errors and farther)
        const Vec3 w{30.0, -20.0, 0.0};
        Real err = 0.0, err_ll = 0.0;
        for (const Real d : {0.0, 1.0e-17, 1.0e-10, 1.0e-3}) {
            for (int k = 0; k < 8; ++k) {
                const Real a = d * std::cos(0.25 * PI * k + 0.1), b = d * std::sin(0.25 * PI * k + 0.1);
                const Vec2 ll = c.CS2LonLatPos(a, b, 1.0);
                const Vec3 g = geo::OrthToGeoVec(w, {ll.v1, ll.v2, R});
                const Vec2 x = c.Cart2CSVec(a, b, 1.0, w);
                for (const Vec2& y : {c.LonLat2CSVec(a, b, 1.0, {g.v1, g.v2}),
                                      c.LonLat2CSVec(a, b, 1.0, {g.v1, g.v2}, ll.v2)}) {
                    err = std::max({err, std::abs(y.v1 - x.v1) * R / 30.0, std::abs(y.v2 - x.v2) * R / 30.0});
                }
                for (const Vec2& y : {c.CS2LonLatVec(a, b, 1.0, x), c.CS2LonLatVec(a, b, 1.0, x, ll.v2)}) {
                    err_ll = std::max({err_ll, std::abs(y.v1 - g.v1) / 30.0, std::abs(y.v2 - g.v2) / 30.0});
                }
            }
        }
        std::cout << "  panel " << panel << ": max error around the pole " << err << ", " << err_ll << "\n";
        Check(err < 1.0e-8, "panel " + std::to_string(panel) + ": vector from (lon, lat) at and around the pole");
        Check(err_ll < 1.0e-8, "panel " + std::to_string(panel) + ": vector to (lon, lat) at and around the pole");
    }

    const auto x = polynomial::GenGaussLegendrePt(20), w = polynomial::GenGaussLegendrePtIntWeight(20);
    Real area = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (std::size_t j = 0; j < x.size(); ++j) {
            area += w[i] * w[j] * CubedSphereGetMetric(0.25 * PI * x[i], 0.25 * PI * x[j], R).Gsqrt;
        }
    }
    area *= 6.0 * (0.25 * PI) * (0.25 * PI);
    Check(std::abs(area / (4.0 * PI * R * R) - 1.0) < 1.0e-13, "area of the sphere");
}

void TestKernel()
{
    std::cout << "in a kernel\n";
    const auto ang = Angles(8);
    const std::size_t n = ang.size(), nout = 11;
    FElib::utility::DualArray<Real> a(n), out(n * n * nout);
    for (std::size_t i = 0; i < n; ++i) a.HostData()[i] = ang[i];
    a.UpdateDevice();
    const auto eval = [](const CubedSphereCoordCnv& c, Real al, Real be, Real R_, Real* o) {
        const Vec2 ll = c.CS2LonLatPos(al, be, 1.0), cs = c.LonLat2CSPos(ll.v1, ll.v2);
        const Vec2 u = c.CS2LonLatVec(al, be, 1.0, {1.0e-6, 2.0e-6}), w = c.LonLat2CSVec(al, be, 1.0, {3.0, 4.0}, ll.v2);
        const Vec2 q = LocalOrth2CSVecAlpha(al, be, R_, {1.0, 2.0});
        o[0] = ll.v1, o[1] = ll.v2, o[2] = cs.v1, o[3] = cs.v2, o[4] = u.v1, o[5] = u.v2;
        o[6] = w.v1 * R_, o[7] = w.v2 * R_, o[8] = q.v1 * R_, o[9] = q.v2 * R_;
        o[10] = CubedSphereGetMetric(al, be, 1.0).Gsqrt;
    };
    for (int panel = 0; panel < 6; ++panel) {
        const CubedSphereCoordCnv c(panel);
        const Real R_ = R;
        const auto av = a.DeviceView<1>(n);
        const auto ov = out.DeviceView<3>(nout, n, n);
        FElib::utility::ParallelFor(n, n, [=](std::size_t i, std::size_t j) { eval(c, av(i), av(j), R_, &ov(0, i, j)); });
        out.UpdateHost();
        const auto oh = out.HostView<3>(nout, n, n);
        Real e = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                Real ref[11];
                eval(c, ang[i], ang[j], R, ref);
                for (std::size_t k = 0; k < nout; ++k) e = std::max(e, std::abs(oh(k, i, j) - ref[k]));
            }
        }
        Check(e < 5.0e-14, "panel " + std::to_string(panel) + ": the same values as on the host");
    }
}

}  // namespace

int main()
{
    return RunTestMain("test_cubedsphere_coord_cnv_cpp", [] {
        TestGeographic();
        TestPositions();
        TestVectorsAndMetrics();
        TestKernel();
        CheckThrows([] { CubedSphereCoordCnv(-1); }, "panelID = -1");
        CheckThrows([] { CubedSphereCoordCnv(6); }, "panelID = 6");
    });
}
