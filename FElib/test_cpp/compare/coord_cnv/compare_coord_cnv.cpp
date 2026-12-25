/*
 * @par Description
 * Comparison with the Fortran version of the coordinate conversions of the
 * cubed sphere and the geographic coordinate, and of the Coriolis parameter
 * (common/scale_cubedsphere_coord_cnv.hpp, scale_geographic_coord_cnv.hpp,
 * scale_coriolis_param.hpp), with a C++ main program. The points are the grid of
 * the angles over each panel with the edges and the center (the pole on the last
 * two panels), with gam and the vectors varying from point to point.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_coriolis_param.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "cpp_test_harness.hpp"

extern "C" {
void felib_cmp_cnv_f_panel(int panelID, int Np, const double* alpha, const double* beta, const double* gam,
                           const double* radius, const double* vcs, const double* vll, const double* vcart, double* out,
                           int* ok);
void felib_cmp_cnv_f_lonlat2cspos(int panelID, int Np, const double* lon, const double* lat, double* out);
void felib_cmp_cnv_f_geo(int Np, const double* orth_p, const double* vec, double angle, double f0, double beta,
                         double y0, double* out);
}

using namespace FElib::test;
using namespace FElib::common;
namespace geo = FElib::common::geographic_coord_cnv;

namespace {

constexpr double kTol = 1.0e-14;  //< relative to the largest |value| of the Fortran result of the group

using Columns = std::vector<double>;  // (Np, ncol)

//! Compares the columns [c0, c1), which have the same dimension.
void CheckColumns(const Columns& f, const Columns& c, std::size_t np, int c0, int c1, const std::string& what)
{
    double amax = 0.0, diff = 0.0;
    bool finite = true;
    for (std::size_t i = np * c0; i < np * c1; ++i) {
        finite = finite && std::isfinite(f[i]) && std::isfinite(c[i]);
        amax = std::max(amax, std::abs(f[i]));
        diff = std::max(diff, std::abs(f[i] - c[i]));
    }
    std::cout << "    " << what << ": max |Fortran| " << amax << ", max |difference| " << diff << "\n";
    Check(finite && diff <= kTol * amax, what);
}

void ComparePanel(int panel)
{
    constexpr int n = 17, ncol = 30;  // odd: with the center
    const std::size_t np = n * n;
    const double PI = Const().PI, R = Const().RADIUS;
    std::vector<double> al(np), be(np), gam(np), rad(np, 1.02 * R), vcs(2 * np), vll(2 * np), vc(3 * np);
    for (std::size_t p = 0; p < np; ++p) {
        al[p] = -0.25 * PI + 0.5 * PI * static_cast<double>(p % n) / (n - 1);
        be[p] = -0.25 * PI + 0.5 * PI * static_cast<double>(p / n) / (n - 1);
        gam[p] = 1.0 + 0.01 * std::sin(1.0 * p);
        vcs[p] = 5.0e-6 * std::sin(2.0 * p + 1.0), vcs[p + np] = 5.0e-6 * std::cos(3.0 * p);
        vll[p] = 30.0 * std::sin(4.0 * p + 2.0), vll[p + np] = 30.0 * std::cos(5.0 * p);
        for (std::size_t d = 0; d < 3; ++d) vc[p + np * d] = 30.0 * std::sin((6.0 + d) * p + 1.0);
    }
    Columns f(np * ncol), c(np * ncol);
    int ok = 0;
    felib_cmp_cnv_f_panel(panel + 1, static_cast<int>(np), al.data(), be.data(), gam.data(), rad.data(), vcs.data(),
                          vll.data(), vc.data(), f.data(), &ok);
    Check(ok == 1, "RP of FElib (Fortran) is double");

    const CubedSphereCoordCnv cnv(panel);
    for (std::size_t p = 0; p < np; ++p) {
        const Vec2 v{vcs[p], vcs[p + np]}, u{vll[p], vll[p + np]};
        const Vec2 ll = cnv.CS2LonLatPos(al[p], be[p], gam[p]);
        std::size_t col = 0;
        const auto put = [&](double x) { c[p + np * col++] = x; };
        const auto put2 = [&](const Vec2& x) { put(x.v1), put(x.v2); };
        put2(ll);
        put2(cnv.LonLat2CSPos(ll.v1, ll.v2));
        put2(cnv.CS2LonLatVec(al[p], be[p], gam[p], v));
        put2(cnv.CS2LonLatVec(al[p], be[p], gam[p], v, ll.v2));
        put2(cnv.LonLat2CSVec(al[p], be[p], gam[p], u));
        put2(cnv.LonLat2CSVec(al[p], be[p], gam[p], u, ll.v2));
        const auto x = cnv.CS2CartPos(al[p], be[p], gam[p]);
        put(x.v1), put(x.v2), put(x.v3);
        put2(cnv.Cart2CSVec(al[p], be[p], gam[p], {vc[p], vc[p + np], vc[p + 2 * np]}));
        put2(CS2LocalOrthVecAlpha(al[p], be[p], rad[p], v));
        put2(LocalOrth2CSVecAlpha(al[p], be[p], rad[p], u));
        const auto m = CubedSphereGetMetric(al[p], be[p], rad[p]);
        for (int j = 0; j < 2; ++j) put(m.G_ij[0][j]), put(m.G_ij[1][j]);
        for (int j = 0; j < 2; ++j) put(m.GIJ[0][j]), put(m.GIJ[1][j]);
        put(m.Gsqrt);
    }
    // The pole: the conversion from (lon, lat) is not defined there (division by cos(lat) = 0), and is left out
    // so that its huge values do not hide the differences at the other nodes.
    if (panel >= 4) {
        const std::size_t p = np / 2;
        for (std::size_t col = 8; col < 12; ++col) f[p + np * col] = c[p + np * col] = 0.0;
    }
    const std::string s = "panel " + std::to_string(panel) + ": ";
    CheckColumns(f, c, np, 0, 2, s + "CS2LonLatPos");
    CheckColumns(f, c, np, 2, 4, s + "LonLat2CSPos");
    CheckColumns(f, c, np, 4, 6, s + "CS2LonLatVec");
    CheckColumns(f, c, np, 6, 8, s + "CS2LonLatVec with lat");
    CheckColumns(f, c, np, 8, 10, s + "LonLat2CSVec");
    CheckColumns(f, c, np, 10, 12, s + "LonLat2CSVec with lat");
    CheckColumns(f, c, np, 12, 15, s + "CS2CartPos");
    CheckColumns(f, c, np, 15, 17, s + "Cart2CSVec");
    CheckColumns(f, c, np, 17, 19, s + "CS2LocalOrthVec_alpha");
    CheckColumns(f, c, np, 19, 21, s + "LocalOrth2CSVec_alpha");
    CheckColumns(f, c, np, 21, 25, s + "G_ij");
    CheckColumns(f, c, np, 25, 29, s + "GIJ");
    CheckColumns(f, c, np, 29, 30, s + "Gsqrt");
}

//! Longitudes around 7PI/4 (one rounding error below, equal and above): alpha is around -PI/4 on panel 0.
void CompareWesternBoundary()
{
    const double PI = Const().PI, w = 1.75 * PI;
    const std::vector<double> lon{std::nextafter(w, 0.0), w, std::nextafter(w, 7.0)}, lat(3, 0.1);
    Columns f(6), c(6);
    felib_cmp_cnv_f_lonlat2cspos(1, 3, lon.data(), lat.data(), f.data());
    const CubedSphereCoordCnv cnv(0);
    for (std::size_t p = 0; p < 3; ++p) {
        const Vec2 r = cnv.LonLat2CSPos(lon[p], lat[p]);
        c[p] = r.v1, c[p + 3] = r.v2;
        Check(std::abs(f[p] + 0.25 * PI) < kTol, "panel 0: alpha of Fortran is -PI/4 for a longitude around 7PI/4");
    }
    CheckColumns(f, c, 3, 0, 2, "panel 0: LonLat2CSPos around 7PI/4");
}

void CompareGeographic()
{
    // Points in all the octants, on the axes and on the coordinate planes
    std::vector<geo::Vec3> pts;
    for (int k = -2; k <= 2; ++k) {
        for (int j = -2; j <= 2; ++j) {
            for (int i = -2; i <= 2; ++i) {
                if (i != 0 || j != 0 || k != 0) pts.push_back({1.1 * i, 0.9 * j, 1.3 * k});
            }
        }
    }
    const std::size_t np = pts.size();
    std::vector<double> x(3 * np), v(3 * np);
    for (std::size_t p = 0; p < np; ++p) {
        x[p] = pts[p].v1, x[p + np] = pts[p].v2, x[p + 2 * np] = pts[p].v3;
        for (std::size_t d = 0; d < 3; ++d) v[p + np * d] = std::sin((1.0 + d) * p + 0.5);
    }
    const double angle = 0.7, f0 = 1.0e-4, beta = 2.0e-5, y0 = 0.3;
    Columns f(24 * np), c(24 * np);
    felib_cmp_cnv_f_geo(static_cast<int>(np), x.data(), v.data(), angle, f0, beta, y0, f.data());
    const auto plane = CoriolisParam::Plane(f0, beta, y0), sphere = CoriolisParam::Sphere(), none = CoriolisParam::None();
    for (std::size_t p = 0; p < np; ++p) {
        std::size_t col = 0;
        const auto put = [&](double a) { c[p + np * col++] = a; };
        const auto put3 = [&](const geo::Vec3& a) { put(a.v1), put(a.v2), put(a.v3); };
        const geo::Vec3 vec{v[p], v[p + np], v[p + 2 * np]};
        const geo::Vec3 g = geo::OrthToGeoPos(pts[p], Const().PI);
        put3(g);
        put3(geo::GeoToOrthPos(g));
        put3(geo::OrthToGeoVec(vec, g));
        put3(geo::GeoToOrthVec(vec, g));
        put3(geo::RotateX(pts[p], angle));
        put3(geo::RotateY(pts[p], angle));
        put3(geo::RotateZ(pts[p], angle));
        put(plane(pts[p].v2, g.v2)), put(sphere(pts[p].v2, g.v2)), put(none(pts[p].v2, g.v2));
    }
    const char* name[] = {"orth_to_geo_pos", "geo_to_orth_pos", "orth_to_geo_vec", "geo_to_orth_vec",
                          "rotateX",         "rotateY",         "rotateZ"};
    for (int i = 0; i < 7; ++i) CheckColumns(f, c, np, 3 * i, 3 * i + 3, name[i]);
    CheckColumns(f, c, np, 21, 22, "Coriolis parameter, PLANE");
    CheckColumns(f, c, np, 22, 23, "Coriolis parameter, SPHERE");
    CheckColumns(f, c, np, 23, 24, "Coriolis parameter, NONE");
}

}  // namespace

int main()
{
    ScaleSetup("compare_coord_cnv");
    ConstSyncFromFortran();
    const int ret = RunTestMain("compare_coord_cnv", [] {
        for (int panel = 0; panel < 6; ++panel) ComparePanel(panel);
        CompareWesternBoundary();
        CompareGeographic();
    });
    ScaleFinalize();
    return ret;
}
