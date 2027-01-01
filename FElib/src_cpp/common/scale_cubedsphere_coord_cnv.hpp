/*
 * @par Description
 * Coordinate conversions with the equiangular gnomonic cubed-sphere projection.
 * Ported from FElib/src/common/scale_cubedsphere_coord_cnv.F90.
 *
 * The local coordinates of a panel are the central angles alpha and beta in
 * [-PI/4, PI/4] [rad]; X = tan(alpha), Y = tan(beta). gam is r / RPlanet.
 * Panels 0-3 are around the equator (centered at lon = 0, PI/2, PI, 3PI/2),
 * panel 4 is at the north pole and panel 5 at the south pole. The panel IDs are
 * counted from 0 (Fortran: from 1).
 *
 * The Fortran subroutines convert arrays of Np points; here every function
 * converts one point, so that it can be called in a loop on the host and in
 * the lambda of a kernel without temporary arrays:
 *
 *   const CubedSphereCoordCnv cnv(panelID);          // checks the ID; copied by value
 *   ParallelFor(Np, Ne, [=](std::size_t p, std::size_t ke) {
 *       const auto v = cnv.LonLat2CSVec(alpha(p, ke), beta(p, ke), gam(p, ke), {u(p, ke), v(p, ke)}, lat(p, ke));
 *       ...
 *   });
 *
 * References
 *  - Nair et al. 2015: A Discontinuous Galerkin Transport Scheme on the Cubed
 *    Sphere. Monthly Weather Review, 133, 814-828 (Appendix A).
 *  - Yin et al. 2017: Parallel numerical simulation of the thermal convection in
 *    the Earth's outer core on the cubed-sphere. Geophysical Journal
 *    International, 209, 1934-1954 (Appendix A).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "common/scale_geographic_coord_cnv.hpp"

namespace FElib {
namespace common {

//! Two horizontal components of a position or a vector: (alpha, beta),
//! (lon, lat), or those of the local orthogonal basis.
struct Vec2 {
    double v1, v2;
};

//! Horizontal metrics of the cubed-sphere projection at a point.
struct CubedSphereMetric {
    double G_ij[2][2];  //!< covariant metric tensor
    double GIJ[2][2];   //!< contravariant metric tensor
    double Gsqrt;       //!< Jacobian
};

//! Conversions on one panel. Trivially copyable.
class CubedSphereCoordCnv {
public:
    using Real = double;
    using Vec3 = geographic_coord_cnv::Vec3;
    static constexpr int kPanelNum = 6;

    //! @param panelID 0-5.
    //! @throws std::invalid_argument for another panelID.
    //! The planetary radius, PI and EPS are taken from Const() here.
    explicit CubedSphereCoordCnv(int panelID)
        : panelID_(panelID), RPlanet_(Const().RADIUS), PI_(Const().PI), EPS_(Const().EPS)
    {
        if (panelID < 0 || panelID >= kPanelNum) {
            throw std::invalid_argument("CubedSphereCoordCnv: panelID must be 0-5: " + std::to_string(panelID));
        }
    }

    int PanelID() const noexcept { return panelID_; }

    //! (alpha, beta) to (lon, lat) [rad], with lon in [0, 2PI]. Mathematically,
    //! the result does not depend on gam (used on panels 4 and 5).
    Vec2 CS2LonLatPos(Real alpha, Real beta, Real gam) const
    {
        if (IsEquatorial()) {
            const Real lon = alpha + 0.5 * PI_ * static_cast<Real>(panelID_);
            return {lon < 0.0 ? lon + 2.0 * PI_ : lon, std::atan(std::tan(beta) * std::cos(alpha))};
        }
        const Vec3 geo = geographic_coord_cnv::OrthToGeoPos(CS2CartPos(alpha, beta, gam), PI_);
        return {alpha < 0.0 ? geo.v1 + 2.0 * PI_ : geo.v1, geo.v2};
    }

    //! (lon, lat) [rad] to (alpha, beta), for a point on this panel.
    Vec2 LonLat2CSPos(Real lon, Real lat) const
    {
        if (IsEquatorial()) {
            Real lon_ = lon;
            if (panelID_ == 0) {
                // PI, not 7PI/4: lon on the western boundary can be below 7PI/4 by a rounding error
                if (lon >= PI_) lon_ = lon - 2.0 * PI_;
            } else if (lon < 0.0) {
                lon_ = lon + 2.0 * PI_;
            }
            const Real alpha = lon_ - 0.5 * PI_ * static_cast<Real>(panelID_);
            return {alpha, std::atan(std::tan(lat) / std::cos(alpha))};
        }
        const Real tan_lat = std::tan(lat);
        const Real a = std::atan(std::sin(lon) / tan_lat);
        return {panelID_ == 4 ? a : -a, -std::atan(std::cos(lon) / tan_lat)};
    }

    //! Vector: components in (alpha, beta) [rad/s] to those in (lon, lat) [m/s].
    //! At a pole, the result is the components for lon = 0, which CS2LonLatPos gives there.
    Vec2 CS2LonLatVec(Real alpha, Real beta, Real gam, const Vec2& vec, Real lat) const
    {
        return CS2LonLatVecImpl(std::tan(alpha), std::tan(beta), gam, vec, std::cos(lat));
    }
    //! The same, with the latitude computed from (alpha, beta).
    Vec2 CS2LonLatVec(Real alpha, Real beta, Real gam, const Vec2& vec) const
    {
        const Real X = std::tan(alpha), Y = std::tan(beta);
        return CS2LonLatVecImpl(X, Y, gam, vec, CosLat(alpha, X, Y));
    }

    //! Vector: components in (lon, lat) [m/s] to those in (alpha, beta) [rad/s].
    //! At a pole, the components must be those for lon = 0, which CS2LonLatPos gives there.
    Vec2 LonLat2CSVec(Real alpha, Real beta, Real gam, const Vec2& vec, Real lat) const
    {
        return LonLat2CSVecImpl(std::tan(alpha), std::tan(beta), gam, vec, std::cos(lat));
    }
    //! The same, with the latitude computed from (alpha, beta).
    Vec2 LonLat2CSVec(Real alpha, Real beta, Real gam, const Vec2& vec) const
    {
        const Real X = std::tan(alpha), Y = std::tan(beta);
        return LonLat2CSVecImpl(X, Y, gam, vec, CosLat(alpha, X, Y));
    }

    //! (alpha, beta) to the Cartesian position [m].
    Vec3 CS2CartPos(Real alpha, Real beta, Real gam) const
    {
        const Real x1 = std::tan(alpha), x2 = std::tan(beta);
        const Real fac = RPlanet_ * gam / std::sqrt(1.0 + x1 * x1 + x2 * x2);
        switch (panelID_) {
        case 0: return {fac, fac * x1, fac * x2};
        case 1: return {-fac * x1, fac, fac * x2};
        case 2: return {-fac, -fac * x1, fac * x2};
        case 3: return {fac * x1, -fac, fac * x2};
        case 4: return {-fac * x2, fac * x1, fac};
        default: return {fac * x2, fac * x1, -fac};
        }
    }

    //! Vector: Cartesian components [m/s] to those in (alpha, beta) [rad/s]
    //! (the radial component is dropped).
    Vec2 Cart2CSVec(Real alpha, Real beta, Real gam, const Vec3& v) const
    {
        const Real x1 = std::tan(alpha), x2 = std::tan(beta);
        const Real cos_a = std::cos(alpha), cos_b = std::cos(beta);
        const Real fac = std::sqrt(1.0 + x1 * x1 + x2 * x2) / (RPlanet_ * gam);
        const Real fa = fac * (cos_a * cos_a), fb = fac * (cos_b * cos_b);
        switch (panelID_) {
        case 0: return {fa * (-x1 * v.v1 + v.v2), fb * (-x2 * v.v1 + v.v3)};
        case 1: return {-fa * (v.v1 + x1 * v.v2), fb * (-x2 * v.v2 + v.v3)};
        case 2: return {fa * (x1 * v.v1 - v.v2), fb * (x2 * v.v1 + v.v3)};
        case 3: return {fa * (v.v1 + x1 * v.v2), fb * (x2 * v.v2 + v.v3)};
        case 4: return {fa * (v.v2 - x1 * v.v3), -fb * (v.v1 + x2 * v.v3)};
        default: return {fa * (v.v2 + x1 * v.v3), fb * (v.v1 + x2 * v.v3)};
        }
    }

private:
    bool IsEquatorial() const noexcept { return panelID_ < 4; }
    //! 1 on the panel at the north pole, -1 at the south pole.
    Real PoleSign() const noexcept { return panelID_ == 4 ? 1.0 : -1.0; }

    //! cos(lat); X = tan(alpha), Y = tan(beta).
    Real CosLat(Real alpha, Real X, Real Y) const
    {
        if (IsEquatorial()) return std::cos(std::atan(Y * std::cos(alpha)));
        return std::cos(std::atan(PoleSign() / std::max(std::sqrt(X * X + Y * Y), EPS_)));
    }

    Vec2 CS2LonLatVecImpl(Real X, Real Y, Real gam, const Vec2& vec, Real cos_lat) const
    {
        const Real del2 = 1.0 + X * X + Y * Y;
        if (IsEquatorial()) {
            const Real radius = RPlanet_ * gam;
            return {vec.v1 * cos_lat * radius,
                    (-X * Y * vec.v1 + (1.0 + Y * Y) * vec.v2) * radius * std::sqrt(1.0 + X * X) / del2};
        }
        const Real radius = PoleSign() * RPlanet_ * gam;
        const Real rho2 = X * X + Y * Y, r = std::sqrt(rho2);
        if (r * r < EPS_) {
            // (ex, ey) is the direction from the pole to the point; at the pole, that of lon = 0
            const Real ex = r > 0.0 ? X / r : 0.0, ey = r > 0.0 ? Y / r : -PoleSign();
            return {(-ey * vec.v1 + ex * vec.v2) * radius, (-ex * vec.v1 - ey * vec.v2) * radius};
        }
        return {(-Y * (1.0 + X * X) * vec.v1 + X * (1.0 + Y * Y) * vec.v2) * radius / rho2 * cos_lat,
                (-X * (1.0 + X * X) * vec.v1 - Y * (1.0 + Y * Y) * vec.v2) * radius / (del2 * r)};
    }

    Vec2 LonLat2CSVecImpl(Real X, Real Y, Real gam, const Vec2& vec, Real cos_lat) const
    {
        const Real del2 = 1.0 + X * X + Y * Y;
        if (IsEquatorial()) {
            const Real radius = RPlanet_ * gam;
            const Real u = vec.v1 / cos_lat;
            return {u / radius, (X * Y * u + del2 / std::sqrt(1.0 + X * X) * vec.v2) / (radius * (1.0 + Y * Y))};
        }
        const Real radius = PoleSign() * RPlanet_ * gam;
        const Real r = std::sqrt(X * X + Y * Y);
        if (r * r < EPS_) {
            // (ex, ey) is the direction from the pole to the point; at the pole, that of lon = 0
            const Real ex = r > 0.0 ? X / r : 0.0, ey = r > 0.0 ? Y / r : -PoleSign();
            return {(-ey * vec.v1 - ex * vec.v2) / radius, (ex * vec.v1 - ey * vec.v2) / radius};
        }
        const Real u = vec.v1 / cos_lat;
        const Real rho = std::sqrt(std::max(del2 - 1.0, EPS_));
        return {(-Y * u - del2 * X / rho * vec.v2) / (radius * (1.0 + X * X)),
                (X * u - del2 * Y / rho * vec.v2) / (radius * (1.0 + Y * Y))};
    }

    int panelID_;
    Real RPlanet_, PI_, EPS_;
};

//! Vector: components in (alpha, beta) to those of the local orthogonal basis
//! whose second vector is along beta (the same on every panel). radius = RPlanet * gam.
inline Vec2 CS2LocalOrthVecAlpha(double alpha, double beta, double radius, const Vec2& vec)
{
    const double x1 = std::tan(alpha), x2 = std::tan(beta);
    const double del = std::sqrt(1.0 + x1 * x1 + x2 * x2);
    const double fac = radius * std::sqrt(1.0 + x1 * x1) / (del * del);
    return {fac * del * vec.v1, fac * (-x1 * x2 * vec.v1 + (1.0 + x2 * x2) * vec.v2)};
}

//! The inverse of CS2LocalOrthVecAlpha.
inline Vec2 LocalOrth2CSVecAlpha(double alpha, double beta, double radius, const Vec2& vec)
{
    const double x1 = std::tan(alpha), x2 = std::tan(beta);
    const double del = std::sqrt(1.0 + x1 * x1 + x2 * x2);
    const double fac = del / (radius * (1.0 + x2 * x2) * std::sqrt(1.0 + x1 * x1));
    return {fac * (1.0 + x2 * x2) * vec.v1, fac * (x1 * x2 * vec.v1 + del * vec.v2)};
}

//! Horizontal metrics at a point (the same on every panel).
inline CubedSphereMetric CubedSphereGetMetric(double alpha, double beta, double radius)
{
    const double X = std::tan(alpha), Y = std::tan(beta);
    const double r2 = 1.0 + X * X + Y * Y;
    const double OnePlusX2 = 1.0 + X * X, OnePlusY2 = 1.0 + Y * Y;
    CubedSphereMetric m;

    const double rr = radius / r2;
    const double fac = OnePlusX2 * OnePlusY2 * (rr * rr);
    m.G_ij[0][0] = fac * OnePlusX2;
    m.G_ij[0][1] = -fac * (X * Y);
    m.G_ij[1][0] = m.G_ij[0][1];
    m.G_ij[1][1] = fac * OnePlusY2;

    m.Gsqrt = radius * radius * OnePlusX2 * OnePlusY2 / (r2 * std::sqrt(r2));

    const double rdet = 1.0 / (m.Gsqrt * m.Gsqrt);
    m.GIJ[0][0] = rdet * m.G_ij[1][1];
    m.GIJ[0][1] = -rdet * m.G_ij[0][1];
    m.GIJ[1][0] = m.GIJ[0][1];
    m.GIJ[1][1] = rdet * m.G_ij[0][0];
    return m;
}

}  // namespace common
}  // namespace FElib
