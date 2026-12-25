/*
 * @par Description
 * Coordinate conversions with a geographic coordinate (longitude, latitude,
 * radius). Ported from FElib/src/common/scale_geographic_coord_cnv.F90.
 *
 * The Fortran subroutines convert arrays of Np points; here every function
 * converts one point, so that it can be called in a loop on the host and in
 * the lambda of a kernel (utility/parallel_for.hpp) without temporary arrays.
 * The components of Vec3 are (lon, lat, r) in the geographic coordinate and
 * (x, y, z) in the Cartesian one, in the order of the Fortran arrays.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>

namespace FElib {
namespace common {
namespace geographic_coord_cnv {

using Real = double;

//! Three components of a position or a vector.
struct Vec3 {
    Real v1, v2, v3;
};

//! Cartesian position to (lon, lat, r), with lon in [-PI, PI] (0 at the poles).
//! @param PI Const().PI (an argument: Const() cannot be called in a kernel).
inline Vec3 OrthToGeoPos(const Vec3& orth, Real PI)
{
    const Real r = std::sqrt(orth.v1 * orth.v1 + orth.v2 * orth.v2 + orth.v3 * orth.v3);
    const Real lat = std::asin(orth.v3 / r);
    Real lon;
    if (orth.v1 == 0.0) {
        lon = (orth.v2 == 0.0) ? 0.0 : std::copysign(1.0, orth.v2) * 0.5 * PI;
    } else {
        lon = std::atan(orth.v2 / orth.v1);
        if (orth.v1 < 0.0) lon = (lon <= 0.0) ? lon + PI : lon - PI;
    }
    return {lon, lat, r};
}

//! (lon, lat, r) to Cartesian position.
inline Vec3 GeoToOrthPos(const Vec3& geo)
{
    return {geo.v3 * std::cos(geo.v2) * std::cos(geo.v1), geo.v3 * std::cos(geo.v2) * std::sin(geo.v1),
            geo.v3 * std::sin(geo.v2)};
}

//! Components of a vector: Cartesian to geographic, at the geographic position geo_p.
inline Vec3 OrthToGeoVec(const Vec3& orth_v, const Vec3& geo_p)
{
    const Real sin1 = std::sin(geo_p.v1), cos1 = std::cos(geo_p.v1);
    const Real sin2 = std::sin(geo_p.v2), cos2 = std::cos(geo_p.v2);
    return {-orth_v.v1 * sin1 + orth_v.v2 * cos1,
            -orth_v.v1 * sin2 * cos1 - orth_v.v2 * sin2 * sin1 + orth_v.v3 * cos2,
            orth_v.v1 * cos2 * cos1 + orth_v.v2 * cos2 * sin1 + orth_v.v3 * sin2};
}

//! Components of a vector: geographic to Cartesian, at the geographic position geo_p.
inline Vec3 GeoToOrthVec(const Vec3& geo_v, const Vec3& geo_p)
{
    const Real sin1 = std::sin(geo_p.v1), cos1 = std::cos(geo_p.v1);
    const Real sin2 = std::sin(geo_p.v2), cos2 = std::cos(geo_p.v2);
    return {geo_v.v3 * cos1 * cos2 - geo_v.v2 * cos1 * sin2 - geo_v.v1 * sin1,
            geo_v.v3 * sin1 * cos2 - geo_v.v2 * sin1 * sin2 + geo_v.v1 * cos1,
            geo_v.v3 * sin2 + geo_v.v2 * cos2};
}

//! Rotation of a Cartesian position about the x-axis by angle [rad].
inline Vec3 RotateX(const Vec3& p, Real angle)
{
    const Real s = std::sin(angle), c = std::cos(angle);
    return {p.v1, c * p.v2 - s * p.v3, s * p.v2 + c * p.v3};
}

//! Rotation of a Cartesian position about the y-axis by angle [rad].
inline Vec3 RotateY(const Vec3& p, Real angle)
{
    const Real s = std::sin(angle), c = std::cos(angle);
    return {c * p.v1 + s * p.v3, p.v2, -s * p.v1 + c * p.v3};
}

//! Rotation of a Cartesian position about the z-axis by angle [rad].
inline Vec3 RotateZ(const Vec3& p, Real angle)
{
    const Real s = std::sin(angle), c = std::cos(angle);
    return {c * p.v1 - s * p.v2, s * p.v1 + c * p.v2, p.v3};
}

}  // namespace geographic_coord_cnv
}  // namespace common
}  // namespace FElib
