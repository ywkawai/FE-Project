/*
 * @par Description
 * Functions useful to make the topography data (mod_mktopo_util of
 * model/atm_nonhydro3d).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>

#include "common/scale_const.hpp"

namespace ScaleDG {
namespace mktopo_util {

//! The height [m] of the surface at the latitude lat [rad] of the baroclinic wave of Jablonowski
//! and Williamson (2006, QJRMS, 132, 2943-2975) (Fortran mktopoutil_barocwave_global_JW2006_calc_topo).
//! @param U0 the parameter of the maximum of the zonal jet [m/s]
//! @param ETA0 eta at the reference level (the position of the jet)
inline double BarocWaveGlobalJW2006(double U0, double ETA0, double lat)
{
    const auto& c = FElib::common::Const();
    const double sin_lat = std::sin(lat), cos_lat = std::cos(lat);
    const double sin2 = sin_lat * sin_lat, cos2 = cos_lat * cos_lat;
    const double cos_etav = std::cos((1.0 - ETA0) * 0.5 * c.PI);
    const double u = U0 * cos_etav * std::sqrt(cos_etav);
    return u *
           (u * (-2.0 * (sin2 * sin2 * sin2) * (cos2 + 1.0 / 3.0) + 10.0 / 63.0) +
            c.RADIUS * c.OHM * (8.0 / 5.0 * (cos2 * cos_lat) * (sin2 + 2.0 / 3.0) - 0.25 * c.PI)) /
           c.GRAV;
}

}  // namespace mktopo_util
}  // namespace ScaleDG
