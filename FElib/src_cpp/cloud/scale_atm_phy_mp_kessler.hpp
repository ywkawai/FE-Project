/*
 * @par Description
 * The terminal velocity of the rain of KESSLER at one node (ATMOS_PHY_MP_kessler_terminal_velocity of the
 * SCALE library; Klemp and Wilhelmson 1978). It is written in C++, because the routine of the SCALE library
 * is for a column, to be called in a loop on the device. That of the cloud water is 0.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>

namespace FElib {
namespace cloud {

//! @param dens density [kg/m3]. @param rhoqr density of the rain [kg/m3].
//! @param ref_dens density of the reference state at the node. @param ref_dens_sfc that at the bottom of the column.
//! @return the velocity, negative downward [m/s].
inline double KesslerTerminalVelocity(double dens, double rhoqr, double ref_dens, double ref_dens_sfc)
{
    constexpr double kKG2G = 1.0e-3;  // [kg/m3] -> [g/cm3]
    const double qr = rhoqr / dens;
    if (qr < 1.0e-12) return 0.0;
    return -36.34 * std::pow(dens * qr * kKG2G, 0.1346) * std::sqrt(ref_dens_sfc / ref_dens);
}

}  // namespace cloud
}  // namespace FElib
