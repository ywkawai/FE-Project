/*
 * @par Description
 * The saturation vapor pressure and the saturation specific humidity at one node
 * (scale_atmos_saturation of the SCALE library), from the Clausius-Clapeyron equation:
 *   psat = PSAT0 (T / TEM00)^(dCP / Rvap) exp( L / Rvap (1 / TEM00 - 1 / T) ).
 * "All" is the mixture of the values for liquid and ice, with the fraction of liquid that changes
 * linearly from 0 at LLIMIT_TEMP to 1 at ULIMIT_TEMP.
 *
 * Saturation is trivially copyable: capture it by value in the kernels. See
 * scale_atmos_hydrometeor.hpp for the reason why it is written in C++.
 *
 * Difference from the Fortran version: the limits of the temperature (PARAM_ATMOS_SATURATION) are given.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <stdexcept>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "common/scale_const.hpp"

namespace FElib {
namespace atmosphere {

//! Fortran namelist PARAM_ATMOS_SATURATION (ATMOS_SATURATION_*; the same defaults).
struct SaturationParams {
    Real ULIMIT_TEMP = 273.15;  //!< above it only liquid [K]
    Real LLIMIT_TEMP = 233.15;  //!< below it only ice [K]
};

class Saturation {
public:
    //! @throws std::invalid_argument unless LLIMIT_TEMP < ULIMIT_TEMP.
    explicit Saturation(ThermodynType type, const SaturationParams& p = {},
                        const common::ConstTable& c = common::Const())
        : ulimit_(p.ULIMIT_TEMP), llimit_(p.LLIMIT_TEMP), psat0_(c.PSAT0), rtem00_(1.0 / c.TEM00), epsvap_(c.EPSvap)
    {
        if (!(p.LLIMIT_TEMP < p.ULIMIT_TEMP)) {
            throw std::invalid_argument("Saturation: LLIMIT_TEMP must be lower than ULIMIT_TEMP");
        }
        const bool exact = type == ThermodynType::kExact;
        cp_r_liq_ = exact ? (c.CPvap - c.CL) / c.Rvap : 0.0;
        cp_r_ice_ = exact ? (c.CPvap - c.CI) / c.Rvap : 0.0;
        l_r_liq_ = (exact ? c.LHV00 : c.LHV0) / c.Rvap;
        l_r_ice_ = (exact ? c.LHS00 : c.LHS0) / c.Rvap;
    }

    //! The fraction of liquid (ATMOS_SATURATION_alpha).
    Real Alpha(Real temp) const
    {
        const Real a = (temp - llimit_) / (ulimit_ - llimit_), b = a > 0.0 ? a : 0.0;
        return b < 1.0 ? b : 1.0;
    }
    //! The saturation vapor pressure [Pa] at the temperature temp [K] (ATMOS_SATURATION_psat_liq, _ice, _all).
    Real PsatLiq(Real temp) const { return Psat(temp, cp_r_liq_, l_r_liq_); }
    Real PsatIce(Real temp) const { return Psat(temp, cp_r_ice_, l_r_ice_); }
    Real PsatAll(Real temp) const
    {
        const Real a = Alpha(temp);
        return PsatLiq(temp) * a + PsatIce(temp) * (1.0 - a);
    }
    //! The saturation specific humidity [kg/kg] at the pressure pres [Pa], for the air of only dry air
    //! and vapor (ATMOS_SATURATION_pres2qsat_liq, _all).
    Real Pres2QsatLiq(Real temp, Real pres) const { return Pres2Qsat(PsatLiq(temp), pres); }
    Real Pres2QsatAll(Real temp, Real pres) const { return Pres2Qsat(PsatAll(temp), pres); }
    //! Pres2QsatAll with the mass ratio qdry of the dry air.
    Real Pres2QsatAll(Real temp, Real pres, Real qdry) const
    {
        const Real psat = PsatAll(temp);
        return epsvap_ * qdry * psat / (pres - psat);
    }

private:
    Real Pres2Qsat(Real psat, Real pres) const { return epsvap_ * psat / (pres - (1.0 - epsvap_) * psat); }
    Real Psat(Real temp, Real cp_r, Real l_r) const
    {
        return psat0_ * std::exp(std::log(temp * rtem00_) * cp_r + l_r * (rtem00_ - 1.0 / temp));
    }

    Real ulimit_, llimit_, psat0_, rtem00_, epsvap_;
    Real cp_r_liq_, cp_r_ice_, l_r_liq_, l_r_ice_;
};

}  // namespace atmosphere
}  // namespace FElib
