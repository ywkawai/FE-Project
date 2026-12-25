/*
 * @par Description
 * The formulas of the surface fluxes at one node, for the dry atmosphere:
 *  - SfConstFlux: a constant sensible heat flux, and the momentum flux with a constant bulk
 *    coefficient or a constant friction velocity (scale_atmos_phy_sf_const of the SCALE library);
 *  - SfSimpleFlux: constant bulk coefficients (FElib/src/surface/scale_atm_phy_sf_bulk_simple.F90).
 *
 * They are function objects, trivially copyable: capture them by value in the kernels. A flux is
 * positive upward. With U = sqrt(u^2 + v^2) limited to [U_min, 100 m/s],
 *   momentum: - Cm U DENS (u, v),
 *   sensible heat: SH (constant), or Ch U DENS CPdry (SFC_TEMP - TEMP).
 *
 * Differences from the Fortran version:
 *  - The parameters are given instead of read from the namelists, and the time of the diurnal
 *    modulation is an argument.
 *  - The latent heat flux and the water vapor flux (Const_LH, Const_Ce, BULK_beta) are not calculated:
 *    they do not act on the dry atmosphere. The wind at 10 m, which the model does not use, neither.
 *  - The vertical velocity is not an argument: the model gives 0, so that the flux of MOMZ is 0.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <stdexcept>

#include "common/scale_const.hpp"

namespace FElib {
namespace surface {

using Real = double;

//! Fortran namelist PARAM_ATMOS_PHY_SF_CONST (ATMOS_PHY_SF_*; the same defaults).
struct SfConstParams {
    int flg_mom_flux = 0;          //< FLG_MOM_FLUX: 0: the bulk coefficient is constant, 1: the friction velocity
    Real U_min = 0.0;              //< U_minM: lower limit of the wind speed [m/s]
    Real Cm_min = 1.0e-5;          //< Cm_min: lower limit of the bulk coefficient, with the constant friction velocity
    Real ustar = 0.25;             //< Const_Ustar: friction velocity [m/s]
    Real Cm = 0.0011;              //< Const_Cm: bulk coefficient of the momentum
    Real SH = 15.0;                //< Const_SH: sensible heat flux [W/m2]
    bool flg_sh_diurnal = false;   //< FLG_SH_DIURNAL: the sensible heat flux is SH sin(2 pi t / freq)
    Real freq = 24.0;              //< Const_FREQ: period of the modulation [hour]
};

//! Fortran namelist PARAM_ATMOS_PHY_SF_SIMPLE (the same defaults).
struct SfSimpleParams {
    Real U_min = 0.0;   //< ATMOS_PHY_SF_U_minM: lower limit of the wind speed [m/s]
    Real Cm = 0.0011;   //< ATMOS_PHY_SF_Const_Cm: bulk coefficient of the momentum
    Real Ch = 0.0044;   //< ATMOS_PHY_SF_Const_Ch: bulk coefficient of the heat
};

//! The state of the atmosphere and the surface at a node.
struct SfNodeState {
    Real U, V;       //< wind near the surface [m/s]
    Real TEMP;       //< temperature of the air [K]
    Real DENS;       //< density at the surface [kg/m3]
    Real SFC_TEMP;   //< temperature of the surface [K]
};

//! The fluxes at a node.
struct SfNodeFlux {
    Real MU, MV;  //< momentum [m/s*kg/m2/s]
    Real SH;      //< sensible heat [J/m2/s]
};

//! The wind speed limited to [U_min, 100 m/s].
inline Real SfWindSpeed(Real U, Real V, Real U_min)
{
    constexpr Real U_max = 100.0;
    const Real a = std::sqrt(U * U + V * V), b = a > U_min ? a : U_min;
    return b < U_max ? b : U_max;
}

class SfConstFlux {
public:
    //! @param nowsec current time [s] (Fortran TIME_NOWSEC), for the diurnal modulation.
    //! @throws std::invalid_argument if flg_mom_flux is neither 0 nor 1.
    SfConstFlux(const SfConstParams& p, Real nowsec)
        : const_ustar_(p.flg_mom_flux == 1), U_min_(p.U_min), Cm_min_(p.Cm_min), ustar_(p.ustar), Cm_(p.Cm), SH_(p.SH)
    {
        if (p.flg_mom_flux != 0 && p.flg_mom_flux != 1) {
            throw std::invalid_argument("SfConstFlux: FLG_MOM_FLUX must be 0 or 1");
        }
        if (p.flg_sh_diurnal) SH_ *= std::sin(2.0 * common::Const().PI * nowsec / 3600.0 / p.freq);
    }

    SfNodeFlux operator()(const SfNodeState& s) const
    {
        constexpr Real Cm_max = 2.5e-3;
        constexpr Real sqrt_Cm_max = 0.05;
        const Real Uabs = SfWindSpeed(s.U, s.V, U_min_);
        // (ustar / Uabs)^2 limited to [Cm_min, Cm_max]; Cm_max for a weak wind, without a division by 0
        const bool strong = Uabs * sqrt_Cm_max > 0.5 * ustar_;
        const Real r = ustar_ / (strong ? Uabs : 1.0), c0 = r * r;
        const Real c1 = c0 > Cm_min_ ? c0 : Cm_min_, c2 = c1 < Cm_max ? c1 : Cm_max;
        const Real cm = const_ustar_ ? (strong ? c2 : Cm_max) : Cm_;
        const Real f = -cm * Uabs * s.DENS;
        return {f * s.U, f * s.V, SH_};
    }

private:
    bool const_ustar_;
    Real U_min_, Cm_min_, ustar_, Cm_, SH_;
};

class SfSimpleFlux {
public:
    explicit SfSimpleFlux(const SfSimpleParams& p) : p_(p), CPdry_(common::Const().CPdry) {}

    SfNodeFlux operator()(const SfNodeState& s) const
    {
        const Real a = SfWindSpeed(s.U, s.V, p_.U_min) * s.DENS;
        return {-p_.Cm * a * s.U, -p_.Cm * a * s.V, p_.Ch * a * CPdry_ * (s.SFC_TEMP - s.TEMP)};
    }

private:
    SfSimpleParams p_;
    Real CPdry_;
};

}  // namespace surface
}  // namespace FElib
