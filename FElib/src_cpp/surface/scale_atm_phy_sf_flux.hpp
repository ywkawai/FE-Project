/*
 * @par Description
 * The formulas of the surface fluxes at one node:
 *  - SfConstFlux: constant sensible and latent heat fluxes, and the momentum flux with a constant bulk
 *    coefficient or a constant friction velocity (scale_atmos_phy_sf_const of the SCALE library);
 *  - SfSimpleFlux: constant bulk coefficients (FElib/src/surface/scale_atm_phy_sf_bulk_simple.F90).
 *
 * They are function objects, trivially copyable: capture them by value in the kernels. A flux is
 * positive upward. With U = sqrt(u^2 + v^2 + w^2) limited to [U_min, 100 m/s],
 *   momentum: - Cm U DENS (u, v, w),
 *   sensible heat: SH (constant), or Ch U DENS CPdry (SFC_TEMP - TEMP),
 *   latent heat: LH (constant), or Ce U DENS LHV beta (qsat - QV), qsat: the saturation specific humidity
 *     at SFC_TEMP and SFC_PRES,
 *   water vapor: (latent heat) / LHV, LHV: the latent heat of vaporization at SFC_TEMP.
 *
 * Differences from the Fortran version:
 *  - The parameters are given instead of read from the namelists, and the time of the diurnal
 *    modulation is an argument.
 *  - The wind at 10 m, which the model does not use, is not calculated.
 *  - The vertical velocity is 0 unless it is given: the surface process of the atmosphere gives 0 also in Fortran.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <stdexcept>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"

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
    Real LH = 115.0;               //< Const_LH: latent heat flux [W/m2]
    bool flg_sh_diurnal = false;   //< FLG_SH_DIURNAL: the sensible heat flux is SH sin(2 pi t / freq)
    Real freq = 24.0;              //< Const_FREQ: period of the modulation [hour]
};

//! Fortran namelist PARAM_ATMOS_PHY_SF_SIMPLE (the same defaults).
struct SfSimpleParams {
    Real U_min = 0.0;   //< ATMOS_PHY_SF_U_minM: lower limit of the wind speed [m/s]
    Real Cm = 0.0011;   //< ATMOS_PHY_SF_Const_Cm: bulk coefficient of the momentum
    Real Ch = 0.0044;   //< ATMOS_PHY_SF_Const_Ch: bulk coefficient of the heat
    Real Ce = 0.0044;   //< ATMOS_PHY_SF_Const_Ce: bulk coefficient of the water vapor
    Real beta = 1.0;    //< ATMOS_PHY_SF_BULK_beta: evaporation efficiency (0-1)
};

//! The state of the atmosphere and the surface at a node.
struct SfNodeState {
    Real U, V;       //< wind near the surface [m/s]
    Real TEMP;       //< temperature of the air [K]
    Real DENS;       //< density at the surface [kg/m3]
    Real SFC_TEMP;   //< temperature of the surface [K]
    Real QV;         //< specific humidity of the air [kg/kg]
    Real SFC_PRES;   //< pressure at the surface [Pa]
    Real W = 0.0;    //< vertical wind [m/s]
};

//! The fluxes at a node.
struct SfNodeFlux {
    Real MU, MV;  //< momentum [m/s*kg/m2/s]
    Real SH, LH;  //< sensible and latent heat [J/m2/s]
    Real QV;      //< water vapor [kg/m2/s]
    Real MW;      //< vertical momentum [m/s*kg/m2/s]
};

//! The wind speed limited to [U_min, 100 m/s].
inline Real SfWindSpeed(const SfNodeState& s, Real U_min)
{
    constexpr Real U_max = 100.0;
    const Real a = std::sqrt(s.U * s.U + s.V * s.V + s.W * s.W), b = a > U_min ? a : U_min;
    return b < U_max ? b : U_max;
}

class SfConstFlux {
public:
    //! @param hydro the table of the water substances.
    //! @param nowsec current time [s] (Fortran TIME_NOWSEC), for the diurnal modulation.
    //! @throws std::invalid_argument if flg_mom_flux is neither 0 nor 1.
    SfConstFlux(const SfConstParams& p, const atmosphere::HydrometeorTable& hydro, Real nowsec)
        : hydro_(hydro), const_ustar_(p.flg_mom_flux == 1), U_min_(p.U_min), Cm_min_(p.Cm_min), ustar_(p.ustar),
          Cm_(p.Cm), SH_(p.SH), LH_(p.LH)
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
        const Real Uabs = SfWindSpeed(s, U_min_);
        // (ustar / Uabs)^2 limited to [Cm_min, Cm_max]; Cm_max for a weak wind, without a division by 0
        const bool strong = Uabs * sqrt_Cm_max > 0.5 * ustar_;
        const Real r = ustar_ / (strong ? Uabs : 1.0), c0 = r * r;
        const Real c1 = c0 > Cm_min_ ? c0 : Cm_min_, c2 = c1 < Cm_max ? c1 : Cm_max;
        const Real cm = const_ustar_ ? (strong ? c2 : Cm_max) : Cm_;
        const Real f = -cm * Uabs * s.DENS;
        return {f * s.U, f * s.V, SH_, LH_, LH_ / hydro_.CalcLHV(s.SFC_TEMP), f * s.W};
    }

private:
    atmosphere::HydrometeorTable hydro_;
    bool const_ustar_;
    Real U_min_, Cm_min_, ustar_, Cm_, SH_, LH_;
};

class SfSimpleFlux {
public:
    SfSimpleFlux(const SfSimpleParams& p, const atmosphere::HydrometeorTable& hydro,
                 const atmosphere::Saturation& saturation)
        : p_(p), hydro_(hydro), saturation_(saturation), CPdry_(common::Const().CPdry)
    {
    }

    SfNodeFlux operator()(const SfNodeState& s) const
    {
        const Real a = SfWindSpeed(s, p_.U_min) * s.DENS;
        const Real qsat = saturation_.Pres2QsatAll(s.SFC_TEMP, s.SFC_PRES);
        const Real sfc_qv = (1.0 - p_.beta) * s.QV + p_.beta * qsat;
        const Real qv = p_.Ce * a * (sfc_qv - s.QV);
        return {-p_.Cm * a * s.U, -p_.Cm * a * s.V, p_.Ch * a * CPdry_ * (s.SFC_TEMP - s.TEMP),
                hydro_.CalcLHV(s.SFC_TEMP) * qv, qv, -p_.Cm * a * s.W};
    }

private:
    SfSimpleParams p_;
    atmosphere::HydrometeorTable hydro_;
    atmosphere::Saturation saturation_;
    Real CPdry_;
};

//! The fluxes of scheme at a node of the cubed sphere, where the horizontal wind and momentum fluxes have the
//! components of the coordinates (alpha, beta) of the panel. The scheme is applied in a local orthogonal basis.
//! @param radius distance from the center of the sphere [m]
template <typename Scheme>
SfNodeFlux CalcSfFluxCubedSphere(const Scheme& scheme, SfNodeState s, Real alpha, Real beta, Real radius)
{
    const common::Vec2 wind = common::CS2LocalOrthVecAlpha(alpha, beta, radius, {s.U, s.V});
    s.U = wind.v1;
    s.V = wind.v2;
    SfNodeFlux f = scheme(s);
    const common::Vec2 stress = common::LocalOrth2CSVecAlpha(alpha, beta, radius, {f.MU, f.MV});
    f.MU = stress.v1;
    f.MV = stress.v2;
    return f;
}

}  // namespace surface
}  // namespace FElib
