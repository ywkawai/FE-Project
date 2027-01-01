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

#include <algorithm>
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
    int flg_mom_flux = 0;          //!< FLG_MOM_FLUX: 0: the bulk coefficient is constant, 1: the friction velocity
    Real U_min = 0.0;              //!< U_minM: lower limit of the wind speed [m/s]
    Real Cm_min = 1.0e-5;          //!< Cm_min: lower limit of the bulk coefficient, with the constant friction velocity
    Real ustar = 0.25;             //!< Const_Ustar: friction velocity [m/s]
    Real Cm = 0.0011;              //!< Const_Cm: bulk coefficient of the momentum
    Real SH = 15.0;                //!< Const_SH: sensible heat flux [W/m2]
    Real LH = 115.0;               //!< Const_LH: latent heat flux [W/m2]
    bool flg_sh_diurnal = false;   //!< FLG_SH_DIURNAL: the sensible heat flux is SH sin(2 pi t / freq)
    Real freq = 24.0;              //!< Const_FREQ: period of the modulation [hour]
};

//! Fortran namelist PARAM_ATMOS_PHY_SF_SIMPLE (the same defaults).
struct SfSimpleParams {
    Real U_min = 0.0;   //!< ATMOS_PHY_SF_U_minM: lower limit of the wind speed [m/s]
    Real Cm = 0.0011;   //!< ATMOS_PHY_SF_Const_Cm: bulk coefficient of the momentum
    Real Ch = 0.0044;   //!< ATMOS_PHY_SF_Const_Ch: bulk coefficient of the heat
    Real Ce = 0.0044;   //!< ATMOS_PHY_SF_Const_Ce: bulk coefficient of the water vapor
    Real beta = 1.0;    //!< ATMOS_PHY_SF_BULK_beta: evaporation efficiency (0-1)
};

//! The state of the atmosphere and the surface at a node.
struct SfNodeState {
    Real ATM_U, ATM_V;  //!< wind near the surface [m/s]
    Real ATM_TEMP;      //!< temperature of the air [K]
    Real SFC_DENS;      //!< density at the surface [kg/m3]
    Real SFC_TEMP;      //!< temperature of the surface [K]
    Real ATM_QV;        //!< specific humidity of the air [kg/kg]
    Real SFC_PRES;      //!< pressure at the surface [Pa]
    Real ATM_W = 0.0;   //!< vertical wind [m/s]
};

//! The fluxes at a node (Fortran SFLX_*).
struct SfNodeFlux {
    Real MU, MV;  //!< momentum [m/s*kg/m2/s]
    Real SH, LH;  //!< sensible and latent heat [J/m2/s]
    Real QV;      //!< water vapor [kg/m2/s]
    Real MW;      //!< vertical momentum [m/s*kg/m2/s]
};

//! The wind speed limited to [U_min, 100 m/s] (Fortran ATM_Uabs).
inline Real CalcUabs(const SfNodeState& s, Real U_min)
{
    constexpr Real U_max = 100.0;
    return std::min(U_max, std::max(U_min, std::sqrt(s.ATM_U * s.ATM_U + s.ATM_V * s.ATM_V + s.ATM_W * s.ATM_W)));
}

class SfConstFlux {
public:
    //! @param hydro the table of the water substances.
    //! @param nowsec current time [s] (Fortran TIME_NOWSEC), for the diurnal modulation.
    //! @throws std::invalid_argument if flg_mom_flux is neither 0 nor 1.
    SfConstFlux(const SfConstParams& params, const atmosphere::HydrometeorTable& hydro, Real nowsec)
        : params_(params), hydro_(hydro)
    {
        if (params.flg_mom_flux != 0 && params.flg_mom_flux != 1) {
            throw std::invalid_argument("SfConstFlux: FLG_MOM_FLUX must be 0 or 1");
        }
        if (params.flg_sh_diurnal) params_.SH *= std::sin(2.0 * common::Const().PI * nowsec / 3600.0 / params.freq);
    }

    //! The fluxes at a node.
    SfNodeFlux operator()(const SfNodeState& s) const
    {
        const Real ATM_Uabs = CalcUabs(s, params_.U_min);
        const Real coef = -CalcCm(ATM_Uabs) * ATM_Uabs * s.SFC_DENS;
        return {coef * s.ATM_U, coef * s.ATM_V, params_.SH, params_.LH, params_.LH / hydro_.CalcLHV(s.SFC_TEMP),
                coef * s.ATM_W};
    }

private:
    //! The bulk coefficient of the momentum: the constant, or (ustar / Uabs)^2 limited to [Cm_min, Cm_max].
    Real CalcCm(Real ATM_Uabs) const
    {
        constexpr Real Cm_max = 2.5e-3;
        constexpr Real sqrt_Cm_max = 0.05;
        // Cm_max for a weak wind, without a division by 0
        const bool is_weak = !(ATM_Uabs * sqrt_Cm_max > 0.5 * params_.ustar);
        const Real sqrt_Cm = params_.ustar / (is_weak ? 1.0 : ATM_Uabs);
        const Real Cm = is_weak ? Cm_max : std::min(Cm_max, std::max(params_.Cm_min, sqrt_Cm * sqrt_Cm));
        return params_.flg_mom_flux == 1 ? Cm : params_.Cm;
    }

    SfConstParams params_;  // SH: with the diurnal modulation
    atmosphere::HydrometeorTable hydro_;
};

class SfSimpleFlux {
public:
    SfSimpleFlux(const SfSimpleParams& params, const atmosphere::HydrometeorTable& hydro,
                 const atmosphere::Saturation& saturation)
        : params_(params), hydro_(hydro), saturation_(saturation), CPdry_(common::Const().CPdry)
    {
    }

    //! The fluxes at a node.
    SfNodeFlux operator()(const SfNodeState& s) const
    {
        const Real Uabs_DENS = CalcUabs(s, params_.U_min) * s.SFC_DENS;
        const Real SFC_QSAT = saturation_.Pres2QsatAll(s.SFC_TEMP, s.SFC_PRES);
        const Real SFC_QV = (1.0 - params_.beta) * s.ATM_QV + params_.beta * SFC_QSAT;

        SfNodeFlux flux;
        flux.MU = -params_.Cm * Uabs_DENS * s.ATM_U;
        flux.MV = -params_.Cm * Uabs_DENS * s.ATM_V;
        flux.MW = -params_.Cm * Uabs_DENS * s.ATM_W;
        flux.SH = params_.Ch * Uabs_DENS * CPdry_ * (s.SFC_TEMP - s.ATM_TEMP);
        flux.QV = params_.Ce * Uabs_DENS * (SFC_QV - s.ATM_QV);
        flux.LH = hydro_.CalcLHV(s.SFC_TEMP) * flux.QV;
        return flux;
    }

private:
    SfSimpleParams params_;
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
    const common::Vec2 wind = common::CS2LocalOrthVecAlpha(alpha, beta, radius, {s.ATM_U, s.ATM_V});
    s.ATM_U = wind.v1;
    s.ATM_V = wind.v2;
    SfNodeFlux flux = scheme(s);
    const common::Vec2 stress = common::LocalOrth2CSVecAlpha(alpha, beta, radius, {flux.MU, flux.MV});
    flux.MU = stress.v1;
    flux.MV = stress.v2;
    return flux;
}

}  // namespace surface
}  // namespace FElib
