/*
 * @par Description
 * Large-scale condensation at one node (ATMOS_PHY_MAC_lscond_adjustment of
 * FElib/src/cloud/macrophysics/scale_atm_phy_mac_lscond.F90): the vapor above the saturation over liquid water
 * condenses. The amount is one Newton step from the temperature before the condensation, at a constant density.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "common/scale_const.hpp"

namespace FElib {
namespace cloud {

class LscondScheme {
public:
    explicit LscondScheme(const atmosphere::HydrometeorTable& hydro)
        : sat_(hydro.Type()), lhv_(hydro.LHV), dcv_(hydro.CV_VAPOR - hydro.CV_WATER), rvap_(common::Const().Rvap)
    {
    }

    //! The mass ratio of the vapor which condenses, not negative [kg/kg].
    //! @param temp temperature [K]. @param pres pressure [Pa]. @param qv mass ratio of the vapor.
    //! @param cvtot specific heat at constant volume [J/kg/K].
    double Condensation(double temp, double pres, double qv, double cvtot) const
    {
        const double qsat = sat_.Pres2QsatLiq(temp, pres);
        const double coef = lhv_ * (lhv_ + dcv_ * temp) / (cvtot * rvap_);
        const double dq = (qv - qsat) / (1.0 + coef / (temp * temp) * (1.0 - rvap_ / lhv_ * temp) * qsat);
        return dq > 0.0 ? dq : 0.0;
    }

private:
    atmosphere::Saturation sat_;
    double lhv_, dcv_, rvap_;
};

}  // namespace cloud
}  // namespace FElib
