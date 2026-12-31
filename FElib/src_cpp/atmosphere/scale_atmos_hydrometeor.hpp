/*
 * @par Description
 * The specific heats and the latent heats of the water substances (scale_atmos_hydrometeor of the
 * SCALE library), as a table that is trivially copyable: capture it by value in the kernels.
 *
 * The SCALE library cannot be called for each node in the kernels on the device, so that these
 * formulas are written in C++. The registration of the water substances is that of the SCALE
 * library (common::HydrometeorRegistQV, cloud::RegistMpTracers and
 * cloud::RegistMacTracers).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "common/scale_const.hpp"

namespace FElib {
namespace atmosphere {

using Real = double;

//! CONST_THERMODYN_TYPE of PARAM_CONST.
enum class ThermodynType {
    kExact,  //!< the latent heats depend on the temperature
    kSimple  //!< the latent heats are constant
};

//! The layout must match the bind(C) type FElib_HydrometeorTable in
//! FElib/src/common/scale_cbind_scalelib.F90 (all members are double, in the same order).
struct HydrometeorTable {
    Real CV_VAPOR, CP_VAPOR;  //!< specific heats of the water vapor [J/kg/K]
    Real CV_WATER, CP_WATER;  //!< specific heats of the liquid water [J/kg/K]
    Real CV_ICE, CP_ICE;      //!< specific heats of the ice [J/kg/K]
    Real LHV;                 //!< latent heat of vaporization for the internal energy (the offset of the vapor) [J/kg]
    Real LHF;                 //!< latent heat of fusion for the internal energy (minus the offset of the ice) [J/kg]
    Real LHV0, TEM00;         //!< latent heat of vaporization at the temperature TEM00
    Real emask;               //!< THERMODYN_EMASK: 1 for kExact, 0 for kSimple

    ThermodynType Type() const { return emask != 0.0 ? ThermodynType::kExact : ThermodynType::kSimple; }
    //! The latent heat of vaporization at the temperature temp [K] (ATMOS_HYDROMETEOR_LHV).
    Real CalcLHV(Real temp) const { return LHV0 + (CP_VAPOR - CP_WATER) * (temp - TEM00) * emask; }
};

//! The table for EXACT without the SCALE library. A program with the SCALE library must use that of
//! common::AtmosMoistSetup: the values for SIMPLE depend on the version of the SCALE library.
inline HydrometeorTable ExactHydrometeorTable(const common::ConstTable& c = common::Const())
{
    return {c.CVvap, c.CPvap, c.CL, c.CL, c.CI, c.CI, c.LHV00, c.LHF00, c.LHV0, c.TEM00, 1.0};
}

}  // namespace atmosphere
}  // namespace FElib
