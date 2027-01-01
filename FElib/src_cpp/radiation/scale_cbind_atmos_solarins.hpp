/*
 * @par Description
 * The orbit for the solar insolation, by the SCALE library (scale_atmos_solarins) through the C binding
 * (FElib/src/radiation/scale_cbind_atmos_solarins.F90).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "radiation/scale_atm_phy_rd_solarins_simple.hpp"

namespace FElib {
namespace radiation {

//! Sets up scale_atmos_solarins (which reads PARAM_ATMOS_SOLARINS) for ORBIT_REFERENCE_YEAR, and returns the solar
//! constant and, for ANNUAL_MEAN, the samples of the year. common::ScaleSetup and common::CalendarSetup must
//! have been called.
//! @throws std::invalid_argument if annual_samples_per_day < 1 with ANNUAL_MEAN.
SolarOrbit GetSolarOrbit(const SolarInsParams& params);

}  // namespace radiation
}  // namespace FElib
