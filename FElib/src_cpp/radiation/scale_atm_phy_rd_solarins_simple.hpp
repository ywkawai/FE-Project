/*
 * @par Description
 * Idealized solar insolation at the top of the atmosphere, which depends only on the latitude: a constant,
 * the annual mean, and that of Frierson et al. (2006).
 * Ported from FElib/src/radiation/scale_atm_phy_rd_solarins_simple.F90.
 *
 * Differences from the Fortran version:
 *  - The parameters are given (SolarInsParams) instead of read from the namelist, and the orbit is given
 *    (SolarOrbit), so that this file does not need the SCALE library; GetSolarOrbit
 *    (scale_cbind_atmos_solarins.hpp) makes it with the SCALE library.
 *  - The insolation does not depend on the time: the caller calculates it once and keeps it, as Fortran
 *    does with CACHE_ANNUAL_MEAN = .true. (default). The case of .false., which gives the same values, is left out.
 *  - The cosine of the solar zenith angle, which is always UNDEF, is left out.
 *
 * @par Reference
 *  - Frierson, D.M.W., Held, I.M., and Zurita-Gotor, P. 2006:
 *    A gray-radiation aquaplanet moist GCM. Part I: Static stability and eddy scale.
 *    J. Atmos. Sci., 63, 2548-2566.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"

namespace FElib {
namespace radiation {

using data::MeshField2D;
using data::MeshField3D;
using Real = double;

//! Parameters (the Fortran namelist PARAM_ATMOS_SOLARINS_SIMPLE).
struct SolarInsParams {
    std::string solarins_type = "ANNUAL_MEAN";  //!< SOLARINS_TYPE: CONST, ANNUAL_MEAN or FRIERSON2006
    Real const_flux = 340.0;                    //!< CONST_FLUX [W/m2]
    int orbit_reference_year = 2000;            //!< ORBIT_REFERENCE_YEAR
    int annual_mean_year = 2000;                //!< ANNUAL_MEAN_YEAR
    int annual_samples_per_day = 1;             //!< ANNUAL_SAMPLES_PER_DAY
    Real frierson2006_delta_s = 1.4;            //!< FRIERSON2006_DELTA_s
};

//! The sun seen from the planet at a time.
struct OrbitState {
    Real re_factor;           //!< factor of the distance, 1 / rho^2
    Real sin_decl, cos_decl;  //!< of the solar declination
};

struct SolarOrbit {
    Real solar_constant = 0.0;        //!< [W/m2]
    std::vector<OrbitState> samples;  //!< over a year, for the annual mean
};

//! The times (year, month, day, hour, minute, second) of the samples in a year of the Gregorian calendar: the
//! midpoints of the per_day parts of each day.
//! @throws std::invalid_argument if per_day < 1.
std::vector<std::array<int, 6>> AnnualSampleDates(int year, int per_day);

//! The insolation averaged over a day [W/m2]. @param lat latitude [rad]
Real DailyMeanInsolation(Real lat, Real solar_constant, const OrbitState& s);

class SolarInsSimple {
public:
    //! @throws std::invalid_argument for an unknown type, or ANNUAL_MEAN without samples.
    SolarInsSimple(const SolarInsParams& params, const SolarOrbit& orbit);

    //! The insolation [W/m2]. @param lat latitude [rad]
    Real Get(Real lat) const;
    //! That at the nodes of the interior of the mesh, on the host and the device. The latitude of a regional mesh is 0.
    void Get(MeshField2D& SOLINS) const;

private:
    SolarInsParams params_;
    SolarOrbit orbit_;
};

}  // namespace radiation
}  // namespace FElib
