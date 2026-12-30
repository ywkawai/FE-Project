#include "radiation/scale_cbind_atmos_solarins.hpp"

extern "C" {
void felib_cbind_atmos_solarins_setup(double basepoint_lon, double basepoint_lat, int iyear, double* solar_constant);
void felib_cbind_atmos_solarins_ecliptic_longitude(double* Re_factor, double* sinDEC, double* cosDEC, const int* date,
                                                   int offset_year);
}

namespace FElib {
namespace radiation {

SolarOrbit GetSolarOrbit(const SolarInsParams& params)
{
    SolarOrbit orbit;
    // The longitude and the latitude are not used: only the state of the orbit is.
    felib_cbind_atmos_solarins_setup(0.0, 0.0, params.orbit_reference_year, &orbit.solar_constant);
    if (params.solarins_type != "ANNUAL_MEAN") return orbit;
    for (const auto& date : AnnualSampleDates(params.annual_mean_year, params.annual_samples_per_day)) {
        OrbitState s{};
        felib_cbind_atmos_solarins_ecliptic_longitude(&s.re_factor, &s.sin_decl, &s.cos_decl, date.data(), 0);
        orbit.samples.push_back(s);
    }
    return orbit;
}

}  // namespace radiation
}  // namespace FElib
