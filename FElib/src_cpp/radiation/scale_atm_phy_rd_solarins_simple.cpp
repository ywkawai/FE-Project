#include "radiation/scale_atm_phy_rd_solarins_simple.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include "common/scale_const.hpp"

namespace FElib {
namespace radiation {

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("SolarInsSimple: " + msg); }

bool IsLeapYear(int year) { return (year % 4 == 0 && year % 100 != 0) || year % 400 == 0; }

int DaysInMonth(int year, int month)
{
    constexpr int ndays_normal[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    return month == 2 && IsLeapYear(year) ? 29 : ndays_normal[month - 1];
}

}  // namespace

std::vector<std::array<int, 6>> AnnualSampleDates(int year, int per_day)
{
    if (per_day < 1) Invalid("ANNUAL_SAMPLES_PER_DAY must be positive");
    std::vector<std::array<int, 6>> dates;
    for (int month = 1; month <= 12; ++month) {
        for (int day = 1; day <= DaysInMonth(year, month); ++day) {
            for (int i = 0; i < per_day; ++i) {
                // midpoint sampling within each day
                const int second = std::clamp(static_cast<int>(86400.0 * (i + 0.5) / per_day), 0, 86399);
                dates.push_back({year, month, day, second / 3600, second % 3600 / 60, second % 60});
            }
        }
    }
    return dates;
}

Real DailyMeanInsolation(Real lat, Real solar_constant, const OrbitState& s)
{
    const Real PI = common::Const().PI;
    constexpr Real POLE_EPS = 100.0 * std::numeric_limits<Real>::epsilon();
    const Real sin_lat = std::sin(lat), cos_lat = std::cos(lat);
    Real h0;  // the hour angle of the sunset
    if (std::abs(cos_lat) <= POLE_EPS || std::abs(s.cos_decl) <= POLE_EPS) {
        h0 = sin_lat * s.sin_decl > 0.0 ? PI : 0.0;
    } else {
        // >= 1: polar night, <= -1: polar day
        const Real cos_h0 = -(sin_lat * s.sin_decl) / (cos_lat * s.cos_decl);
        h0 = std::acos(std::clamp(cos_h0, -1.0, 1.0));
    }
    const Real solins = solar_constant * s.re_factor / PI *
                        (h0 * sin_lat * s.sin_decl + std::sin(h0) * cos_lat * s.cos_decl);
    return std::max(0.0, solins);
}

SolarInsSimple::SolarInsSimple(const SolarInsParams& params, const SolarOrbit& orbit) : params_(params), orbit_(orbit)
{
    const std::string& type = params.solarins_type;
    if (type != "CONST" && type != "ANNUAL_MEAN" && type != "FRIERSON2006") {
        Invalid("SOLARINS_TYPE is not supported: " + type);
    }
    if (type == "ANNUAL_MEAN" && orbit.samples.empty()) Invalid("ANNUAL_MEAN needs the samples of the orbit");
}

Real SolarInsSimple::Get(Real lat) const
{
    if (params_.solarins_type == "CONST") return params_.const_flux;
    if (params_.solarins_type == "FRIERSON2006") {
        const Real sin_lat = std::sin(lat);
        return 0.25 * orbit_.solar_constant *
               (1.0 + 0.25 * params_.frierson2006_delta_s * (1.0 - 3.0 * sin_lat * sin_lat));
    }
    // ANNUAL_MEAN
    Real sum_flux = 0.0;
    for (const OrbitState& s : orbit_.samples) sum_flux += DailyMeanInsolation(lat, orbit_.solar_constant, s);
    return sum_flux / static_cast<Real>(orbit_.samples.size());
}

void SolarInsSimple::Get(MeshField2D& SOLINS) const
{
    for (int n = 0; n < SOLINS.LocalMeshNum(); ++n) {
        const auto& lmesh = SOLINS.Local(n).Mesh();
        const auto lat = lmesh.lat();
        const auto solins = SOLINS.Local(n).val();
        // The value is kept while the latitude is the same: on a regional mesh, the annual mean is calculated once.
        Real lat_now = lat(0, 0), solins_now = Get(lat_now);
        for (int ke = 0; ke < lmesh.Ne(); ++ke) {
            for (std::size_t p = 0; p < solins.extent(0); ++p) {
                if (lat(p, ke) != lat_now) {
                    lat_now = lat(p, ke);
                    solins_now = Get(lat_now);
                }
                solins(p, ke) = solins_now;
            }
        }
    }
    SOLINS.UpdateDevice();
}

}  // namespace radiation
}  // namespace FElib
