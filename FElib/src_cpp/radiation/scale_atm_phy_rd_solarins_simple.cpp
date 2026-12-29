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

int DaysInMonth(int year, int month)
{
    constexpr int kDays[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    const bool leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    return month == 2 && leap ? 29 : kDays[month - 1];
}

}  // namespace

std::vector<std::array<int, 6>> AnnualSampleDates(int year, int per_day)
{
    if (per_day < 1) Invalid("ANNUAL_SAMPLES_PER_DAY must be positive");
    std::vector<std::array<int, 6>> dates;
    for (int month = 1; month <= 12; ++month) {
        for (int day = 1; day <= DaysInMonth(year, month); ++day) {
            for (int i = 0; i < per_day; ++i) {
                const int sec = std::clamp(static_cast<int>(86400.0 * (i + 0.5) / per_day), 0, 86399);
                dates.push_back({year, month, day, sec / 3600, sec % 3600 / 60, sec % 60});
            }
        }
    }
    return dates;
}

Real DailyMeanInsolation(Real lat, Real solar_constant, const OrbitState& s)
{
    const Real pi = common::Const().PI, eps = 100.0 * std::numeric_limits<Real>::epsilon();
    const Real sin_lat = std::sin(lat), cos_lat = std::cos(lat);
    Real h0;  // the hour angle of the sunset
    if (std::abs(cos_lat) <= eps || std::abs(s.cos_decl) <= eps) {
        h0 = sin_lat * s.sin_decl > 0.0 ? pi : 0.0;
    } else {
        // cos h0 >= 1: polar night, <= -1: polar day
        h0 = std::acos(std::clamp(-(sin_lat * s.sin_decl) / (cos_lat * s.cos_decl), -1.0, 1.0));
    }
    return std::max(0.0, solar_constant * s.re_factor / pi *
                             (h0 * sin_lat * s.sin_decl + std::sin(h0) * cos_lat * s.cos_decl));
}

SolarInsSimple::SolarInsSimple(const SolarInsParams& params, const SolarOrbit& orbit) : params_(params), orbit_(orbit)
{
    const std::string& t = params.solarins_type;
    if (t != "CONST" && t != "ANNUAL_MEAN" && t != "FRIERSON2006") Invalid("SOLARINS_TYPE is not supported: " + t);
    if (t == "ANNUAL_MEAN" && orbit.samples.empty()) Invalid("ANNUAL_MEAN needs the samples of the orbit");
}

Real SolarInsSimple::Get(Real lat) const
{
    if (params_.solarins_type == "CONST") return params_.const_flux;
    if (params_.solarins_type == "FRIERSON2006") {
        const Real s = std::sin(lat);
        return 0.25 * orbit_.solar_constant * (1.0 + 0.25 * params_.frierson2006_delta_s * (1.0 - 3.0 * s * s));
    }
    Real sum = 0.0;
    for (const OrbitState& o : orbit_.samples) sum += DailyMeanInsolation(lat, orbit_.solar_constant, o);
    return sum / static_cast<Real>(orbit_.samples.size());
}

void SolarInsSimple::Get(MeshField2D& SOLINS) const
{
    for (int n = 0; n < SOLINS.LocalMeshNum(); ++n) {
        const auto& lc = SOLINS.Local(n).Mesh();
        const auto lat = lc.lat();
        const auto v = SOLINS.Local(n).val();
        for (std::size_t ke = 0; ke < static_cast<std::size_t>(lc.Ne()); ++ke) {
            for (std::size_t p = 0; p < v.extent(0); ++p) {
                // the same as the previous node on a regional mesh, where the annual mean is calculated once
                const bool same = p + ke > 0 && lat(p, ke) == (p > 0 ? lat(p - 1, ke) : lat(v.extent(0) - 1, ke - 1));
                v(p, ke) = !same ? Get(lat(p, ke)) : p > 0 ? v(p - 1, ke) : v(v.extent(0) - 1, ke - 1);
            }
        }
    }
    SOLINS.UpdateDevice();
}

}  // namespace radiation
}  // namespace FElib
