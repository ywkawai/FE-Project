#include "scale_const.hpp"

#include <cmath>
#include <limits>

namespace FElib {
namespace common {

ConstTable DefaultConstTable()
{
    // Same values and the same order of operations as CONST_setup
    // (scalelib/src/common/scale_const.F90) without PARAM_CONST and with
    // CONST_SmallPlanetFactor = 1.
    ConstTable c{};
    c.PI = 4.0 * std::atan(1.0);
    c.D2R = c.PI / 180.0;
    c.R2D = 180.0 / c.PI;
    c.EPS = std::numeric_limits<double>::epsilon();
    c.EPS1 = 1.0 - std::numeric_limits<double>::epsilon();
    c.HUGE_ = std::numeric_limits<double>::max();
    c.UNDEF8 = -9.9999e30;
    c.UNDEF = c.UNDEF8;

    c.RADIUS = 6.37122e+6;
    c.OHM = 7.2920e-5;
    c.GRAV = 9.80665;

    c.STB = 5.670373e-8;
    c.KARMAN = 0.4;
    c.R = 8.31436;

    c.Mdry = 28.966;
    c.Rdry = 287.04;
    c.CPdry = 1004.64;
    c.CVdry = c.CPdry - c.Rdry;
    c.LAPS = 6.5e-3;
    c.LAPSdry = c.GRAV / c.CPdry;

    c.Mvap = 18.016;
    c.Rvap = 461.50;
    c.CPvap = 1846.00;
    c.CVvap = c.CPvap - c.Rvap;
    c.CL = 4218.0;
    c.CI = 2106.0;

    c.EPSvap = c.Rdry / c.Rvap;
    c.EPSTvap = 1.0 / c.EPSvap - 1.0;

    c.EMELT = 3.4e5;
    c.TMELT = 273.15;

    c.Pstd = 101325.0;
    c.PRE00 = 100000.0;
    c.Tstd = 288.15;
    c.TEM00 = 273.15;
    c.PPM = 1.e-6;

    c.LHV0 = 2.501e+6;
    c.LHS0 = 2.834e+6;
    c.LHF0 = c.LHS0 - c.LHV0;
    c.LHV00 = c.LHV0 - (c.CPvap - c.CL) * c.TEM00;
    c.LHS00 = c.LHS0 - (c.CPvap - c.CI) * c.TEM00;
    c.LHF00 = c.LHF0 - (c.CL - c.CI) * c.TEM00;

    c.PSAT0 = 610.78;
    c.DWATR = 1000.0;
    c.DICE = 916.8;

    c.SOUND = std::sqrt(c.CPdry * c.Rdry / (c.CPdry - c.Rdry) * c.TEM00);
    return c;
}

namespace {

ConstTable& Current()
{
    static ConstTable table = DefaultConstTable();
    return table;
}

}  // namespace

const ConstTable& Const() { return Current(); }

namespace const_detail {
void Set(const ConstTable& table) { Current() = table; }
}  // namespace const_detail

}  // namespace common
}  // namespace FElib
