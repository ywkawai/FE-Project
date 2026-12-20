// Unit test of scale_const (FElib/src_cpp/common/scale_const.{hpp,cpp}) without
// the SCALE library: the default table and Const() before any synchronization
// with Fortran. The comparison with the Fortran values is done by
// FElib/test/common/const_cbind (make test_cbind).

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <string>

#include "cpp_test_harness.hpp"
#include "scale_const.hpp"
#include "scale_sparsemat.hpp"

using FElib::common::Const;
using FElib::common::ConstTable;
using FElib::common::DefaultConstTable;
using FElib::common::DefaultSparseMatEps;
using namespace FElib::test;

namespace {

// Derived constants may differ in the last bits depending on FMA contraction
// (see DefaultConstTable()), so they are compared within a few ulp.
bool NearlyEqual(double a, double b) { return a == b || std::abs(a - b) <= 4.0 * DBL_EPSILON * std::max(std::abs(a), std::abs(b)); }

void TestDefaults()
{
    std::cout << "-- TestDefaults\n";
    const ConstTable c = DefaultConstTable();

    // Values set directly by CONST_setup (no PARAM_CONST): exact.
    Check(c.EPS == DBL_EPSILON, "EPS == epsilon(0.0_RP) == DBL_EPSILON");
    Check(c.EPS1 == 1.0 - DBL_EPSILON, "EPS1 == 1 - epsilon");
    Check(c.HUGE_ == DBL_MAX, "HUGE == huge(0.0_RP) == DBL_MAX");
    Check(c.UNDEF == -9.9999e30 && c.UNDEF8 == -9.9999e30, "UNDEF == UNDEF8 == -9.9999D30");
    Check(c.GRAV == 9.80665 && c.RADIUS == 6.37122e6 && c.OHM == 7.2920e-5, "GRAV, RADIUS, OHM");
    Check(c.Rdry == 287.04 && c.CPdry == 1004.64 && c.PRE00 == 1.0e5, "Rdry, CPdry, PRE00");
    Check(NearlyEqual(c.PI, 3.14159265358979323846), "PI");

    // Derived values (the same expressions as CONST_setup).
    Check(NearlyEqual(c.CVdry, c.CPdry - c.Rdry), "CVdry == CPdry - Rdry");
    Check(NearlyEqual(c.LAPSdry, c.GRAV / c.CPdry), "LAPSdry == GRAV / CPdry");
    Check(NearlyEqual(c.EPSvap, c.Rdry / c.Rvap) && NearlyEqual(c.EPSTvap, 1.0 / c.EPSvap - 1.0), "EPSvap, EPSTvap");
    Check(NearlyEqual(c.LHF0, c.LHS0 - c.LHV0), "LHF0 == LHS0 - LHV0");
    Check(NearlyEqual(c.LHF00, c.LHF0 - (c.CL - c.CI) * c.TEM00), "LHF00 == LHF0 - (CL - CI) * TEM00");
    Check(NearlyEqual(c.D2R * 180.0, c.PI), "D2R == PI / 180");
}

void TestConstStartsWithDefaults()
{
    std::cout << "-- TestConstStartsWithDefaults\n";
    const ConstTable d = DefaultConstTable();
    const double* got = reinterpret_cast<const double*>(&Const());
    const double* want = reinterpret_cast<const double*>(&d);
    int ndiff = 0;
    for (std::size_t i = 0; i < sizeof(ConstTable) / sizeof(double); ++i) {
        if (!NearlyEqual(got[i], want[i])) {
            std::cerr << std::setprecision(17) << "    field " << i << ": " << got[i] << " != " << want[i] << "\n";
            ++ndiff;
        }
    }
    Check(ndiff == 0, "Const() holds DefaultConstTable() until ConstSyncFromFortran()");
}

void TestSparseMatDefaultEps()
{
    std::cout << "-- TestSparseMatDefaultEps\n";
    // Fortran: EPS_ = CONST_EPS * 500 (FElib/src/common/scale_sparsemat.F90).
    Check(DefaultSparseMatEps() == 500.0 * Const().EPS, "DefaultSparseMatEps() == 500 * Const().EPS");
    Check(DefaultSparseMatEps() == 500.0 * DBL_EPSILON, "... == 500 * DBL_EPSILON with the default table");
}

}  // namespace

int main()
{
    return RunTestMain("test_const_cpp", [] {
        TestDefaults();
        TestConstStartsWithDefaults();
        TestSparseMatDefaultEps();
    });
}
