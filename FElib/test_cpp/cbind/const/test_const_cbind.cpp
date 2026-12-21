// Test of the C binding to scale_const, with a C++ main program:
// ScaleSetup() (MPI, IO, CONST_setup on the Fortran side) -> ConstSyncFromFortran()
// -> compare Const() with the expected values -> ScaleFinalize().
//
// Usage:
//   test_const_cbind default            no configuration file: the Fortran
//                                       defaults must equal DefaultConstTable()
//   test_const_cbind changed test.conf  PARAM_CONST of test.conf
//                                       (GRAV=9.81, Rdry=287.0,
//                                       SmallPlanetFactor=10) must reach C++

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>

#include "cpp_test_harness.hpp"
#include "scale_cbind_scalelib.hpp"
#include "scale_const.hpp"
#include "scale_sparsemat.hpp"

using FElib::common::Const;
using FElib::common::ConstSyncFromFortran;
using FElib::common::ConstTable;
using FElib::common::DefaultConstTable;
using FElib::common::DefaultSparseMatEps;
using FElib::common::ScaleFinalize;
using FElib::common::ScaleSetup;
using namespace FElib::test;

namespace {

constexpr int kNumFields = sizeof(ConstTable) / sizeof(double);

const double* Fields(const ConstTable& c) { return reinterpret_cast<const double*>(&c); }

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

// Derived constants may differ in the last bits between C++ and Fortran,
// depending on FMA contraction (see DefaultConstTable()).
bool NearlyEqual(double a, double b) { return a == b || std::abs(a - b) <= 4.0 * DBL_EPSILON * std::max(std::abs(a), std::abs(b)); }

//! Every field within a few ulp; also reports how many differ in their bits.
void CheckAllNear(const ConstTable& got, const ConstTable& want, const std::string& what)
{
    int ndiff = 0;
    int nbits = 0;
    for (int i = 0; i < kNumFields; ++i) {
        const double g = Fields(got)[i];
        const double w = Fields(want)[i];
        if (!SameBits(g, w)) {
            ++nbits;
            std::cout << std::setprecision(17) << "    field " << i << ": got " << g << ", want " << w
                      << (NearlyEqual(g, w) ? " (last bits only)" : " (DIFFERENT)") << "\n";
        }
        if (!NearlyEqual(g, w)) ++ndiff;
    }
    std::cout << "    " << (kNumFields - nbits) << " of " << kNumFields << " fields are bitwise equal\n";
    Check(ndiff == 0, what);
}

void RunDefault()
{
    std::cout << "-- default (no configuration file)\n";
    const ConstTable d = DefaultConstTable();
    CheckAllNear(Const(), d, "before sync: Const() == DefaultConstTable()");

    ConstSyncFromFortran();
    const ConstTable& c = Const();
    // The C++ defaults reproduce CONST_setup (exactly for the values set directly).
    CheckAllNear(c, d, "after sync: Fortran CONST_setup defaults == DefaultConstTable()");
    Check(c.EPS == d.EPS && c.EPS1 == d.EPS1 && c.HUGE_ == d.HUGE_ && c.UNDEF == d.UNDEF,
          "EPS, EPS1, HUGE and UNDEF are exact");
    Check(c.GRAV == d.GRAV && c.Rdry == d.Rdry && c.RADIUS == d.RADIUS && c.OHM == d.OHM,
          "GRAV, Rdry, RADIUS and OHM are exact");
    Check(DefaultSparseMatEps() == 500.0 * c.EPS, "SparseMat default eps == 500 * CONST_EPS");
}

void RunChanged()
{
    std::cout << "-- changed (PARAM_CONST of test.conf)\n";
    const ConstTable d = DefaultConstTable();
    ConstSyncFromFortran();
    const ConstTable& c = Const();

    // Expected values, with the operations of CONST_setup.
    ConstTable want = d;
    want.GRAV = 9.81;
    want.Rdry = 287.0;
    want.RADIUS = d.RADIUS / 10.0;
    want.OHM = d.OHM * 10.0;
    want.CVdry = want.CPdry - want.Rdry;
    want.LAPSdry = want.GRAV / want.CPdry;
    want.EPSvap = want.Rdry / want.Rvap;
    want.EPSTvap = 1.0 / want.EPSvap - 1.0;
    want.SOUND = std::sqrt(want.CPdry * want.Rdry / (want.CPdry - want.Rdry) * want.TEM00);

    Check(c.GRAV == 9.81 && c.Rdry == 287.0, "GRAV and Rdry are taken from PARAM_CONST");
    Check(c.RADIUS == d.RADIUS / 10.0 && c.OHM == d.OHM * 10.0, "SmallPlanetFactor scales RADIUS and OHM");
    Check(NearlyEqual(c.LAPSdry, want.LAPSdry) && NearlyEqual(c.CVdry, want.CVdry), "derived LAPSdry and CVdry follow");
    Check(NearlyEqual(c.EPSvap, want.EPSvap) && NearlyEqual(c.EPSTvap, want.EPSTvap), "derived EPSvap and EPSTvap follow");
    Check(!NearlyEqual(c.SOUND, d.SOUND), "derived SOUND changes with Rdry");
    CheckAllNear(c, want, "every field == expected (unchanged ones keep their defaults)");
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc < 2 || (std::string(argv[1]) != "default" && std::string(argv[1]) != "changed")) {
        std::cerr << "usage: " << argv[0] << " default | changed <conf>\n";
        return 2;
    }
    const std::string mode = argv[1];
    const std::string conf = (argc > 2) ? argv[2] : "";

    const auto proc = ScaleSetup("test_const_cbind", conf);
    Check(proc.nprocs >= 1 && proc.myrank >= 0 && proc.myrank < proc.nprocs, "ScaleSetup returns a valid rank");

    int ret = 0;
    try {
        ret = RunTestMain("test_const_cbind (" + mode + ")", [&] {
            if (mode == "default") {
                RunDefault();
            } else {
                RunChanged();
            }
        });
    } catch (const std::exception& e) {
        std::cerr << "exception: " << e.what() << "\n";
        ret = 1;
    }

    ScaleFinalize();
    return ret;
}
