// Unit test of the namelist reader (FElib/src_cpp/common/scale_namelist.{hpp,cpp}).

#include <array>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "scale_namelist.hpp"

using FElib::common::Namelist;
using FElib::common::NamelistError;
using FElib::common::NamelistVars;
using FElib::common::FormatNamelist;
using namespace FElib::test;

namespace {

// The configuration file of sample/advect1d, with groups read by Fortran.
const char* const kConf = R"(
#### test of advection (comments outside groups are skipped)
&PARAM_IO
 IO_LOG_BASENAME = 'LOG',
 IO_LOG_ALLNODE  = .false.,
/

&PARAM_TEST
  NeGX = 16, PolyOrder = 3,  ! two keys on a line
  TINTEG_SCHEME_TYPE = "ERK_SSP_3s3o",
  InitShapeName     = 'gaussian-hill',
  InitShapeParams   = 0.5D0, 0.1D0,
  InitGPMatPolyOrder = 7
  ADV_VEL = -1.25E+0,
  Do_NumErrorAnalysis = .T.,
/

&HISTORY_ITEM name='q' /
&HISTORY_ITEM name="qexact", taverage = F /
&param_misc
  title = 'it''s a "test" / with slash, comma = and ! bang',
  vals(2) = 7 8,
  vals(1) = 1,
  flags = .false. T,
  x = 1.5d-3
&end
)";

void TestBasic()
{
    std::cout << "-- TestBasic\n";
    const Namelist nml = Namelist::FromString(kConf);
    Check(nml.HasGroup("PARAM_TEST") && nml.HasGroup("param_test"), "the groups are found, case-insensitively");
    Check(!nml.HasGroup("PARAM_NONE"), "an absent group is not found");

    const auto& g = nml.Group("PARAM_TEST");
    Check(g.Get("NeGX", 2) == 16 && g.Get("negx", 2) == 16, "integer, case-insensitive key");
    Check(g.Get("PolyOrder", 1) == 3, "a second key on the same line");
    Check(g.Get("TINTEG_SCHEME_TYPE", "x") == "ERK_SSP_3s3o", "a string in double quotes");
    Check(g.Get("InitShapeName", std::string("sin")) == "gaussian-hill", "a string in single quotes");
    const std::vector<double> p = g.GetArray("InitShapeParams", std::vector<double>{1.0, 0.0});
    Check(p.size() == 2 && p[0] == 0.5 && p[1] == 0.1, "a real array with the D exponent");
    Check(g.Get("InitGPMatPolyOrder", 3) == 7, "a value without a trailing comma");
    Check(g.Get("ADV_VEL", 1.0) == -1.25, "a negative real with the E exponent");
    Check(g.Get("Do_NumErrorAnalysis", false) == true, "the logical .T.");
    Check(g.Get("Absent", 42) == 42 && g.Get("Absent", 0.5) == 0.5 && g.Get("Absent", true) &&
              g.Get("Absent", "def") == "def",
          "the defaults of absent keys");
    g.CheckKeys({"NeGX", "PolyOrder", "TINTEG_SCHEME_TYPE", "InitShapeName", "InitShapeParams",
                 "InitGPMatPolyOrder", "ADV_VEL", "Do_NumErrorAnalysis"});
    Check(true, "CheckKeys accepts the known keys");
    CheckThrows([&] { g.CheckKeys({"NeGX"}); }, "CheckKeys rejects an unknown key");
    CheckThrows([&] { (void)g.Get("InitShapeParams", 0.0); }, "a list read as a scalar");
    CheckThrows([&] { (void)g.Get("InitShapeName", 0); }, "a string read as an integer");
    CheckThrows([&] { (void)g.Get("ADV_VEL", 0); }, "a real read as an integer");

    const auto items = nml.Groups("HISTORY_ITEM");
    Check(items.size() == 2 && items[0]->Get("name", "") == "q" && items[1]->Get("name", "") == "qexact" &&
              items[1]->Get("taverage", true) == false,
          "repeated groups on one line each");

    const auto& m = nml.Group("PARAM_MISC");
    Check(m.Get("title", "") == "it's a \"test\" / with slash, comma = and ! bang",
          "a string with a doubled quote, '/', ',', '=' and '!'");
    const std::vector<int> v = m.GetArray("vals", std::vector<int>{0, 0, 0, 0});
    Check(v == std::vector<int>({1, 7, 8, 0}), "array elements from an index, separated by blanks, the rest kept");
    const std::vector<int> v1 = m.GetArray("vals", std::vector<int>{});
    Check(v1 == std::vector<int>({1, 7, 8}), "the array is extended to the elements given");
    const std::vector<bool> f = m.GetArray("flags", std::vector<bool>{true, true, true});
    Check(f == std::vector<bool>({false, true, true}), "a logical array");
    Check(m.Get("x", 0.0) == 1.5e-3, "a real with the lower-case d exponent; the group ends with &end");

    const auto& e = nml.Group("PARAM_NONE");
    Check(e.Keys().empty() && e.Get("NeGX", 5) == 5, "an absent group gives the defaults");
}

void TestLastWins()
{
    std::cout << "-- TestLastWins\n";
    const Namelist nml = Namelist::FromString("&G a = 1, a = 2 /\n");
    Check(nml.Group("G").Get("a", 0) == 2, "the last assignment of a key wins");
}

void TestErrors()
{
    std::cout << "-- TestErrors\n";
    CheckThrows([] { Namelist::FromString("&G a = 1,\n"); }, "a group not closed");
    CheckThrows([] { Namelist::FromString("&G a = 'abc /\n"); }, "an unterminated string");
    CheckThrows([] { Namelist::FromString("&G a 1 /\n"); }, "a key without '='");
    CheckThrows([] { Namelist::FromString("&G a = /\n"); }, "a key without a value");
    CheckThrows([] { Namelist::FromString("&G a = 3*1.0 /\n"); }, "a repeat count");
    CheckThrows([] { Namelist::FromString("&G a = 1,,3 /\n"); }, "a null value");
    CheckThrows([] { Namelist::FromString("&G a(0) = 1 /\n"); }, "an index below 1");
    CheckThrows([] { Namelist::FromFile("/nonexistent/test.conf"); }, "a missing file");
    bool has_where = false;
    try {
        Namelist::FromString("&G\n a = 1\n b = /\n");
    } catch (const NamelistError& e) {
        has_where = std::string(e.what()).find("line 3") != std::string::npos;
    }
    Check(has_where, "the error message gives the line");
}

void TestReadGroup()
{
    std::cout << "-- TestReadGroup\n";
    const Namelist nml = Namelist::FromString(kConf);
    int NeGX = 2, PolyOrder = 1, Absent = 9;
    std::string scheme = "ERK_SSP_3s3o", shape = "sin";
    std::vector<double> params = {1.0, 0.0};
    int gp = -1;
    double vel = 1.0;
    bool err = false;
    const NamelistVars vars = {{"NeGX", NeGX}, {"PolyOrder", PolyOrder}, {"TINTEG_SCHEME_TYPE", scheme},
                               {"InitShapeName", shape}, {"InitShapeParams", params}, {"InitGPMatPolyOrder", gp},
                               {"ADV_VEL", vel}, {"Do_NumErrorAnalysis", err}, {"Absent", Absent}};
    Check(nml.ReadGroup("param_test", vars), "ReadGroup finds the group");
    Check(NeGX == 16 && PolyOrder == 3 && scheme == "ERK_SSP_3s3o" && shape == "gaussian-hill" &&
              params == std::vector<double>({0.5, 0.1}) && gp == 7 && vel == -1.25 && err && Absent == 9,
          "ReadGroup sets the variables given and keeps the others");
    Check(FormatNamelist("PARAM_TEST", vars) ==
              "&PARAM_TEST NeGX=16, PolyOrder=3, TINTEG_SCHEME_TYPE='ERK_SSP_3s3o', InitShapeName='gaussian-hill', "
              "InitShapeParams=0.5,0.1, InitGPMatPolyOrder=7, ADV_VEL=-1.25, Do_NumErrorAnalysis=T, Absent=9 /",
          "FormatNamelist");
    int a = 5;
    Check(!nml.ReadGroup("PARAM_NONE", {{"a", a}}) && a == 5, "ReadGroup of an absent group keeps the values");
    CheckThrows([&] { nml.ReadGroup("PARAM_TEST", {{"NeGX", a}}); }, "ReadGroup rejects an unknown key");
    std::vector<bool> flags = {true, true, true};
    std::vector<int> vals;
    std::string title;
    double x = 0.0;
    nml.ReadGroup("PARAM_MISC", {{"title", title}, {"vals", vals}, {"flags", flags}, {"x", x}});
    Check(vals == std::vector<int>({1, 7, 8}) && flags == std::vector<bool>({false, true, true}) && x == 1.5e-3,
          "ReadGroup of arrays");

    std::array<double, 2> fixed2 = {9.0, 9.0};
    std::array<int, 4> fixed4 = {0, 0, 0, 0};
    nml.ReadGroup("PARAM_TEST", {{"InitShapeParams", fixed2}, {"NeGX", fixed4}, {"PolyOrder", a},
                                 {"TINTEG_SCHEME_TYPE", title}, {"InitShapeName", title}, {"InitGPMatPolyOrder", a},
                                 {"ADV_VEL", x}, {"Do_NumErrorAnalysis", err}});
    Check(fixed2 == std::array<double, 2>({0.5, 0.1}) && fixed4 == std::array<int, 4>({16, 0, 0, 0}),
          "ReadGroup of std::array keeps the elements not given");
    Check(FormatNamelist("G", {{"p", fixed2}, {"b", flags}}) == "&G p=0.5,0.1, b=F,T,T /", "FormatNamelist of std::array");
    std::array<int, 2> small = {0, 0};
    CheckThrows([&] { nml.ReadGroup("PARAM_MISC", {{"title", title}, {"vals", small}, {"flags", flags}, {"x", x}}); },
                "ReadGroup rejects more values than the size of a std::array");
}

void TestFile()
{
    std::cout << "-- TestFile\n";
    const std::string path = "test_namelist_tmp.conf";
    {
        std::ofstream ofs(path);
        ofs << kConf;
    }
    const Namelist nml = Namelist::FromFile(path);
    std::remove(path.c_str());
    Check(nml.Group("PARAM_TEST").Get("NeGX", 0) == 16, "FromFile reads the same groups");
}

}  // namespace

int main()
{
    return RunTestMain("test_namelist_cpp", [] {
        TestBasic();
        TestLastWins();
        TestErrors();
        TestReadGroup();
        TestFile();
    });
}
