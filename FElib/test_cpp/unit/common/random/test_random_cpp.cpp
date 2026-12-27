/*
 * @par Description
 * Unit test of common::Random (FElib/src_cpp/common/scale_random.*): the range and the mean of the
 * numbers, and the dependence on the seed and the rank.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <vector>

#include "common/scale_random.hpp"
#include "cpp_test_harness.hpp"

using namespace FElib::test;
using FElib::common::Random;

namespace {

std::vector<double> Take(Random r, int n)
{
    std::vector<double> v;
    for (int i = 0; i < n; ++i) v.push_back(r.Uniform());
    return v;
}

void TestValues()
{
    const auto v = Take(Random(1, 0), 100000);
    bool in_range = true;
    double mean = 0.0, var = 0.0;
    for (const double x : v) {
        in_range = in_range && x >= 0.0 && x < 1.0;
        mean += x / static_cast<double>(v.size());
        var += (x - 0.5) * (x - 0.5) / static_cast<double>(v.size());
    }
    Check(in_range, "the numbers are in [0, 1)");
    Check(std::abs(mean - 0.5) < 5e-3 && std::abs(var - 1.0 / 12.0) < 2e-3, "mean 1/2 and variance 1/12");
    Check(Take(Random(1, 0), 10) == Take(Random(1, 0), 10), "the same seed and rank: the same numbers");
    Check(Take(Random(1, 0), 10) != Take(Random(1, 1), 10), "another rank: other numbers");
    Check(Take(Random(1, 0), 10) != Take(Random(2, 0), 10), "another seed: other numbers");
}

}  // namespace

int main()
{
    return RunTestMain("test_random_cpp", [] {
        TestValues();
    });
}
