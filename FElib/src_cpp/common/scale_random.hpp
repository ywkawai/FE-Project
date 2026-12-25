/*
 * @par Description
 * Uniform random numbers for the initial disturbances: the counterpart of RANDOM_uniform of the
 * SCALE library (scalelib/src/common/scale_random.F90).
 *
 * The sequence depends only on the seed and the rank: it is the same with every compiler
 * (std::mt19937_64 is defined by the C++ standard).
 *
 * Differences from the Fortran version: the generator is not that of the Fortran compiler
 * (random_number), so the values are different from those of Fortran with the same settings.
 * The seed is given instead of read from the namelist PARAM_RANDOM, and the state is held by an
 * object instead of the module. RANDOM_normal and RANDOM_Knuth_shuffle are not ported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstdint>
#include <random>

namespace FElib {
namespace common {

class Random {
public:
    //! @param seed any value. @param rank rank of the process.
    Random(std::uint64_t seed, int rank);

    //! The next number, in [0, 1).
    double Uniform() { return static_cast<double>(engine_() >> 11) * 0x1.0p-53; }

private:
    std::mt19937_64 engine_;
};

}  // namespace common
}  // namespace FElib
