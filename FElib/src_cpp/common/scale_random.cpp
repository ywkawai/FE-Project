/*
 * @par Description
 * See scale_random.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "common/scale_random.hpp"

namespace FElib {
namespace common {

Random::Random(std::uint64_t seed, int rank)
{
    // seed_seq takes 32 bits of each value
    std::seed_seq seq{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32),
                      static_cast<std::uint32_t>(rank)};
    engine_.seed(seq);
}

}  // namespace common
}  // namespace FElib
