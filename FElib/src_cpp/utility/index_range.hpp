/*
 * @par Description
 * BoxRange<Rank>: a half-open index box [lo, hi) in each of Rank dimensions,
 * used to pass the part of a field to be processed (e.g. TimeIntRK::Advance).
 * Kernels over a box are launched with ParallelFor (parallel_for.hpp), adding
 * lo to the 0-based indices inside the lambda.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <cstddef>

namespace FElib {
namespace utility {

//! Half-open box [lo, hi) in each of Rank dimensions, 0-based.
//! Rank is `int` (not `std::size_t`) to match View and TimeIntRK, so that a
//! single Rank can be deduced consistently across them in generic code.
template <int Rank>
struct BoxRange {
    std::array<std::size_t, Rank> lo{};
    std::array<std::size_t, Rank> hi{};
};

}  // namespace utility
}  // namespace FElib
