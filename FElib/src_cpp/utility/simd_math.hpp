/*
 * @par Description
 * Vector variants of the math functions on the host.
 *
 * gfortran calls the vector variants of glibc (libmvec, e.g. _ZGVbN2vv_pow)
 * for `**` in vectorized loops; for C/C++, glibc declares them (math-vector.h)
 * only with -ffast-math, so std::pow stays a scalar call and the loops that
 * use it are several times slower than in the Fortran version. Here pow is
 * declared again with the simd attribute, as math-vector.h does, for GCC on
 * x86_64 (no other compiler: nvc++ also defines __GNUC__); exp and sin likewise.
 *
 * The vector variant is used in `omp simd` loops (the host launchers of
 * utility/parallel_for.hpp in an OpenMP build); in loops vectorized without
 * `omp simd`, GCC also needs -fno-math-errno (CXXFLAGS_NOMATHERRNO, given to
 * the translation units that include this header).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>

#if defined(__GNUC__) && !defined(__clang__) && !defined(__NVCOMPILER) && !defined(__INTEL_COMPILER) && \
    !defined(__INTEL_LLVM_COMPILER) && defined(__x86_64__) && !defined(__FAST_MATH__) && !defined(_OPENACC)
extern "C" __attribute__((__simd__("notinbranch"))) double pow(double, double) noexcept;
extern "C" __attribute__((__simd__("notinbranch"))) double exp(double) noexcept;
extern "C" __attribute__((__simd__("notinbranch"))) double sin(double) noexcept;
#endif
