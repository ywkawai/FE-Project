/*
 * @par Description
 * FELIB_OMP: an OpenMP directive in one line, ignored without OpenMP.
 *
 *   FELIB_OMP(omp parallel for schedule(static))
 *   for (std::size_t ke = 0; ke < ne; ++ke) { ... }
 *
 * is "#pragma omp parallel for schedule(static)" when the code is compiled
 * with OpenMP (_OPENMP defined), and nothing otherwise, so that a build
 * without OpenMP gives no warning of an unknown pragma (-Wunknown-pragmas of
 * -Wall). It is the counterpart of the "!$omp" lines of Fortran, which are
 * comments without OpenMP. The calls of the OpenMP runtime (omp_get_thread_num,
 * ...) and #include <omp.h> still need #ifdef _OPENMP.
 *
 * FELIB_OMP_SIMD(omp simd) is a simd directive, also kept without OpenMP when
 * FELIB_OPENMP_SIMD is defined (-fopenmp-simd), and FELIB_OMP_FOR_SIMD(nowait)
 * is "omp for simd nowait" in a parallel region (see below).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#ifdef _OPENMP
#define FELIB_OMP(...) _Pragma(#__VA_ARGS__)
#else
#define FELIB_OMP(...)
#endif

#if defined(_OPENMP) || defined(FELIB_OPENMP_SIMD)
#define FELIB_OMP_SIMD(...) _Pragma(#__VA_ARGS__)
#else
#define FELIB_OMP_SIMD(...)
#endif

// FELIB_OMP_FOR_SIMD(clauses): a loop of a parallel region (FELIB_OMP(omp parallel)) shared
// among the threads and vectorized: "#pragma omp for simd clauses" with OpenMP. With the simd
// directives only (FELIB_OPENMP_SIMD), where FELIB_OMP(omp parallel) is nothing, it is
// "#pragma omp simd" without the clauses (such as nowait) of the worksharing loop.
#define FELIB_OMP_STR(...) #__VA_ARGS__
#if defined(_OPENMP)
#define FELIB_OMP_FOR_SIMD(...) _Pragma(FELIB_OMP_STR(omp for simd __VA_ARGS__))
#elif defined(FELIB_OPENMP_SIMD)
#define FELIB_OMP_FOR_SIMD(...) _Pragma("omp simd")
#else
#define FELIB_OMP_FOR_SIMD(...)
#endif
