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
