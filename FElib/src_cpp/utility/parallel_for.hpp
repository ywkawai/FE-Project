/*
 * @par Description
 * Kernel launchers: run a lambda over an index space on the device
 * (OpenACC), or on the host (OpenMP if enabled) when built without OpenACC.
 *
 * The launcher owns the loop order; the lambda only receives the indices,
 * first index first, e.g.
 *
 *   ParallelFor(Nh*Nh, Nv, Ne, [=](std::size_t ij, std::size_t k, std::size_t ke) {
 *       out(ij, k, ke) = in(ij, k, ke) * 2.0;
 *   });
 *
 * The first index is the innermost (fastest) loop, matching the column-major
 * views (view.hpp), so neighboring threads/iterations touch neighboring memory.
 *
 * Two mappings are provided; which is faster depends on the kernel and the
 * polynomial order (see utility/PORTING_STATUS.md §7-1), so choose per kernel:
 *   - ParallelFor:            flat. Every index point is one thread
 *                             (OpenACC: gang vector collapse over all loops).
 *   - ParallelForGangVector:  hierarchical. Gangs over the outer indices,
 *                             vector lanes over the first index.
 *
 * Rules for the lambda:
 *   - Capture by value ([=]). Views must be DeviceSpace views (or raw device
 *     pointers): the launcher runs on the device when built with OpenACC.
 *   - Iterations must be independent (no reductions yet). On the host the
 *     innermost loop is an `omp simd` loop, which relies on this too.
 *
 * Host (OpenMP or serial): each thread works on its own copy of the lambda,
 * so that the compiler sees the captured views as local values; reading them
 * through the shared lambda object, it cannot rule out that the stores of the
 * loop body change them and reloads them in every iteration, which keeps the
 * innermost loop from being vectorized.
 *
 * Every launch is enqueued on queue q (default kQueueDefault = 1; async).
 * Call Fence(q) before reading the results on the host.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "utility/device.hpp"

namespace FElib {
namespace utility {

//! Below this many points, host (OpenMP) launches run serially.
inline constexpr std::size_t kHostParallelMinPoints = 10000;

// ---------------------------------------------------------------------------
// Flat mapping
// ---------------------------------------------------------------------------

template <typename F>
void ParallelFor(std::size_t n0, F f, Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
#pragma acc parallel loop gang vector firstprivate(f) async(aq)
    for (std::size_t i0 = 0; i0 < n0; ++i0) {
        f(i0);
    }
#else
    (void)q;
#ifdef _OPENMP
#pragma omp parallel if (n0 >= kHostParallelMinPoints)
#endif
    {
        const F fl = f;
#ifdef _OPENMP
#pragma omp for simd
#endif
        for (std::size_t i0 = 0; i0 < n0; ++i0) {
            fl(i0);
        }
    }
#endif
}

template <typename F>
void ParallelFor(std::size_t n0, std::size_t n1, F f, Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
#pragma acc parallel loop gang vector collapse(2) firstprivate(f) async(aq)
    for (std::size_t i1 = 0; i1 < n1; ++i1) {
        for (std::size_t i0 = 0; i0 < n0; ++i0) {
            f(i0, i1);
        }
    }
#else
    (void)q;
    // The innermost loop is left out of the OpenMP work sharing so that each
    // thread runs contiguous, vectorizable runs.
#ifdef _OPENMP
#pragma omp parallel if (n0 * n1 >= kHostParallelMinPoints)
#endif
    {
        const F fl = f;
#ifdef _OPENMP
#pragma omp for
#endif
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
#ifdef _OPENMP
#pragma omp simd
#endif
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                fl(i0, i1);
            }
        }
    }
#endif
}

template <typename F>
void ParallelFor(std::size_t n0, std::size_t n1, std::size_t n2, F f, Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
#pragma acc parallel loop gang vector collapse(3) firstprivate(f) async(aq)
    for (std::size_t i2 = 0; i2 < n2; ++i2) {
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                f(i0, i1, i2);
            }
        }
    }
#else
    (void)q;
#ifdef _OPENMP
#pragma omp parallel if (n0 * n1 * n2 >= kHostParallelMinPoints)
#endif
    {
        const F fl = f;
#ifdef _OPENMP
#pragma omp for collapse(2)
#endif
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
#ifdef _OPENMP
#pragma omp simd
#endif
                for (std::size_t i0 = 0; i0 < n0; ++i0) {
                    fl(i0, i1, i2);
                }
            }
        }
    }
#endif
}

// ---------------------------------------------------------------------------
// Hierarchical mapping: gangs over the outer indices, vector over i0
// ---------------------------------------------------------------------------

template <typename F>
void ParallelForGangVector(std::size_t n0, std::size_t n1, F f, Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
#pragma acc parallel loop gang firstprivate(f) async(aq)
    for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
        for (std::size_t i0 = 0; i0 < n0; ++i0) {
            f(i0, i1);
        }
    }
#else
    ParallelFor(n0, n1, f, q);
#endif
}

template <typename F>
void ParallelForGangVector(std::size_t n0, std::size_t n1, std::size_t n2, F f, Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
#pragma acc parallel loop gang collapse(2) firstprivate(f) async(aq)
    for (std::size_t i2 = 0; i2 < n2; ++i2) {
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                f(i0, i1, i2);
            }
        }
    }
#else
    ParallelFor(n0, n1, n2, f, q);
#endif
}

}  // namespace utility
}  // namespace FElib
