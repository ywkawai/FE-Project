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
 * For sums over the first index (e.g. integrals over the elements) which are
 * then used at its points, there is ParallelForWithSums (hierarchical).
 *
 * Rules for the lambda:
 *   - Capture by value ([=]). Views must be DeviceSpace views (or raw device
 *     pointers): the launcher runs on the device when built with OpenACC.
 *   - Iterations must be independent (to count nodes, use ParallelCount). On the host the
 *     innermost loop is an `omp simd` loop, which relies on this too.
 *
 * Device (OpenACC): the lambda is copied to device memory once per launch
 * and read from there: into a slot of a ring kept on the device (one
 * asynchronous transfer, see detail::StageLaunchArgBytes), or with copyin if it
 * does not fit (larger than 8 KiB, or not trivially copyable). With
 * firstprivate, nvc++ copied it into the shared memory of every gang (or the
 * local memory of every thread for the flat mapping), which made the kernels
 * with many captured views several times slower.
 *
 * Host (OpenMP): every launch opens a parallel region, however small the index
 * space, as the Fortran OpenMP loops do (with a lower bound, the meshes of
 * ~10^4 nodes per process ran on one thread).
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
#include <cstring>
#include <type_traits>

#include "utility/device.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace utility {

namespace detail {

#ifdef _OPENACC
//! Ring of device slots holding the lambdas of the launches on one queue: the
//! lambda is copied into a slot with one asynchronous transfer, and the kernel
//! reads it through deviceptr. With copyin(f), every launch also allocated and
//! freed the device copy and looked up the pointers it captures in the present
//! table: about 15 us more per launch on A100 (S4f), which bounded the time of
//! the small meshes. The slots are reused in order; before the ring wraps
//! around, the queue is waited for, so that no kernel or transfer still uses
//! the slot. Host launches from one thread at a time only.
inline constexpr std::size_t kLaunchArgSlotBytes = 8192;
inline constexpr int kLaunchArgSlots = 256;
inline constexpr int kLaunchArgQueues = 16;  //!< rings for the sync queue and queues 0..14

//! Copies bytes at src to a device slot of queue aq; nullptr if there is no
//! ring for aq or the slot is too small (the caller then uses copyin).
inline void* StageLaunchArgBytes(const void* src, std::size_t bytes, int aq)
{
    struct Ring {
        char* h = nullptr;  // host copies: valid until the slot is reused
        char* d = nullptr;
        int next = 0;
    };
    static Ring rings[kLaunchArgQueues];
    const bool sync = (aq == acc_async_sync);
    const int r = sync ? 0 : aq + 1;
    if (bytes > kLaunchArgSlotBytes || r < 0 || r >= kLaunchArgQueues) return nullptr;
    Ring& ring = rings[r];
    if (ring.d == nullptr) {
        ring.d = static_cast<char*>(acc_malloc(kLaunchArgSlots * kLaunchArgSlotBytes));
        if (ring.d == nullptr) return nullptr;
        ring.h = new char[kLaunchArgSlots * kLaunchArgSlotBytes];
    }
    if (ring.next == kLaunchArgSlots) {
        if (!sync) acc_wait(aq);
        ring.next = 0;
    }
    const std::size_t off = static_cast<std::size_t>(ring.next++) * kLaunchArgSlotBytes;
    std::memcpy(ring.h + off, src, bytes);
    if (sync) {
        acc_memcpy_to_device(ring.d + off, ring.h + off, bytes);
    } else {
        acc_memcpy_to_device_async(ring.d + off, ring.h + off, bytes, aq);
    }
    return ring.d + off;
}

//! The device copy of lambda f for a launch on queue aq, or nullptr (use copyin).
template <typename F>
const F* StageLaunchArg(const F& f, int aq)
{
    if constexpr (std::is_trivially_copyable_v<F>) {
        return static_cast<const F*>(StageLaunchArgBytes(&f, sizeof(F), aq));
    } else {
        return nullptr;
    }
}
#endif

}  // namespace detail

// ---------------------------------------------------------------------------
// Flat mapping
// ---------------------------------------------------------------------------

template <typename F>
void ParallelFor(std::size_t n0, F f, Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
    if (const F* const fp = detail::StageLaunchArg(f, aq)) {
#pragma acc parallel loop gang vector deviceptr(fp) async(aq)
        for (std::size_t i0 = 0; i0 < n0; ++i0) {
            (*fp)(i0);
        }
    } else {
#pragma acc parallel loop gang vector copyin(f) async(aq)
        for (std::size_t i0 = 0; i0 < n0; ++i0) {
            f(i0);
        }
    }
#else
    (void)q;
    FELIB_OMP(omp parallel)
    {
        const F fl = f;
        FELIB_OMP_FOR_SIMD()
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
    if (const F* const fp = detail::StageLaunchArg(f, aq)) {
#pragma acc parallel loop gang vector collapse(2) deviceptr(fp) async(aq)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                (*fp)(i0, i1);
            }
        }
    } else {
#pragma acc parallel loop gang vector collapse(2) copyin(f) async(aq)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                f(i0, i1);
            }
        }
    }
#else
    (void)q;
    // The innermost loop is left out of the OpenMP work sharing so that each
    // thread runs contiguous, vectorizable runs.
    FELIB_OMP(omp parallel)
    {
        const F fl = f;
        FELIB_OMP(omp for)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            FELIB_OMP_SIMD(omp simd)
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
    if (const F* const fp = detail::StageLaunchArg(f, aq)) {
#pragma acc parallel loop gang vector collapse(3) deviceptr(fp) async(aq)
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
                for (std::size_t i0 = 0; i0 < n0; ++i0) {
                    (*fp)(i0, i1, i2);
                }
            }
        }
    } else {
#pragma acc parallel loop gang vector collapse(3) copyin(f) async(aq)
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
                for (std::size_t i0 = 0; i0 < n0; ++i0) {
                    f(i0, i1, i2);
                }
            }
        }
    }
#else
    (void)q;
    FELIB_OMP(omp parallel)
    {
        const F fl = f;
        FELIB_OMP(omp for collapse(2))
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
                FELIB_OMP_SIMD(omp simd)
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
    if (const F* const fp = detail::StageLaunchArg(f, aq)) {
#pragma acc parallel loop gang deviceptr(fp) async(aq)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                (*fp)(i0, i1);
            }
        }
    } else {
#pragma acc parallel loop gang copyin(f) async(aq)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                f(i0, i1);
            }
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
    if (const F* const fp = detail::StageLaunchArg(f, aq)) {
#pragma acc parallel loop gang collapse(2) deviceptr(fp) async(aq)
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
                for (std::size_t i0 = 0; i0 < n0; ++i0) {
                    (*fp)(i0, i1, i2);
                }
            }
        }
    } else {
#pragma acc parallel loop gang collapse(2) copyin(f) async(aq)
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
                for (std::size_t i0 = 0; i0 < n0; ++i0) {
                    f(i0, i1, i2);
                }
            }
        }
    }
#else
    ParallelFor(n0, n1, n2, f, q);
#endif
}

//! Vector length for N0 lanes known at compile time: the smallest multiple of 32
//! (a warp) not less than N0, at most 128 (the default of nvc++).
template <std::size_t N0>
inline constexpr int kVectorLength = N0 >= 128 ? 128 : static_cast<int>((N0 + 31) / 32 * 32);

//! The same with a compile-time n0 (e.g. nh * nh of an element with compile-time
//! extents): the vector length fits n0 instead of 128 lanes, of which only n0 would work.
template <std::size_t N0, typename F>
void ParallelForGangVector(std::integral_constant<std::size_t, N0>, std::size_t n1, std::size_t n2, F f,
                           Queue q = kQueueDefault)
{
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
    if (const F* const fp = detail::StageLaunchArg(f, aq)) {
#pragma acc parallel loop gang collapse(2) vector_length(kVectorLength<N0>) deviceptr(fp) async(aq)
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
                for (std::size_t i0 = 0; i0 < N0; ++i0) {
                    (*fp)(i0, i1, i2);
                }
            }
        }
    } else {
#pragma acc parallel loop gang collapse(2) vector_length(kVectorLength<N0>) copyin(f) async(aq)
        for (std::size_t i2 = 0; i2 < n2; ++i2) {
            for (std::size_t i1 = 0; i1 < n1; ++i1) {
#pragma acc loop vector
                for (std::size_t i0 = 0; i0 < N0; ++i0) {
                    f(i0, i1, i2);
                }
            }
        }
    }
#else
    ParallelFor(N0, n1, n2, f, q);
#endif
}

// ---------------------------------------------------------------------------
// Reduction
// ---------------------------------------------------------------------------

namespace detail {

//! The two lambdas of ParallelForWithSums, copied to the device together.
template <typename F, typename G>
struct SumsKernel {
    F term;
    G apply;
};

}  // namespace detail

//! For every i1: the sums s0 and s1 over i0 of the terms which term(i0, i1, t0, t1) sets (zero if it does not
//! set them), then apply(i0, i1, s0, s1) for every i0, e.g. to scale the nodes of an element by a ratio of two
//! integrals over it. In the same kernel, apply may change what term has read for the same i1.
//!
//! OpenACC: gangs over i1, vector lanes over i0 (a ParallelFor over i1 with sequential loops inside uses only
//! n1 threads); the order of the summation is not fixed, so the results differ by roundoff.
//! Host: one thread for each i1, the terms are added in the order of i0.
template <typename F, typename G>
void ParallelForWithSums(std::size_t n0, std::size_t n1, F term, G apply, Queue q = kQueueDefault)
{
    const detail::SumsKernel<F, G> k{term, apply};
#ifdef _OPENACC
    const int aq = ToAccQueue(q);
    if (const auto* const kp = detail::StageLaunchArg(k, aq)) {
#pragma acc parallel loop gang deviceptr(kp) async(aq)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            double s0 = 0.0, s1 = 0.0;
#pragma acc loop vector reduction(+ : s0, s1)
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                double t0 = 0.0, t1 = 0.0;
                kp->term(i0, i1, t0, t1);
                s0 += t0;
                s1 += t1;
            }
#pragma acc loop vector
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                kp->apply(i0, i1, s0, s1);
            }
        }
    } else {
#pragma acc parallel loop gang copyin(k) async(aq)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            double s0 = 0.0, s1 = 0.0;
#pragma acc loop vector reduction(+ : s0, s1)
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                double t0 = 0.0, t1 = 0.0;
                k.term(i0, i1, t0, t1);
                s0 += t0;
                s1 += t1;
            }
#pragma acc loop vector
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                k.apply(i0, i1, s0, s1);
            }
        }
    }
#else
    ParallelFor(n1, [=](std::size_t i1) {
        double s0 = 0.0, s1 = 0.0;
        for (std::size_t i0 = 0; i0 < n0; ++i0) {
            double t0 = 0.0, t1 = 0.0;
            k.term(i0, i1, t0, t1);
            s0 += t0;
            s1 += t1;
        }
        for (std::size_t i0 = 0; i0 < n0; ++i0) k.apply(i0, i1, s0, s1);
    }, q);
#endif
}

//! The number of the index points (i0, i1) at which the lambda returns true (flat
//! mapping). Waits for queue q, and returns the number when it is on the host.
template <typename F>
std::size_t ParallelCount(std::size_t n0, std::size_t n1, F f, Queue q = kQueueDefault)
{
    std::size_t count = 0;
#ifdef _OPENACC
    Fence(q);
    if (const F* const fp = detail::StageLaunchArg(f, acc_async_sync)) {
#pragma acc parallel loop gang vector collapse(2) deviceptr(fp) reduction(+ : count)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                count += (*fp)(i0, i1) ? 1 : 0;
            }
        }
    } else {
#pragma acc parallel loop gang vector collapse(2) copyin(f) reduction(+ : count)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                count += f(i0, i1) ? 1 : 0;
            }
        }
    }
#else
    (void)q;
    FELIB_OMP(omp parallel reduction(+ : count))
    {
        const F fl = f;
        FELIB_OMP(omp for)
        for (std::size_t i1 = 0; i1 < n1; ++i1) {
            std::size_t c = 0;
            FELIB_OMP_SIMD(omp simd reduction(+ : c))
            for (std::size_t i0 = 0; i0 < n0; ++i0) {
                c += fl(i0, i1) ? 1 : 0;
            }
            count += c;
        }
    }
#endif
    return count;
}

}  // namespace utility
}  // namespace FElib
