/*
 * @par Description
 * Memory-space tags and execution queues shared by View, DualArray and the
 * kernel launchers (view.hpp, dual_array.hpp, parallel_for.hpp).
 *
 * The device side is OpenACC (nvc++ -acc). Without OpenACC (e.g. g++), the
 * "device" is the host itself: DeviceSpace views point to host memory, the
 * launchers run on the host (OpenMP if enabled), and queues are no-ops.
 *
 * Queues correspond to OpenACC async queues (and, through
 * acc_get_cuda_stream(), to CUDA streams). Following the Fortran FElib, which
 * launches almost every kernel with async(1), kQueueDefault = 1.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#ifdef _OPENACC
#include <openacc.h>
#endif

namespace FElib {
namespace utility {

//! Memory-space tags. A View's MemSpace says where its pointer can be
//! dereferenced; functions that take or return views state the space they
//! need in their signature, so mixing up host and device pointers at those
//! boundaries is a compile-time error.
//! (Note: the compiler cannot see what a kernel lambda captures, so capturing
//! a HostSpace view in a device kernel is still the caller's responsibility.)
struct HostSpace {};
struct DeviceSpace {};

//! True when DeviceSpace is a separate memory (built with OpenACC).
#ifdef _OPENACC
inline constexpr bool kHasDevice = true;
#else
inline constexpr bool kHasDevice = false;
#endif

//! Execution queue (OpenACC async queue).
//! kQueueSync runs the operation synchronously.
using Queue = int;
inline constexpr Queue kQueueSync = -1;
inline constexpr Queue kQueueDefault = 1;

//! Converts a Queue to the value given to OpenACC's async clause / *_async routines.
inline int ToAccQueue(Queue q)
{
#ifdef _OPENACC
    return q < 0 ? acc_async_sync : q;
#else
    return q;
#endif
}

//! Waits until all the work submitted to queue q has completed.
inline void Fence(Queue q = kQueueDefault)
{
#ifdef _OPENACC
    if (q >= 0) acc_wait(q);
#else
    (void)q;
#endif
}

//! Waits until all the work on all the queues has completed.
inline void FenceAll()
{
#ifdef _OPENACC
    acc_wait_all();
#endif
}

}  // namespace utility
}  // namespace FElib
