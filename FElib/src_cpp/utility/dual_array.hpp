/*
 * @par Description
 * DualArray<T>: a 1D buffer on the host paired with its device copy
 * (OpenACC: acc_copyin / acc_delete). Field data are kept resident on the
 * device; the host copy is synchronized explicitly (UpdateDevice/UpdateHost),
 * typically only for I/O, as in the Fortran FElib.
 *
 * Views of any rank are taken with HostView/DeviceView, giving the shape
 * (column-major; see view.hpp), e.g. a.DeviceView<3>(Nh*Nh, Nv, Ne).
 *
 * Arrays allocated by Fortran (and already put on the device there with
 * `!$acc enter data`) are wrapped without taking ownership by Adopt().
 * The raw device pointer (DeviceData()) can be passed to CUDA kernels too.
 *
 * Without OpenACC, the device copy is the host buffer itself, and the
 * Update functions do nothing.
 *
 * With OpenMP, the host buffer is zero-filled by all threads, each a
 * contiguous block (as `omp for schedule(static)` splits a loop), so that
 * the pages are placed on the NUMA nodes of the threads that later work on
 * them (first-touch policy); a serial fill would put the whole array on one
 * node and limit the bandwidth of the threaded loops to that of the node.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <new>
#include <stdexcept>
#include <type_traits>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "utility/device.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace utility {

namespace dual_array_detail {
//! Below this size, the host buffer is zero-filled serially.
inline constexpr std::size_t kParallelFillMinBytes = std::size_t(1) << 20;

//! memset(p, 0, bytes), by all OpenMP threads in contiguous blocks (see the description).
inline void ZeroFill(void* p, std::size_t bytes)
{
#ifdef _OPENMP
    if (bytes >= kParallelFillMinBytes && !omp_in_parallel()) {
        char* const c = static_cast<char*>(p);
#pragma omp parallel
        {
            const std::size_t nt = static_cast<std::size_t>(omp_get_num_threads());
            const std::size_t t = static_cast<std::size_t>(omp_get_thread_num());
            const std::size_t chunk = (bytes + nt - 1) / nt;
            const std::size_t b = std::min(t * chunk, bytes), e = std::min(b + chunk, bytes);
            std::memset(c + b, 0, e - b);
        }
        return;
    }
#endif
    std::memset(p, 0, bytes);
}
}  // namespace dual_array_detail

template <typename T>
class DualArray {
    static_assert(std::is_trivially_copyable_v<T>, "DualArray: T must be trivially copyable");

public:
    using size_type = std::size_t;
    using value_type = T;

    //! Host buffer alignment in bytes.
    static constexpr size_type kAlignment = 64;

    DualArray() = default;

    //! Allocates n elements on the host and the device, both zero-initialized.
    explicit DualArray(size_type n) : n_(n), owner_(true)
    {
        if (n == 0) return;
        const size_type bytes = Bytes();
        const size_type padded = (bytes + kAlignment - 1) / kAlignment * kAlignment;
        h_ = static_cast<T*>(std::aligned_alloc(kAlignment, padded));
        if (h_ == nullptr) throw std::bad_alloc();
        dual_array_detail::ZeroFill(h_, bytes);
#ifdef _OPENACC
        d_ = static_cast<T*>(acc_copyin(h_, bytes));
        if (d_ == nullptr) {
            std::free(h_);
            throw std::bad_alloc();
        }
#else
        d_ = h_;
#endif
    }

    //! Wraps n elements at host_ptr owned by someone else (e.g. a Fortran
    //! array). With OpenACC, host_ptr must already be present on the device.
    static DualArray Adopt(T* host_ptr, size_type n)
    {
        DualArray a;
        a.n_ = n;
        a.owner_ = false;
        a.h_ = host_ptr;
#ifdef _OPENACC
        a.d_ = (n == 0) ? nullptr : static_cast<T*>(acc_deviceptr(host_ptr));
        if (n != 0 && a.d_ == nullptr) {
            throw std::invalid_argument("DualArray::Adopt: host_ptr is not present on the device");
        }
#else
        a.d_ = host_ptr;
#endif
        return a;
    }

    ~DualArray() { Release(); }

    DualArray(const DualArray&) = delete;
    DualArray& operator=(const DualArray&) = delete;

    DualArray(DualArray&& o) noexcept { MoveFrom(o); }
    DualArray& operator=(DualArray&& o) noexcept
    {
        if (this != &o) {
            Release();
            MoveFrom(o);
        }
        return *this;
    }

    size_type size() const { return n_; }
    bool owns() const { return owner_; }

    T* HostData() const { return h_; }
    //! Raw device pointer: for OpenACC deviceptr() and CUDA kernels.
    T* DeviceData() const { return d_; }

    //! Host view with the given shape (product must equal size()).
    template <int Rank, typename... N>
    View<T, Rank, HostSpace> HostView(N... n) const
    {
        return MakeView<Rank, HostSpace>(h_, n...);
    }
    View<T, 1, HostSpace> HostView() const { return View<T, 1, HostSpace>(h_, n_); }

    //! Device view with the given shape (product must equal size()).
    template <int Rank, typename... N>
    View<T, Rank, DeviceSpace> DeviceView(N... n) const
    {
        return MakeView<Rank, DeviceSpace>(d_, n...);
    }
    View<T, 1, DeviceSpace> DeviceView() const { return View<T, 1, DeviceSpace>(d_, n_); }

    //! Copies host -> device, then waits on queue q.
    void UpdateDevice(Queue q = kQueueDefault)
    {
        UpdateDeviceAsync(q);
        Fence(q);
    }
    //! Copies device -> host, then waits on queue q.
    void UpdateHost(Queue q = kQueueDefault)
    {
        UpdateHostAsync(q);
        Fence(q);
    }

    //! Enqueues host -> device on queue q without waiting. The host buffer
    //! must not be modified until Fence(q).
    void UpdateDeviceAsync(Queue q = kQueueDefault)
    {
#ifdef _OPENACC
        if (n_ != 0) acc_update_device_async(h_, Bytes(), ToAccQueue(q));
#else
        (void)q;
#endif
    }
    //! Enqueues device -> host on queue q without waiting. The host buffer
    //! must not be read until Fence(q).
    void UpdateHostAsync(Queue q = kQueueDefault)
    {
#ifdef _OPENACC
        if (n_ != 0) acc_update_self_async(h_, Bytes(), ToAccQueue(q));
#else
        (void)q;
#endif
    }

private:
    size_type Bytes() const { return n_ * sizeof(T); }

    template <int Rank, typename Space, typename... N>
    View<T, Rank, Space> MakeView(T* p, N... n) const
    {
        View<T, Rank, Space> v(p, n...);
        if (v.size() != n_) throw std::invalid_argument("DualArray: view shape does not match the size");
        return v;
    }

    void Release()
    {
        if (owner_ && h_ != nullptr) {
#ifdef _OPENACC
            acc_delete(h_, Bytes());
#endif
            std::free(h_);
        }
        h_ = d_ = nullptr;
        n_ = 0;
        owner_ = false;
    }

    void MoveFrom(DualArray& o)
    {
        n_ = std::exchange(o.n_, 0);
        h_ = std::exchange(o.h_, nullptr);
        d_ = std::exchange(o.d_, nullptr);
        owner_ = std::exchange(o.owner_, false);
    }

    size_type n_ = 0;
    T* h_ = nullptr;
    T* d_ = nullptr;
    bool owner_ = false;
};

}  // namespace utility
}  // namespace FElib
