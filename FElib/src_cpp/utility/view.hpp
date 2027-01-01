/*
 * @par Description
 * View<T, Rank, MemSpace, Layout>: non-owning multi-dimensional view used for
 * field data on both the host and the device.
 *
 *   ** Index convention: the index order is the same as in the Fortran
 *   ** declaration (0-based); the FIRST index varies fastest (LayoutLeft).
 *
 *   e.g. Fortran `real(RP) :: q(Np, NeA)`  ->  View<double, 2> q(ptr, Np, NeA);
 *        q(i, ke) in C++ is q(i+1, ke+1) in Fortran, with the same memory order,
 *        so arrays can be shared with Fortran (and SCALE, LAPACK, cuBLAS)
 *        without copying or transposing.
 *
 * LayoutLeft is the default and the convention of the whole library.
 * LayoutRight (last index fastest, C order) exists only for interfacing with
 * external code that needs it.
 *
 * A View is trivially copyable (a pointer and Rank extents), so it is captured
 * by value ([=]) in kernel lambdas. Element access is inline and
 * exception-free so that it can be called in OpenACC device code. Bounds are
 * checked only in host builds with FELIB_BOUNDS_CHECK defined (set by the
 * debug build, SCALE_DEBUG=T).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <stdexcept>
#include <type_traits>

#if defined(FELIB_BOUNDS_CHECK) && !defined(_OPENACC)
#include <cstdio>
#include <cstdlib>
#define FELIB_VIEW_CHECK_ENABLED 1
#endif

#include "utility/device.hpp"

namespace FElib {
namespace utility {

//! First index fastest (Fortran order). The library default.
struct LayoutLeft {};
//! Last index fastest (C order). Only for interfacing with external code.
struct LayoutRight {};

template <typename T, int Rank, typename MemSpace = HostSpace, typename Layout = LayoutLeft>
class View {
    static_assert(Rank >= 1 && Rank <= 7, "View: Rank must be 1..7");
    static_assert(std::is_same_v<MemSpace, HostSpace> || std::is_same_v<MemSpace, DeviceSpace>,
                  "View: MemSpace must be HostSpace or DeviceSpace");
    static_assert(std::is_same_v<Layout, LayoutLeft> || std::is_same_v<Layout, LayoutRight>,
                  "View: Layout must be LayoutLeft or LayoutRight");

public:
    using size_type = std::size_t;
    using value_type = T;
    using memory_space = MemSpace;
    using layout = Layout;
    static constexpr int rank = Rank;

    View() = default;

    //! View(ptr, n0, n1, ...): exactly Rank extents.
    template <typename... N, typename = std::enable_if_t<sizeof...(N) == Rank>>
    View(T* data, N... n) : data_(data), n_{static_cast<size_type>(n)...}
    {
    }

    //! View<T,...> converts implicitly to View<const T,...> of the same space and layout.
    template <typename U, typename = std::enable_if_t<std::is_same_v<const U, T> && !std::is_same_v<U, T>>>
    View(const View<U, Rank, MemSpace, Layout>& other) : data_(other.data())
    {
        for (int d = 0; d < Rank; ++d) n_[d] = other.extent(d);
    }

    template <typename... Idx>
    T& operator()(Idx... idx) const
    {
        static_assert(sizeof...(Idx) == Rank, "View: wrong number of indices");
        const size_type i[Rank] = {static_cast<size_type>(idx)...};
#ifdef FELIB_VIEW_CHECK_ENABLED
        CheckBounds(i);
#endif
        return data_[Offset(i)];
    }

    size_type extent(int d) const { return n_[d]; }

    size_type size() const
    {
        size_type s = 1;
        for (int d = 0; d < Rank; ++d) s *= n_[d];
        return s;
    }

    bool empty() const { return size() == 0; }

    T* data() const { return data_; }

    //! The same memory seen with another shape of the same total size,
    //! e.g. (Np, Ne) <-> (Nh*Nh, Nv, Ne). Host-side only (may throw).
    template <int NewRank, typename... N>
    View<T, NewRank, MemSpace, Layout> Reshape(N... n) const
    {
        static_assert(sizeof...(N) == NewRank, "View::Reshape: wrong number of extents");
        View<T, NewRank, MemSpace, Layout> v(data_, n...);
        if (v.size() != size()) {
            throw std::invalid_argument("View::Reshape: total size does not match");
        }
        return v;
    }

    //! Sub-view at a fixed value of the last index (contiguous for LayoutLeft),
    //! e.g. buf(Np, Ne, nvar).SliceLast(iv) -> (Np, Ne).
    template <int R = Rank, typename L = Layout>
    std::enable_if_t<(R >= 2) && std::is_same_v<L, LayoutLeft>, View<T, Rank - 1, MemSpace, Layout>>
    SliceLast(size_type i) const
    {
        View<T, Rank - 1, MemSpace, Layout> v;
        size_type stride = 1;
        for (int d = 0; d < Rank - 1; ++d) {
            v.n_[d] = n_[d];
            stride *= n_[d];
        }
#ifdef FELIB_VIEW_CHECK_ENABLED
        if (i >= n_[Rank - 1]) BoundsError(Rank - 1, i, n_[Rank - 1]);
#endif
        v.data_ = data_ + i * stride;
        return v;
    }

private:
    template <typename, int, typename, typename>
    friend class View;

    size_type Offset(const size_type (&i)[Rank]) const
    {
        if constexpr (std::is_same_v<Layout, LayoutLeft>) {
            size_type off = i[Rank - 1];
            for (int d = Rank - 2; d >= 0; --d) off = off * n_[d] + i[d];
            return off;
        } else {
            size_type off = i[0];
            for (int d = 1; d < Rank; ++d) off = off * n_[d] + i[d];
            return off;
        }
    }

#ifdef FELIB_VIEW_CHECK_ENABLED
    void CheckBounds(const size_type (&i)[Rank]) const
    {
        for (int d = 0; d < Rank; ++d) {
            if (i[d] >= n_[d]) BoundsError(d, i[d], n_[d]);
        }
    }
    static void BoundsError(int d, size_type i, size_type n)
    {
        std::fprintf(stderr, "FElib::utility::View: index %zu out of range [0, %zu) in dimension %d\n", i, n, d);
        std::abort();
    }
#endif

    T* data_ = nullptr;
    size_type n_[Rank] = {};
};

template <typename T, int Rank, typename Layout = LayoutLeft>
using HostView = View<T, Rank, HostSpace, Layout>;

template <typename T, int Rank, typename Layout = LayoutLeft>
using DeviceView = View<T, Rank, DeviceSpace, Layout>;

}  // namespace utility
}  // namespace FElib
