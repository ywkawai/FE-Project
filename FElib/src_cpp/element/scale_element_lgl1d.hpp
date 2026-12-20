/*
 * @par Description
 * The 1D data on the Legendre-Gauss-Lobatto (LGL) nodes from which the
 * tensor-product reference elements (LineElement, QuadrilateralElement,
 * HexahedralElement) are built, combined along each direction.
 *
 * Not part of the public API (namespace element::detail).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "utility/view.hpp"

namespace FElib {
namespace element {
namespace detail {

using utility::HostView;
using Real = double;

//! Normalization factor of the degree-p Legendre polynomial: sqrt(p + 1/2).
//! The modal basis of the elements is P_p(x) * sqrt(p + 1/2) (orthonormal on [-1, 1]).
inline Real LegendreNormFac(std::size_t p) { return std::sqrt(static_cast<Real>(p) + 0.5); }

//! 1D data on the LGL nodes of polynomial order `order` (n = order + 1 nodes).
//! All matrices are column-major with the index order of the Fortran sources.
class Lgl1D {
public:
    //! @throws std::invalid_argument if order < 1.
    explicit Lgl1D(int order);

    int Order() const noexcept { return order_; }
    std::size_t N() const noexcept { return n_; }

    //! LGL nodes (n), ascending, pts(0) = -1, pts(n-1) = 1.
    HostView<const Real, 1> Pts() const { return HostView<const Real, 1>(pts_.data(), n_); }
    //! LGL integration weights (n).
    HostView<const Real, 1> Weights() const { return HostView<const Real, 1>(w_.data(), n_); }
    //! P(i, p) = Legendre polynomial of degree p at pts(i)  (Fortran: P1D_ori).
    HostView<const Real, 2> P() const { return HostView<const Real, 2>(P_.data(), n_, n_); }
    //! DLagr(k, i) = derivative of the k-th Lagrange basis function at pts(i)  (Fortran: DLagr1D).
    HostView<const Real, 2> DLagr() const { return HostView<const Real, 2>(DLagr_.data(), n_, n_); }
    //! V(i, p) = P(i, p) * sqrt(p + 1/2): the 1D Vandermonde matrix (Fortran: V1D).
    HostView<const Real, 2> V() const { return HostView<const Real, 2>(V_.data(), n_, n_); }

private:
    int order_;
    std::size_t n_;
    std::vector<Real> pts_;
    std::vector<Real> w_;
    std::vector<Real> P_;
    std::vector<Real> DLagr_;
    std::vector<Real> V_;
};

}  // namespace detail
}  // namespace element
}  // namespace FElib
