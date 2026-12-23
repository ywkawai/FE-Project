/*
 * @par Description
 * A collection of polynomial utilities used to build finite-element bases: Legendre polynomials, Gauss-Lobatto-Legendre / Gauss-Legendre quadrature points and weights, and Lagrange basis functions on GLL points.
 *
 * Arrays are utility::HostView (column-major, LayoutLeft): the index order is
 * the same as in the Fortran declarations of scale_polynomial.F90 (0-based),
 * and the first index varies fastest. E.g. Fortran `P(size(x), Nord+1)` is
 * P(i, n) here, with the same memory order. The std::vector returned by the
 * convenience overloads holds a 2-D result in this order: element (i, n) is
 * at [i + n * extent(0)].
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "utility/view.hpp"

namespace FElib {
namespace common {
namespace polynomial {

using utility::HostView;

// ---------------------------------------------------------------------------
// Legendre polynomials
// ---------------------------------------------------------------------------

//! P(i, n) = value of the degree-n Legendre polynomial at x(i), for n = 0..order.
//! @param P must have shape (x.extent(0), order+1).
//! @throws std::invalid_argument if order < 0 or P's shape does not match.
void GenLegendrePoly(int order, HostView<const double, 1> x, HostView<double, 2> P);

//! Convenience overload: allocates and returns a buffer with shape (x.extent(0), order+1), column-major.
std::vector<double> GenLegendrePoly(int order, HostView<const double, 1> x);

//! gradP(i, n) = d/dx of the degree-n Legendre polynomial at x(i).
//! @param P must already hold GenLegendrePoly(order, x) -- this mirrors the
//!        Fortran source, which reuses a precomputed P instead of recomputing it.
//! @param gradP must have the same shape as P.
//! @throws std::invalid_argument if order < 0 or P's/gradP's shape does not match.
void GenDLegendrePoly(int order, HostView<const double, 1> x, HostView<const double, 2> P,
                      HostView<double, 2> gradP);

std::vector<double> GenDLegendrePoly(int order, HostView<const double, 1> x,
                                     HostView<const double, 2> P);

// ---------------------------------------------------------------------------
// Gauss-Lobatto-Legendre (GLL) points and integration weights
// ---------------------------------------------------------------------------

//! order+1 Gauss-Lobatto-Legendre points on [-1,1], including both endpoints.
//! @param pts must have extent(0) == order+1.
//! @throws std::invalid_argument if order < 1 (order == 0 has no well-defined
//!         GLL rule; the Fortran version silently returns a degenerate point set).
void GenGaussLobattoPt(int order, HostView<double, 1> pts);
std::vector<double> GenGaussLobattoPt(int order);

//! Integration weights for the order+1 GLL points above.
//! @throws std::invalid_argument if order < 1 (the formula divides by order*(order+1)).
void GenGaussLobattoPtIntWeight(int order, HostView<double, 1> weights);
std::vector<double> GenGaussLobattoPtIntWeight(int order);

// ---------------------------------------------------------------------------
// Gauss-Legendre (GL) points and integration weights
// ---------------------------------------------------------------------------

//! order Gauss-Legendre points on [-1,1] (interior points only, no endpoints).
//! @param pts must have extent(0) == order.
//! @throws std::invalid_argument if order < 1.
void GenGaussLegendrePt(int order, HostView<double, 1> pts);
std::vector<double> GenGaussLegendrePt(int order);

//! Integration weights for the order GL points above.
//! @throws std::invalid_argument if order < 1.
void GenGaussLegendrePtIntWeight(int order, HostView<double, 1> weights);
std::vector<double> GenGaussLegendrePtIntWeight(int order);

// ---------------------------------------------------------------------------
// Lagrange basis functions on GLL points
// ---------------------------------------------------------------------------

//! L(i, n) = value of the n-th Lagrange basis function (the one equal to 1 at xLgl(n) and 0 at the other GLL points) evaluated at x(i).
//! @param xLgl must have extent(0) == order+1 (typically GenGaussLobattoPt(order)).
//! @param L must have shape (x.extent(0), order+1).
//! @throws std::invalid_argument if order < 1 (the formula divides by order*(order+1))
//!         or a shape mismatch is detected.
void GenLagrangePoly(int order, HostView<const double, 1> xLgl, HostView<const double, 1> x,
                     HostView<double, 2> L);
std::vector<double> GenLagrangePoly(int order, HostView<const double, 1> xLgl,
                                    HostView<const double, 1> x);

//! Lr(k, n) = derivative of the k-th Lagrange basis function evaluated at xLgl(n).
//! I.e. the first index is the basis-function index and the second is the evaluation-point index: for nodal values f(xLgl(k)), the derivative of the interpolant at point xLgl(n) is sum_k Lr(k, n) * f(xLgl(k)).
//! This matches what the Fortran source stores in lr(k,n) (its declaration comment, "lr(n,k) = derivative of k-th Lagrange basis at x_lgl(n)", names the indices the other way round).
//! @param Lr must have shape (order+1, order+1).
//! @throws std::invalid_argument if order < 0 or a shape mismatch is detected.
void GenDLagrangePoly_lglpt(int order, HostView<const double, 1> xLgl, HostView<double, 2> Lr);
std::vector<double> GenDLagrangePoly_lglpt(int order, HostView<const double, 1> xLgl);

}  // namespace polynomial
}  // namespace common
}  // namespace FElib
