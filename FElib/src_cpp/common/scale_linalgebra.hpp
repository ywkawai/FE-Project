/*
 * @par Description
 * Linear algebra utilities. `MatMul` is the counterpart of Fortran's intrinsic
 * `matmul` (used, e.g., to build the reference elements), and `Gemm` the general
 * product with transposes; both call BLAS dgemm. Only `SolveLinEq`
 * and `Inv` are ported from scale_linalgebra.F90 so far --
 * the parts of FElib/src/common/scale_linalgebra.F90 needed by
 * scale_timeint_rk_butcher_tab.cpp's ShuOsher2Butcher (`linalgebra_SolveLinEq`)
 * and by FElib/src_cpp/element/scale_element_base.cpp's ConstructMassMat and
 * scale_element_line.cpp's element construction (`linalgebra_inv`).
 * `linalgebra_LU`, `linalgebra_SolveLinEq_BndMat`, and
 * `linalgebra_SolveLinEq_GMRES` are not ported yet; see PORTING_STATUS.md for
 * the remaining scope and open questions (an apparent bug in the Fortran
 * ILU(0) preconditioner, a SparseMat API extension GMRES would need, etc.).
 *
 * Matrices are utility::HostView (column-major, LayoutLeft): A(i, j) is row i,
 * column j, as in Fortran and LAPACK, and the first index varies fastest. The
 * buffers are handed to LAPACK/BLAS without transposition (leading dimension = extent(0)).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "utility/view.hpp"

namespace FElib {
namespace common {
namespace linalgebra {

using utility::HostView;
using Real = double;

//! Solve the linear equation A X = B for X, where A is n x n and B/X are n x nrhs.
//! X may be the same array as B (solved in place); other overlaps are not allowed.
//! @throws std::invalid_argument if A is not square, or B's/X's shapes are inconsistent with A or each other.
//! @throws std::runtime_error if A is singular (LAPACK dgetrf/dgetrs reports a failure).
void SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 2> B, HostView<Real, 2> X);

//! Convenience overload: allocates and returns X, shape (B.extent(0), B.extent(1)), column-major.
std::vector<Real> SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 2> B);

//! Solve the linear equation A x = b for x, where A is n x n and b/x are length-n vectors.
//! @throws std::invalid_argument if A is not square, or b's/x's length is inconsistent with A or each other.
//! @throws std::runtime_error if A is singular.
void SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 1> b, HostView<Real, 1> x);

//! Convenience overload: allocates and returns x, length b.extent(0).
std::vector<Real> SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 1> b);

//! Compute Ainv, the inverse of the n x n matrix A.
//! Ainv may be the same array as A (inverted in place); other overlaps are not allowed.
//! @throws std::invalid_argument if A is not square, or Ainv's shape doesn't match A's.
//! @throws std::runtime_error if A is singular (LAPACK dgetrf/dgetri reports a failure).
void Inv(HostView<const Real, 2> A, HostView<Real, 2> Ainv);

//! Convenience overload: allocates and returns Ainv, shape (A.extent(0), A.extent(1)), column-major.
std::vector<Real> Inv(HostView<const Real, 2> A);

//! Whether a matrix argument of Gemm is used as it is or transposed.
enum class Op { N, T };

//! C = alpha op(A) op(B) + beta C (BLAS dgemm), where op(X) = X (Op::N) or X^T (Op::T),
//! op(A) is m x k, op(B) is k x n and C is m x n. With beta = 0, C need not be initialized.
//! @throws std::invalid_argument on a shape mismatch, or if C shares memory with A or B.
void Gemm(Op op_a, Op op_b, Real alpha, HostView<const Real, 2> A, HostView<const Real, 2> B, Real beta,
          HostView<Real, 2> C);

//! C = A B, where A is m x k, B is k x n and C is m x n (Gemm with alpha = 1, beta = 0).
//! @throws std::invalid_argument on a shape mismatch, or if C shares memory with A or B.
void MatMul(HostView<const Real, 2> A, HostView<const Real, 2> B, HostView<Real, 2> C);

//! Convenience overload: allocates and returns C, shape (A.extent(0), B.extent(1)), column-major.
std::vector<Real> MatMul(HostView<const Real, 2> A, HostView<const Real, 2> B);

}  // namespace linalgebra
}  // namespace common
}  // namespace FElib
