#include "scale_linalgebra.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace FElib {
namespace common {
namespace linalgebra {

namespace {

// LAPACK's LU factorization/solve/inverse, as linked via SCALE_MATHLIB_LIBS.
extern "C" {
void dgetrf_(const int* m, const int* n, double* a, const int* lda, int* ipiv, int* info);
void dgetrs_(const char* trans, const int* n, const int* nrhs, const double* a, const int* lda,
             const int* ipiv, double* b, const int* ldb, int* info);
void dgetri_(const int* n, double* a, const int* lda, const int* ipiv, double* work, const int* lwork, int* info);
}

//! Copy src to dst (the same size); a no-op when they are the same array.
void CopyIfDistinct(const Real* src, Real* dst, std::size_t n)
{
    if (src != dst) std::copy(src, src + n, dst);
}

}  // namespace

void SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 2> B, HostView<Real, 2> X)
{
    if (A.extent(0) != A.extent(1)) {
        throw std::invalid_argument("linalgebra::SolveLinEq: A must be square");
    }
    const std::size_t n = A.extent(0);
    const std::size_t nrhs = B.extent(1);
    if (B.extent(0) != n) {
        throw std::invalid_argument("linalgebra::SolveLinEq: B's row count must match A's size");
    }
    if (X.extent(0) != n || X.extent(1) != nrhs) {
        throw std::invalid_argument("linalgebra::SolveLinEq: X's shape must match B's shape");
    }

    // The views are column-major with leading dimension n, which is LAPACK's
    // own layout. dgetrf overwrites its input with the LU factors, so A (const)
    // is factorized in a copy; dgetrs overwrites the right-hand sides with the
    // solution, so B is copied into X and solved there.
    const int n_i = static_cast<int>(n);
    const int nrhs_i = static_cast<int>(nrhs);

    std::vector<Real> lu(A.data(), A.data() + A.size());
    std::vector<int> ipiv(n);
    int info = 0;
    dgetrf_(&n_i, &n_i, lu.data(), &n_i, ipiv.data(), &info);
    if (info != 0) {
        throw std::runtime_error("linalgebra::SolveLinEq: matrix is singular (dgetrf info=" +
                                 std::to_string(info) + ")");
    }

    CopyIfDistinct(B.data(), X.data(), X.size());
    dgetrs_("N", &n_i, &nrhs_i, lu.data(), &n_i, ipiv.data(), X.data(), &n_i, &info);
    if (info != 0) {
        throw std::runtime_error("linalgebra::SolveLinEq: dgetrs failed (info=" + std::to_string(info) + ")");
    }
}

std::vector<Real> SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 2> B)
{
    std::vector<Real> x(B.extent(0) * B.extent(1));
    SolveLinEq(A, B, HostView<Real, 2>(x.data(), B.extent(0), B.extent(1)));
    return x;
}

void SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 1> b, HostView<Real, 1> x)
{
    if (x.extent(0) != b.extent(0)) {
        throw std::invalid_argument("linalgebra::SolveLinEq: x's length must match b's length");
    }
    // A length-n vector has the same memory layout as an (n, 1) matrix, so
    // b/x are reinterpreted as single-column matrices (no copy).
    SolveLinEq(A, HostView<const Real, 2>(b.data(), b.extent(0), 1), HostView<Real, 2>(x.data(), x.extent(0), 1));
}

std::vector<Real> SolveLinEq(HostView<const Real, 2> A, HostView<const Real, 1> b)
{
    std::vector<Real> x(b.extent(0));
    SolveLinEq(A, b, HostView<Real, 1>(x.data(), x.size()));
    return x;
}

void Inv(HostView<const Real, 2> A, HostView<Real, 2> Ainv)
{
    if (A.extent(0) != A.extent(1)) {
        throw std::invalid_argument("linalgebra::Inv: A must be square");
    }
    const std::size_t n = A.extent(0);
    if (Ainv.extent(0) != n || Ainv.extent(1) != n) {
        throw std::invalid_argument("linalgebra::Inv: Ainv's shape must match A's shape");
    }
    const int n_i = static_cast<int>(n);

    // Factorize and invert in place in Ainv (column-major = LAPACK's layout).
    CopyIfDistinct(A.data(), Ainv.data(), Ainv.size());

    std::vector<int> ipiv(n);
    int info = 0;
    dgetrf_(&n_i, &n_i, Ainv.data(), &n_i, ipiv.data(), &info);
    if (info != 0) {
        throw std::runtime_error("linalgebra::Inv: matrix is singular (dgetrf info=" + std::to_string(info) + ")");
    }

    std::vector<Real> work(std::max<std::size_t>(n, 1));
    const int lwork = static_cast<int>(work.size());
    dgetri_(&n_i, Ainv.data(), &n_i, ipiv.data(), work.data(), &lwork, &info);
    if (info != 0) {
        throw std::runtime_error("linalgebra::Inv: matrix inversion failed (dgetri info=" + std::to_string(info) +
                                 ")");
    }
}

std::vector<Real> Inv(HostView<const Real, 2> A)
{
    std::vector<Real> ainv(A.extent(0) * A.extent(1));
    Inv(A, HostView<Real, 2>(ainv.data(), A.extent(0), A.extent(1)));
    return ainv;
}

void MatMul(HostView<const Real, 2> A, HostView<const Real, 2> B, HostView<Real, 2> C)
{
    const std::size_t m = A.extent(0);
    const std::size_t k = A.extent(1);
    const std::size_t n = B.extent(1);
    if (B.extent(0) != k || C.extent(0) != m || C.extent(1) != n) {
        throw std::invalid_argument("MatMul: shapes must be A(m,k), B(k,n), C(m,n)");
    }
    if (C.data() == A.data() || C.data() == B.data()) {
        throw std::invalid_argument("MatMul: C must not be the same array as A or B");
    }
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < m; ++i) {
            Real s = 0.0;
            for (std::size_t l = 0; l < k; ++l) s += A(i, l) * B(l, j);
            C(i, j) = s;
        }
    }
}

std::vector<Real> MatMul(HostView<const Real, 2> A, HostView<const Real, 2> B)
{
    std::vector<Real> C(A.extent(0) * B.extent(1));
    MatMul(A, B, HostView<Real, 2>(C.data(), A.extent(0), B.extent(1)));
    return C;
}

}  // namespace linalgebra
}  // namespace common
}  // namespace FElib
