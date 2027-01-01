// Unit test of scale_linalgebra (SolveLinEq and Inv only -- see
// PORTING_STATUS.md for why LU/SolveLinEq_BndMat/SolveLinEq_GMRES are not
// ported yet). The 4x4 system/answer below is copied from
// FElib/test/common/linalgebra/test_linalgebra.f90's test_SolveLinEq so the
// two versions are checked against the same reference values.

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "scale_linalgebra.hpp"

using FElib::common::linalgebra::Gemm;
using FElib::common::linalgebra::Inv;
using FElib::common::linalgebra::Op;
using FElib::common::linalgebra::MatMul;
using FElib::common::linalgebra::SolveLinEq;
using FElib::utility::HostView;
using namespace FElib::test;

namespace {

constexpr double kCheckEps = 1.0e-12;

// -- Fixture, copied from FElib/test/common/linalgebra/test_linalgebra.f90 --

constexpr int kN = 4;
// Rows of A, written as in the Fortran test (A(1,:) = ..., A(2,:) = ...).
// clang-format off
const std::vector<double> kARows = {
    -0.23, 2.54, -3.66,  0.0,
    -6.98, 2.46, -2.73, -2.13,
     0.0,  2.56,  2.46,  4.07,
     0.0,  0.0,  -4.78, -3.82,
};
// clang-format on
const std::vector<double> kB = {4.42, 27.13, -6.14, 10.50};
const std::vector<double> kXAns = {-2.0, 3.0, 1.0, -4.0};

//! A as a column-major (Fortran-order) buffer: A(i, j) at [i + j*kN].
std::vector<double> MakeColMajorA()
{
    std::vector<double> a(kN * kN);
    for (int i = 0; i < kN; ++i) {
        for (int j = 0; j < kN; ++j) a[i + j * kN] = kARows[i * kN + j];
    }
    return a;
}
const std::vector<double> kA = MakeColMajorA();

void TestSolveLinEqVector()
{
    HostView<const double, 2> A(kA.data(), kN, kN);
    HostView<const double, 1> b(kB.data(), kN);

    std::vector<double> x(kN);
    SolveLinEq(A, b, HostView<double, 1>(x.data(), kN));
    Check(MaxAbsDiff(x, kXAns) < kCheckEps, "SolveLinEq(vector, out-arg core) matches the known answer");

    const auto x2 = SolveLinEq(A, b);
    Check(MaxAbsDiff(x2, kXAns) < kCheckEps, "SolveLinEq(vector, convenience wrapper) matches the known answer");
}

void TestSolveLinEqMatrix()
{
    HostView<const double, 2> A(kA.data(), kN, kN);

    // Two RHS columns: b and 2*b. Since Ax=b is linear, the solution for the
    // second column must be exactly 2*XAns -- this is a self-contained check
    // (no need to borrow the dead A_batch/B_batch fixture from the Fortran
    // test, which doesn't actually fit the "one A, several b's" b2D shape).
    std::vector<double> B(kN * 2);
    HostView<double, 2> Bmut(B.data(), kN, 2);
    for (int i = 0; i < kN; ++i) {
        Bmut(i, 0) = kB[i];
        Bmut(i, 1) = 2.0 * kB[i];
    }
    HostView<const double, 2> Bview(Bmut);

    std::vector<double> X(kN * 2);
    HostView<double, 2> Xview(X.data(), kN, 2);
    SolveLinEq(A, Bview, Xview);

    double max_err = 0.0;
    for (int i = 0; i < kN; ++i) {
        max_err = std::max(max_err, std::abs(Xview(i, 0) - kXAns[i]));
        max_err = std::max(max_err, std::abs(Xview(i, 1) - 2.0 * kXAns[i]));
    }
    Check(max_err < kCheckEps, "SolveLinEq(matrix RHS, out-arg core): both columns match the known answer");

    const auto X2 = SolveLinEq(A, Bview);
    Check(MaxAbsDiff(X, X2) < kCheckEps, "SolveLinEq(matrix RHS, convenience wrapper) matches the out-arg core");

    // In place: X is the same array as B.
    SolveLinEq(A, Bview, Bmut);
    Check(MaxAbsDiff(B, X) < kCheckEps, "SolveLinEq(matrix RHS) in place (X == B) matches the out-of-place result");
}

void TestInv()
{
    HostView<const double, 2> A(kA.data(), kN, kN);

    const auto ainv = Inv(A);
    HostView<const double, 2> AinvView(ainv.data(), kN, kN);

    // A * Ainv must be the identity matrix.
    double max_err = 0.0;
    for (int i = 0; i < kN; ++i) {
        for (int j = 0; j < kN; ++j) {
            double s = 0.0;
            for (int k = 0; k < kN; ++k) s += A(i, k) * AinvView(k, j);
            const double expect = (i == j) ? 1.0 : 0.0;
            max_err = std::max(max_err, std::abs(s - expect));
        }
    }
    Check(max_err < kCheckEps, "Inv: A * Inv(A) == I");

    // Inv(A) solving A*x=e_j must agree with Inv(A)'s j-th column (both come
    // from the same underlying LAPACK routines, but via independent call
    // paths: SolveLinEq vs. dgetri).
    for (int j = 0; j < kN; ++j) {
        std::vector<double> e(kN, 0.0);
        e[j] = 1.0;
        const auto x = SolveLinEq(A, HostView<const double, 1>(e.data(), kN));
        double col_err = 0.0;
        for (int i = 0; i < kN; ++i) col_err = std::max(col_err, std::abs(x[i] - AinvView(i, j)));
        Check(col_err < kCheckEps, "Inv: column " + std::to_string(j) + " matches SolveLinEq(A, e_j)");
    }

    std::vector<double> ainv_core(kN * kN);
    Inv(A, HostView<double, 2>(ainv_core.data(), kN, kN));
    Check(MaxAbsDiff(ainv, ainv_core) < kCheckEps, "Inv: convenience wrapper matches the out-arg core");

    // In place: Ainv is the same array as A.
    std::vector<double> a_inplace = kA;
    HostView<double, 2> AinPlace(a_inplace.data(), kN, kN);
    Inv(AinPlace, AinPlace);
    Check(MaxAbsDiff(a_inplace, ainv) < kCheckEps, "Inv in place (Ainv == A) matches the out-of-place result");
}

// -- Memory layout: column-major, the same as Fortran and LAPACK --

void TestColumnMajorLayout()
{
    // A = [1 2; 0 1] (non-symmetric) is stored column by column: {A(0,0), A(1,0), A(0,1), A(1,1)}.
    // inv(A) = [1 -2; 0 1]. A row-major reading would give the transpose instead.
    const std::vector<double> a = {1.0, 0.0, 2.0, 1.0};
    HostView<const double, 2> A(a.data(), 2, 2);

    const std::vector<double> ainvAns = {1.0, 0.0, -2.0, 1.0};
    Check(MaxAbsDiff(Inv(A), ainvAns) < kCheckEps, "Inv: buffers are column-major (A(i,j) at [i + j*n])");

    // A x = b with b = (5, 2): x = (1, 2).
    const std::vector<double> b = {5.0, 2.0};
    const std::vector<double> xAns = {1.0, 2.0};
    Check(MaxAbsDiff(SolveLinEq(A, HostView<const double, 1>(b.data(), 2)), xAns) < kCheckEps,
          "SolveLinEq: A is read column-major (A(i,j) at [i + j*n])");
}

void TestValidation()
{
    // Non-square A.
    const std::vector<double> a_nonsquare(kN * (kN + 1), 1.0);
    HostView<const double, 2> A_nonsquare(a_nonsquare.data(), kN, kN + 1);
    HostView<const double, 1> b(kB.data(), kN);
    std::vector<double> x(kN);
    CheckThrows([&] { SolveLinEq(A_nonsquare, b, HostView<double, 1>(x.data(), kN)); },
                "SolveLinEq with non-square A throws");

    // b/x length mismatch.
    HostView<const double, 2> A(kA.data(), kN, kN);
    std::vector<double> x_wrong(kN + 1);
    CheckThrows([&] { SolveLinEq(A, b, HostView<double, 1>(x_wrong.data(), kN + 1)); },
                "SolveLinEq with mismatched b/x length throws");

    // Singular A.
    const std::vector<double> a_singular(kN * kN, 0.0);  // all-zero matrix
    HostView<const double, 2> A_singular(a_singular.data(), kN, kN);
    CheckThrows([&] { SolveLinEq(A_singular, b, HostView<double, 1>(x.data(), kN)); },
                "SolveLinEq with a singular A throws");
    CheckThrows([&] { Inv(A_singular); }, "Inv with a singular A throws");

    const std::vector<double> a_nonsquare2(kN * (kN + 1), 1.0);
    HostView<const double, 2> A_nonsquare2(a_nonsquare2.data(), kN, kN + 1);
    CheckThrows([&] { Inv(A_nonsquare2); }, "Inv with non-square A throws");
}

}  // namespace

void TestMatMul()
{
    // A (2x3) and B (3x2), column-major; C = A B checked against hand-computed values.
    //   A = [1 2 3; 4 5 6], B = [7 8; 9 10; 11 12]  ->  C = [58 64; 139 154]
    const std::vector<double> a = {1, 4, 2, 5, 3, 6};
    const std::vector<double> b = {7, 9, 11, 8, 10, 12};
    HostView<const double, 2> A(a.data(), 2, 3);
    HostView<const double, 2> B(b.data(), 3, 2);
    std::vector<double> c(4, -1.0);
    MatMul(A, B, HostView<double, 2>(c.data(), 2, 2));
    Check(c[0] == 58 && c[1] == 139 && c[2] == 64 && c[3] == 154, "MatMul: 2x3 times 3x2");

    const auto c2 = MatMul(B, A);  // 3x3
    Check(c2.size() == 9 && c2[0] == 7 * 1 + 8 * 4 && c2[3 + 2] == 11 * 2 + 12 * 5 && c2[6 + 1] == 9 * 3 + 10 * 6,
          "MatMul: the allocating overload returns the 3x3 product");

    std::vector<double> bad(6);
    CheckThrows([&] { MatMul(A, A, HostView<double, 2>(bad.data(), 2, 3)); }, "MatMul: inner dimensions must match");
    CheckThrows([&] { MatMul(A, B, HostView<double, 2>(bad.data(), 2, 3)); }, "MatMul: C must be m x n");
    std::vector<double> sq = {1, 2, 3, 4};
    HostView<double, 2> S(sq.data(), 2, 2);
    CheckThrows([&] { MatMul(S, S, S); }, "MatMul: C must not be the same array as A or B");
}

//! Gemm against a plain triple loop: all four transpose combinations, alpha and beta,
//! rectangular shapes (m, k, n) = (5, 3, 4), and the overlap check.
void TestGemm()
{
    const std::size_t m = 5, k = 3, n = 4;
    auto val = [](std::size_t i, std::size_t j, double s) { return std::sin(s * (1.0 + i) + 0.37 * (1.0 + j)); };
    const double alpha = 1.5, beta = -0.5;
    bool ok = true;
    for (Op oa : {Op::N, Op::T}) {
        for (Op ob : {Op::N, Op::T}) {
            // A is m x k (N) or k x m (T); B is k x n (N) or n x k (T).
            const std::size_t ar = oa == Op::N ? m : k, ac = oa == Op::N ? k : m;
            const std::size_t br = ob == Op::N ? k : n, bc = ob == Op::N ? n : k;
            std::vector<double> a(ar * ac), b(br * bc), c(m * n), ref(m * n);
            for (std::size_t j = 0; j < ac; ++j)
                for (std::size_t i = 0; i < ar; ++i) a[i + j * ar] = val(i, j, 0.7);
            for (std::size_t j = 0; j < bc; ++j)
                for (std::size_t i = 0; i < br; ++i) b[i + j * br] = val(i, j, 1.3);
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t i = 0; i < m; ++i) c[i + j * m] = val(i, j, 0.2);
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t i = 0; i < m; ++i) {
                    double s = 0.0;
                    for (std::size_t l = 0; l < k; ++l) {
                        const double ail = oa == Op::N ? a[i + l * ar] : a[l + i * ar];
                        const double blj = ob == Op::N ? b[l + j * br] : b[j + l * br];
                        s += ail * blj;
                    }
                    ref[i + j * m] = alpha * s + beta * c[i + j * m];
                }
            Gemm(oa, ob, alpha, HostView<const double, 2>(a.data(), ar, ac), HostView<const double, 2>(b.data(), br, bc),
                 beta, HostView<double, 2>(c.data(), m, n));
            ok = ok && MaxAbsDiff(c, ref) < 1.0e-14;
        }
    }
    Check(ok, "Gemm: C = alpha op(A) op(B) + beta C for op = N/T on both sides (5x3 times 3x4)");

    // beta = 0: C need not be initialized (NaN in C must not leak into the result).
    std::vector<double> a = {1, 4, 2, 5, 3, 6};  // 2x3
    std::vector<double> c(4, std::nan(""));
    Gemm(Op::N, Op::T, 1.0, HostView<const double, 2>(a.data(), 2, 3), HostView<const double, 2>(a.data(), 2, 3), 0.0,
         HostView<double, 2>(c.data(), 2, 2));
    // A A^T = [14 32; 32 77]
    Check(c[0] == 14 && c[1] == 32 && c[2] == 32 && c[3] == 77, "Gemm: A A^T with beta = 0 ignores the initial C");

    std::vector<double> big(16);
    HostView<double, 2> C(big.data() + 4, 2, 2);  // C overlaps the view of big below
    CheckThrows([&] { Gemm(Op::N, Op::N, 1.0, HostView<const double, 2>(big.data(), 2, 3), HostView<const double, 2>(big.data() + 10, 3, 2), 0.0, C); },
                "Gemm: C must not share memory with A (partial overlap)");
    CheckThrows([&] { Gemm(Op::T, Op::T, 1.0, HostView<const double, 2>(a.data(), 2, 3), HostView<const double, 2>(a.data(), 2, 3), 0.0,
                           HostView<double, 2>(c.data(), 2, 2)); },
                "Gemm: inner dimensions of op(A) and op(B) must match");
}

int main()
{
    return RunTestMain("test_linalgebra_cpp", [] {
        TestSolveLinEqVector();
        TestSolveLinEqMatrix();
        TestInv();
        TestColumnMajorLayout();
        TestValidation();
        TestMatMul();
        TestGemm();
    });
}
