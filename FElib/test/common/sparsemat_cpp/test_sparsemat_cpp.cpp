// Unit test for the C++ port of scale_sparsemat
// (FElib/src_cpp/common/scale_sparsemat.{hpp,cpp}).
//
// This mirrors FElib/test/common/sparsemat/test_sparsemat.f90 (same 5x5
// matrix, same GetVal/SpMV checks) and additionally covers behavior that
// is specific to, or intentionally different from, the Fortran version --
// see FElib/src_cpp/common/PORTING_STATUS.md §2-1, §2-2.
//
// All dense matrices are column-major (HostView, LayoutLeft): A(i, j) at [i + j*M].

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "scale_sparsemat.hpp"

using FElib::common::BatchedMatVec;
using FElib::common::MatMat;
using FElib::common::MatVec;
using FElib::common::MatVec2;
using FElib::common::ParseStorageFormat;
using FElib::common::SparseMat;
using FElib::common::StorageFormat;
using FElib::common::ToString;
using FElib::utility::DualArray;
using FElib::utility::Fence;
using FElib::utility::HostView;
using namespace FElib::test;

namespace {

// Same 5x5 matrix as FElib/test/common/sparsemat/test_sparsemat.f90.
constexpr std::size_t kN = 5;

// clang-format off
const std::vector<double> kRows = {
    1, 3, 0, 0, 0,
    1, 2, 5, 0, 0,
    4, 1, 3, 0, 0,
    0, 3, 7, 4, 0,
    1, 0, 0, 0, 5,
};
// clang-format on

//! Column-major buffer of an m x n matrix given row by row.
std::vector<double> ColMajor(const std::vector<double>& rows, std::size_t m, std::size_t n)
{
    std::vector<double> a(m * n);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) a[i + j * m] = rows[i * n + j];
    }
    return a;
}

std::vector<double> BuildDenseMatrix() { return ColMajor(kRows, kN, kN); }

constexpr double kEps = 1e-12;

void TestConstructionConsistency(StorageFormat format)
{
    std::cout << "-- TestConstructionConsistency(" << ToString(format) << ")\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);

    SparseMat mat;
    mat.Init(A, kEps, format);

    Check(mat.Rows() == kN, "Rows() == N");
    Check(mat.Cols() == kN, "Cols() == N");
    Check(mat.GetStorageFormat() == format, "GetStorageFormat() matches requested format");
    if (format == StorageFormat::ELL) {
        Check(mat.ColSize() == 3 && mat.StorageSize() == kN * 3, "ELL: ColSize() == max row count (3)");
    } else {
        Check(mat.StorageSize() == 13 && mat.RowPtrSize() == kN + 1, "CSR: 13 nonzeros, Rows()+1 row pointers");
    }

    for (std::size_t i = 0; i < kN; ++i) {
        for (std::size_t j = 0; j < kN; ++j) {
            const double expect = A(i, j);
            const auto v = mat.GetVal(i, j);
            if (std::abs(expect) > kEps) {
                Check(v.has_value() && std::abs(*v - expect) < kEps,
                      "GetVal(" + std::to_string(i) + "," + std::to_string(j) + ") matches dense value");
            } else {
                Check(!v.has_value(),
                      "GetVal(" + std::to_string(i) + "," + std::to_string(j) + ") reports not-stored");
            }
        }
    }
}

void TestMatVec(StorageFormat format)
{
    std::cout << "-- TestMatVec(" << ToString(format) << ")\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat mat;
    mat.Init(A, kEps, format);

    std::vector<double> x(kN), b(kN, 0.0), bAns(kN, 0.0);
    for (std::size_t j = 0; j < kN; ++j) x[j] = static_cast<double>(j + 1);
    for (std::size_t i = 0; i < kN; ++i) {
        double s = 0;
        for (std::size_t j = 0; j < kN; ++j) s += A(i, j) * x[j];
        bAns[i] = s;
    }

    MatVec(mat, HostView<const double, 1>(x.data(), kN), HostView<double, 1>(b.data(), kN));

    Check(MaxAbsDiff(b, bAns) < kEps, "MatVec result matches dense matmul");
}

void TestMatVec2(StorageFormat format)
{
    std::cout << "-- TestMatVec2(" << ToString(format) << ")\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat mat;
    mat.Init(A, kEps, format);

    std::vector<double> b1(kN), b2(kN), c(kN, 0.0), cAns(kN, 0.0);
    for (std::size_t j = 0; j < kN; ++j) {
        b1[j] = 2.0 + static_cast<double>(j);
        b2[j] = 3.0 - static_cast<double>(j);
    }
    for (std::size_t i = 0; i < kN; ++i) {
        double s = 0;
        for (std::size_t j = 0; j < kN; ++j) s += A(i, j) * b1[j] * b2[j];
        cAns[i] = s;
    }

    MatVec2(mat, HostView<const double, 1>(b1.data(), kN), HostView<const double, 1>(b2.data(), kN),
            HostView<double, 1>(c.data(), kN));

    Check(MaxAbsDiff(c, cAns) < kEps, "MatVec2 result matches dense c=A*(b1.*b2)");
}

void TestMatMat(StorageFormat format)
{
    std::cout << "-- TestMatMat(" << ToString(format) << ")\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat mat;
    mat.Init(A, kEps, format);

    // b(NQ, N), c(NQ, M) as in the Fortran matmul2.
    constexpr std::size_t kNQ = 2;
    std::vector<double> B(kNQ * kN), C(kNQ * kN, 0.0), CAns(kNQ * kN, 0.0);
    HostView<double, 2> Bv(B.data(), kNQ, kN);
    HostView<double, 2> CAnsV(CAns.data(), kNQ, kN);
    for (std::size_t j = 0; j < kN; ++j) {
        Bv(0, j) = 1.0;
        Bv(1, j) = static_cast<double>(j + 1);
    }
    for (std::size_t i = 0; i < kN; ++i) {
        for (std::size_t q = 0; q < kNQ; ++q) {
            double s = 0;
            for (std::size_t j = 0; j < kN; ++j) s += A(i, j) * Bv(q, j);
            CAnsV(q, i) = s;
        }
    }

    MatMat(mat, HostView<const double, 2>(Bv), HostView<double, 2>(C.data(), kNQ, kN));

    Check(MaxAbsDiff(C, CAns) < kEps, "MatMat (batched, NQ=2) result matches dense reference");
}

void TestReplaceVal(StorageFormat format)
{
    std::cout << "-- TestReplaceVal(" << ToString(format) << ")\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat mat;
    mat.Init(A, kEps, format);

    // A(0,1) == 3 is stored -> ReplaceVal must succeed and update it.
    Check(mat.ReplaceVal(0, 1, 99.0), "ReplaceVal on a stored entry returns true");
    auto v = mat.GetVal(0, 1);
    Check(v.has_value() && *v == 99.0, "GetVal reflects the value written by ReplaceVal");

    // A(0,2) == 0 is not stored -> ReplaceVal must no-op and return false.
    Check(!mat.ReplaceVal(0, 2, 42.0), "ReplaceVal on a non-stored entry returns false");
    Check(!mat.GetVal(0, 2).has_value(), "GetVal still reports not-stored after a failed ReplaceVal");
}

void TestOutOfRangeIndex(StorageFormat format)
{
    std::cout << "-- TestOutOfRangeIndex(" << ToString(format) << ")\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat mat;
    mat.Init(A, kEps, format);

    CheckThrows([&] { mat.GetVal(kN, 0); }, "GetVal(Rows(), 0) throws std::out_of_range");
    CheckThrows([&] { mat.GetVal(0, kN); }, "GetVal(0, Cols()) throws std::out_of_range");
    CheckThrows([&] { mat.ReplaceVal(kN, 0, 1.0); }, "ReplaceVal(Rows(), 0, ...) throws std::out_of_range");
}

void TestShapeValidation()
{
    std::cout << "-- TestShapeValidation\n";

    SparseMat mat;
    HostView<const double, 2> empty(nullptr, 0, 0);
    CheckThrows([&] { mat.Init(empty); }, "Init on an empty (0x0) matrix throws");

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    CheckThrows([&] { mat.Init(A, -1.0); }, "Init with a negative eps throws");

    // Mismatched vector length in MatVec.
    SparseMat csr;
    csr.Init(A, kEps, StorageFormat::CSR);
    std::vector<double> wrongSize(kN - 1, 0.0), c(kN, 0.0);
    CheckThrows(
        [&] {
            MatVec(csr, HostView<const double, 1>(wrongSize.data(), wrongSize.size()),
                   HostView<double, 1>(c.data(), kN));
        },
        "MatVec with a mismatched vector length throws");

    // ELL-only accessors on a CSR matrix.
    CheckThrows([&] { csr.EllHostView(); }, "EllHostView() on a CSR matrix throws");
    CheckThrows([&] { csr.EllDeviceView(); }, "EllDeviceView() on a CSR matrix throws");
}

void TestInvalidStorageFormatString()
{
    std::cout << "-- TestInvalidStorageFormatString\n";

    CheckThrows([&] { ParseStorageFormat("XYZ"); }, "ParseStorageFormat(\"XYZ\") throws");
    Check(ParseStorageFormat("CSR") == StorageFormat::CSR, "ParseStorageFormat(\"CSR\") == StorageFormat::CSR");
    Check(ParseStorageFormat("ELL") == StorageFormat::ELL, "ParseStorageFormat(\"ELL\") == StorageFormat::ELL");
}

// Documents the threshold asymmetry inherited from the Fortran source:
// CSR treats a value as nonzero only when abs(v) > eps (strict), while ELL
// uses abs(v) >= eps (inclusive). This test intentionally exercises a value
// exactly equal to eps, so CSR and ELL disagree on whether it is stored.
// This is NOT a bug in the C++ port -- it is a deliberately preserved
// asymmetry from FElib/src/common/scale_sparsemat.F90.
void TestEpsBoundaryAsymmetry()
{
    std::cout << "-- TestEpsBoundaryAsymmetry\n";

    constexpr double kBoundaryEps = 1e-6;
    std::vector<double> data(kN * kN, 0.0);
    HostView<double, 2> Am(data.data(), kN, kN);
    Am(0, 1) = kBoundaryEps;  // exactly at the threshold

    HostView<const double, 2> A(Am);

    SparseMat csr, ell;
    csr.Init(A, kBoundaryEps, StorageFormat::CSR);
    ell.Init(A, kBoundaryEps, StorageFormat::ELL);

    Check(!csr.GetVal(0, 1).has_value(),
          "CSR excludes a value exactly == eps (strict '>' in the Fortran source)");
    Check(ell.GetVal(0, 1).has_value() && *ell.GetVal(0, 1) == kBoundaryEps,
          "ELL includes a value exactly == eps (inclusive '>=' in the Fortran source)");
}

// The Fortran ELL padding-fixup loop (scale_sparsemat.F90) starts at flat
// index 2 and never touches flat index 1, which corresponds to (row=0,
// slot=0). If row 0 has no stored nonzeros at all, that slot's column index
// is left at -1, and a subsequent SpMV could read out of bounds. The C++
// port pads an empty row with column 0 (and val 0), so this case must not
// crash and must yield 0.
void TestEllAllZeroFirstRow()
{
    std::cout << "-- TestEllAllZeroFirstRow\n";

    std::vector<double> data(kN * kN, 0.0);
    HostView<double, 2> Am(data.data(), kN, kN);
    for (std::size_t j = 1; j < kN; ++j) {
        Am(1, j) = static_cast<double>(j);  // row 0 stays all-zero
    }

    SparseMat ell;
    ell.Init(HostView<const double, 2>(Am), kEps, StorageFormat::ELL);

    bool row0Empty = true;
    for (std::size_t j = 0; j < kN; ++j) {
        row0Empty = row0Empty && !ell.GetVal(0, j).has_value();
    }
    Check(row0Empty, "GetVal reports no stored entries for an all-zero first row");

    std::vector<double> x(kN, 1.0), b(kN, -1.0);
    MatVec(ell, HostView<const double, 1>(x.data(), kN), HostView<double, 1>(b.data(), kN));
    Check(b[0] == 0.0, "MatVec does not crash and yields 0 for the all-zero first row");
}

// ELL padding borrows a column of the SAME row (the Fortran version borrows
// the previous slot, i.e. the previous row's column). Feed each row a vector
// that is NaN outside the row's own stored columns: the product must stay
// finite and exact.
void TestEllPaddingUsesOwnRow()
{
    std::cout << "-- TestEllPaddingUsesOwnRow\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat ell;
    ell.Init(A, kEps, StorageFormat::ELL);
    const auto view = ell.EllHostView();

    const double nan = std::numeric_limits<double>::quiet_NaN();
    bool ok = true;
    for (std::size_t i = 0; i < kN; ++i) {
        double rowSum = 0.0;
        for (std::size_t j = 0; j < kN; ++j) rowSum += A(i, j);
        const double s = view.RowDot(i, [&](std::size_t j) { return (A(i, j) != 0.0) ? 1.0 : nan; });
        ok = ok && std::isfinite(s) && s == rowSum;
    }
    Check(ok, "ELL padding only touches columns stored in the same row (rows with 2..4 entries)");
}

// BatchedMatVec: c(:, e) = A * b(:, e) for every e, on the device when built
// with OpenACC. A is non-square (3 x 5, the first rows of the 5x5 matrix) and
// Ne is large enough for the host build to take the OpenMP path.
void TestBatchedMatVec()
{
    std::cout << "-- TestBatchedMatVec\n";

    constexpr std::size_t kM = 3;
    const std::vector<double> rows(kRows.begin(), kRows.begin() + kM * kN);
    auto data = ColMajor(rows, kM, kN);
    HostView<double, 2> Am(data.data(), kM, kN);
    HostView<const double, 2> A(Am);
    SparseMat ell;
    ell.Init(A, kEps, StorageFormat::ELL);

    constexpr std::size_t kNe = 4000;
    DualArray<double> b(kN * kNe), c(kM * kNe);
    const auto bh = b.HostView<2>(kN, kNe);
    for (std::size_t e = 0; e < kNe; ++e) {
        for (std::size_t j = 0; j < kN; ++j) bh(j, e) = std::sin(0.1 * static_cast<double>(j + 7 * e));
    }
    b.UpdateDevice();

    auto reference = [&](std::size_t i, std::size_t e) {
        double s = 0;
        for (std::size_t j = 0; j < kN; ++j) s += A(i, j) * bh(j, e);
        return s;
    };
    auto maxErr = [&]() {
        const auto ch = c.HostView<2>(kM, kNe);
        double err = 0;
        for (std::size_t e = 0; e < kNe; ++e) {
            for (std::size_t i = 0; i < kM; ++i) err = std::max(err, std::abs(ch(i, e) - reference(i, e)));
        }
        return err;
    };

    BatchedMatVec(ell, b.DeviceView<2>(kN, kNe), c.DeviceView<2>(kM, kNe));
    Fence();
    c.UpdateHost();
    Check(maxErr() < kEps, "BatchedMatVec (3x5, Ne=4000) matches dense reference");

    // ReplaceVal changes the host copy; UpdateDevice makes the kernel see it.
    ell.ReplaceVal(1, 2, -2.5);
    Am(1, 2) = -2.5;  // the dense reference
    ell.UpdateDevice();
    BatchedMatVec(ell, b.DeviceView<2>(kN, kNe), c.DeviceView<2>(kM, kNe));
    Fence();
    c.UpdateHost();
    Check(maxErr() < kEps, "BatchedMatVec sees a value changed by ReplaceVal + UpdateDevice");

    // Errors
    SparseMat csr;
    csr.Init(A, kEps, StorageFormat::CSR);
    CheckThrows([&] { BatchedMatVec(csr, b.DeviceView<2>(kN, kNe), c.DeviceView<2>(kM, kNe)); },
                "BatchedMatVec on a CSR matrix throws");
    CheckThrows([&] { BatchedMatVec(ell, c.DeviceView<2>(kM, kNe), c.DeviceView<2>(kM, kNe)); },
                "BatchedMatVec with a mismatched b shape throws");
}

// Re-initializing switches format cleanly and SparseMat is movable.
void TestReinitAndMove()
{
    std::cout << "-- TestReinitAndMove\n";

    auto data = BuildDenseMatrix();
    HostView<const double, 2> A(data.data(), kN, kN);
    SparseMat mat;
    mat.Init(A, kEps, StorageFormat::ELL);
    mat.Init(A, kEps, StorageFormat::CSR);
    Check(mat.ColSize() == 0 && mat.StorageSize() == 13, "Init(CSR) after Init(ELL) drops the ELL storage");
    mat.Init(A, kEps, StorageFormat::ELL);
    Check(mat.RowPtrSize() == 0 && mat.StorageSize() == kN * 3, "Init(ELL) after Init(CSR) drops the CSR storage");

    SparseMat moved(std::move(mat));
    const auto v = moved.GetVal(3, 2);
    Check(v.has_value() && *v == 7.0, "a moved SparseMat keeps its contents");
}

}  // namespace

int main()
{
    return RunTestMain("test_sparsemat_cpp", [] {
        TestConstructionConsistency(StorageFormat::CSR);
        TestConstructionConsistency(StorageFormat::ELL);
        TestMatVec(StorageFormat::CSR);
        TestMatVec(StorageFormat::ELL);
        TestMatVec2(StorageFormat::CSR);
        TestMatVec2(StorageFormat::ELL);
        TestMatMat(StorageFormat::CSR);
        TestMatMat(StorageFormat::ELL);
        TestReplaceVal(StorageFormat::CSR);
        TestReplaceVal(StorageFormat::ELL);
        TestOutOfRangeIndex(StorageFormat::CSR);
        TestOutOfRangeIndex(StorageFormat::ELL);
        TestShapeValidation();
        TestInvalidStorageFormatString();
        TestEpsBoundaryAsymmetry();
        TestEllAllZeroFirstRow();
        TestEllPaddingUsesOwnRow();
        TestBatchedMatVec();
        TestReinitAndMove();
    });
}
