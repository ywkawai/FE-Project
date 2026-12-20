#include "scale_sparsemat.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>
#include <string>

#include "scale_const.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace common {

StorageFormat ParseStorageFormat(std::string_view name)
{
    if (name == "CSR") return StorageFormat::CSR;
    if (name == "ELL") return StorageFormat::ELL;
    throw std::invalid_argument(
        "ParseStorageFormat: unknown storage format \"" + std::string(name) + "\"");
}

std::string_view ToString(StorageFormat format)
{
    switch (format) {
    case StorageFormat::CSR: return "CSR";
    case StorageFormat::ELL: return "ELL";
    }
    throw std::invalid_argument("ToString(StorageFormat): invalid enum value");
}

namespace {

void CheckIndex(std::size_t i, std::size_t j, std::size_t rows, std::size_t cols)
{
    if (i >= rows || j >= cols) {
        throw std::out_of_range("SparseMat: index out of range");
    }
}

void RequireEll(const SparseMat& A, const char* funcName)
{
    if (A.GetStorageFormat() != StorageFormat::ELL) {
        throw std::logic_error(std::string(funcName) + ": the storage format must be ELL");
    }
}

}  // namespace

double DefaultSparseMatEps() { return 500.0 * Const().EPS; }

void SparseMat::Init(DenseView mat, std::optional<Real> eps_opt, StorageFormat format)
{
    const Real eps = eps_opt.value_or(DefaultSparseMatEps());
    if (mat.extent(0) == 0 || mat.extent(1) == 0) {
        throw std::invalid_argument("SparseMat::Init: mat must be non-empty");
    }
    if (eps < 0.0) {
        throw std::invalid_argument("SparseMat::Init: eps must be >= 0");
    }

    // Drop any previous contents of either format.
    *this = SparseMat();

    M_ = mat.extent(0);
    N_ = mat.extent(1);
    format_ = format;
    switch (format_) {
    case StorageFormat::CSR: InitCSR(mat, eps); return;
    case StorageFormat::ELL: InitELL(mat, eps); return;
    }
    throw std::invalid_argument("SparseMat::Init: invalid storage format");
}

void SparseMat::InitCSR(DenseView mat, Real eps)
{
    rowPtr_.assign(M_ + 1, 0);
    for (std::size_t i = 0; i < M_; ++i) {
        for (std::size_t j = 0; j < N_; ++j) {
            // Strict '>' matches the CSR branch of the Fortran source.
            if (std::abs(mat(i, j)) > eps) {
                csrVal_.push_back(mat(i, j));
                csrColIdx_.push_back(static_cast<int>(j));
            }
        }
        rowPtr_[i + 1] = csrVal_.size();
    }
}

void SparseMat::InitELL(DenseView mat, Real eps)
{
    // '>=' matches the ELL branch of the Fortran source; note this differs
    // from CSR's strict '>' there (kept as-is, see common/PORTING_STATUS.md).
    ellRowCount_.assign(M_, 0);
    for (std::size_t i = 0; i < M_; ++i) {
        for (std::size_t j = 0; j < N_; ++j) {
            if (std::abs(mat(i, j)) >= eps) ++ellRowCount_[i];
        }
    }
    colSize_ = *std::max_element(ellRowCount_.begin(), ellRowCount_.end());

    ellVal_ = utility::DualArray<Real>(M_ * colSize_);
    ellColIdx_ = utility::DualArray<int>(M_ * colSize_);
    const auto val = ellVal_.HostView<2>(M_, colSize_);
    const auto colIdx = ellColIdx_.HostView<2>(M_, colSize_);

    for (std::size_t i = 0; i < M_; ++i) {
        std::size_t k = 0;
        for (std::size_t j = 0; j < N_; ++j) {
            if (std::abs(mat(i, j)) >= eps) {
                val(i, k) = mat(i, j);
                colIdx(i, k) = static_cast<int>(j);
                ++k;
            }
        }
        // Padding: val = 0 (already zero-initialized) and the row's last
        // stored column (0 for an empty row), so that kernels need no branch.
        const int padCol = (k > 0) ? colIdx(i, k - 1) : 0;
        for (; k < colSize_; ++k) colIdx(i, k) = padCol;
    }

    ellVal_.UpdateDevice();
    ellColIdx_.UpdateDevice();
}

void SparseMat::UpdateDevice(utility::Queue q)
{
    if (format_ == StorageFormat::ELL) ellVal_.UpdateDevice(q);
}

std::size_t SparseMat::StorageSize() const noexcept
{
    return (format_ == StorageFormat::CSR) ? csrVal_.size() : ellVal_.size();
}

EllView<utility::HostSpace> SparseMat::EllHostView() const
{
    RequireEll(*this, "SparseMat::EllHostView");
    return EllView<utility::HostSpace>(ellVal_.HostView<2>(M_, colSize_), ellColIdx_.HostView<2>(M_, colSize_), N_);
}

EllView<utility::DeviceSpace> SparseMat::EllDeviceView() const
{
    RequireEll(*this, "SparseMat::EllDeviceView");
    return EllView<utility::DeviceSpace>(ellVal_.DeviceView<2>(M_, colSize_),
                                         ellColIdx_.DeviceView<2>(M_, colSize_), N_);
}

void SparseMat::Print(std::ostream& os) const
{
    os << "-- SparseMat (" << ToString(format_) << ") --\n";
    os << "shape: " << M_ << " x " << N_ << "\n";
    os << "storage size: " << StorageSize() << "\n";
    for (std::size_t i = 0; i < M_; ++i) {
        os << "row " << i << ": ";
        for (std::size_t j = 0; j < N_; ++j) {
            const auto v = GetVal(i, j);
            os << (v ? *v : Real{0}) << ' ';
        }
        os << "\n";
    }
}

std::optional<std::size_t> SparseMat::Find(std::size_t i, std::size_t j) const
{
    CheckIndex(i, j, M_, N_);

    switch (format_) {
    case StorageFormat::CSR:
        for (std::size_t n = rowPtr_[i]; n < rowPtr_[i + 1]; ++n) {
            if (static_cast<std::size_t>(csrColIdx_[n]) == j) return n;
        }
        return std::nullopt;

    case StorageFormat::ELL: {
        // Only the stored slots of row i; the padding slots repeat a column.
        const int* colIdx = ellColIdx_.HostData();
        for (std::size_t k = 0; k < ellRowCount_[i]; ++k) {
            const std::size_t n = i + k * M_;
            if (static_cast<std::size_t>(colIdx[n]) == j) return n;
        }
        return std::nullopt;
    }
    }
    return std::nullopt;
}

std::optional<SparseMat::Real> SparseMat::GetVal(std::size_t i, std::size_t j) const
{
    const auto n = Find(i, j);
    if (!n) return std::nullopt;
    return (format_ == StorageFormat::CSR) ? csrVal_[*n] : ellVal_.HostData()[*n];
}

bool SparseMat::ReplaceVal(std::size_t i, std::size_t j, Real v)
{
    const auto n = Find(i, j);
    if (!n) return false;
    if (format_ == StorageFormat::CSR) {
        csrVal_[*n] = v;
    } else {
        ellVal_.HostData()[*n] = v;
    }
    return true;
}

void MatVec(const SparseMat& A, HostView<const SparseMat::Real, 1> b,
            HostView<SparseMat::Real, 1> c)
{
    if (b.extent(0) != A.N_ || c.extent(0) != A.M_) {
        throw std::invalid_argument("MatVec: shape mismatch");
    }

    switch (A.format_) {
    case StorageFormat::CSR:
        for (std::size_t p = 0; p < A.M_; ++p) {
            SparseMat::Real s = 0;
            for (std::size_t n = A.rowPtr_[p]; n < A.rowPtr_[p + 1]; ++n) {
                s += A.csrVal_[n] * b(static_cast<std::size_t>(A.csrColIdx_[n]));
            }
            c(p) = s;
        }
        return;

    case StorageFormat::ELL: {
        const auto ell = A.EllHostView();
        for (std::size_t i = 0; i < A.M_; ++i) {
            c(i) = ell.RowDot(i, [&](std::size_t j) { return b(j); });
        }
        return;
    }
    }
}

void MatVec2(const SparseMat& A, HostView<const SparseMat::Real, 1> b1,
             HostView<const SparseMat::Real, 1> b2, HostView<SparseMat::Real, 1> c)
{
    if (b1.extent(0) != A.N_ || b2.extent(0) != A.N_ || c.extent(0) != A.M_) {
        throw std::invalid_argument("MatVec2: shape mismatch");
    }

    switch (A.format_) {
    case StorageFormat::CSR:
        for (std::size_t p = 0; p < A.M_; ++p) {
            SparseMat::Real s = 0;
            for (std::size_t n = A.rowPtr_[p]; n < A.rowPtr_[p + 1]; ++n) {
                const auto col = static_cast<std::size_t>(A.csrColIdx_[n]);
                s += A.csrVal_[n] * b1(col) * b2(col);
            }
            c(p) = s;
        }
        return;

    case StorageFormat::ELL: {
        const auto ell = A.EllHostView();
        for (std::size_t i = 0; i < A.M_; ++i) {
            c(i) = ell.RowDot(i, [&](std::size_t j) { return b1(j) * b2(j); });
        }
        return;
    }
    }
}

void MatMat(const SparseMat& A, HostView<const SparseMat::Real, 2> b,
            HostView<SparseMat::Real, 2> c)
{
    if (b.extent(1) != A.N_ || c.extent(1) != A.M_ || b.extent(0) != c.extent(0)) {
        throw std::invalid_argument("MatMat: shape mismatch");
    }
    const std::size_t NQ = b.extent(0);

    switch (A.format_) {
    case StorageFormat::CSR:
        for (std::size_t p = 0; p < A.M_; ++p) {
            for (std::size_t q = 0; q < NQ; ++q) c(q, p) = 0;
            for (std::size_t n = A.rowPtr_[p]; n < A.rowPtr_[p + 1]; ++n) {
                const auto col = static_cast<std::size_t>(A.csrColIdx_[n]);
                const SparseMat::Real a = A.csrVal_[n];
                for (std::size_t q = 0; q < NQ; ++q) c(q, p) += a * b(q, col);
            }
        }
        return;

    case StorageFormat::ELL: {
        const auto val = A.ellVal_.HostView<2>(A.M_, A.colSize_);
        const auto colIdx = A.ellColIdx_.HostView<2>(A.M_, A.colSize_);
        for (std::size_t i = 0; i < A.M_; ++i) {
            for (std::size_t q = 0; q < NQ; ++q) c(q, i) = 0;
            for (std::size_t k = 0; k < A.ellRowCount_[i]; ++k) {
                const auto col = static_cast<std::size_t>(colIdx(i, k));
                const SparseMat::Real a = val(i, k);
                for (std::size_t q = 0; q < NQ; ++q) c(q, i) += a * b(q, col);
            }
        }
        return;
    }
    }
}

void BatchedMatVec(const SparseMat& A, DeviceView<const SparseMat::Real, 2> b,
                   DeviceView<SparseMat::Real, 2> c, utility::Queue q)
{
    RequireEll(A, "BatchedMatVec");
    if (b.extent(0) != A.Cols() || c.extent(0) != A.Rows() || b.extent(1) != c.extent(1)) {
        throw std::invalid_argument("BatchedMatVec: shape mismatch");
    }

    const auto ell = A.EllDeviceView();
    utility::ParallelForGangVector(
        A.Rows(), b.extent(1),
        [=](std::size_t i, std::size_t e) { c(i, e) = ell.RowDot(i, [&](std::size_t j) { return b(j, e); }); },
        q);
}

}  // namespace common
}  // namespace FElib
