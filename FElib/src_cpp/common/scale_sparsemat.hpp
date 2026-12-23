/*
 * @par A class to treat sparse matrices and the associated operations.
 *
 * Dense inputs and the vectors/matrices of the products are utility::HostView
 * (column-major, LayoutLeft): A(i, j) is row i, column j, and the index order
 * is the same as in FElib/src/common/scale_sparsemat.F90 (0-based).
 *
 * Storage:
 *   - CSR: host only (std::vector).
 *   - ELL: val(M, ColSize()) and colIdx(M, ColSize()), column-major as in the
 *     Fortran version (the row index varies fastest, so that vector lanes over
 *     rows touch contiguous memory), held in utility::DualArray so that the
 *     matrix is also present on the device. EllView gives read-only access
 *     from kernels (EllView::RowDot).
 *   - ELL padding: a row with fewer stored entries than ColSize() is padded
 *     with val = 0 and colIdx = the row's last stored column (0 for an empty
 *     row). Kernels therefore need no branch and never read out of range, and
 *     a padding slot multiplies a value the row already uses (except in an
 *     empty row). The Fortran version borrows the previous slot's column
 *     instead, which belongs to the previous row (and leaves -1 when row 1 is
 *     empty).
 *
 * @author Yuta Kawai, Xuanzhengbo Ren, and Team SCALE
 */
#pragma once

#include <cstddef>
#include <iosfwd>
#include <optional>
#include <string_view>
#include <vector>

#include "utility/device.hpp"
#include "utility/dual_array.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace common {

using utility::DeviceView;
using utility::HostView;

//! Storage format for SparseMat.
enum class StorageFormat {
    CSR,
    ELL,
};

//! Convert a format name ("CSR"/"ELL") to StorageFormat.
//! @throws std::invalid_argument on an unknown name.
StorageFormat ParseStorageFormat(std::string_view name);

//! Convert a StorageFormat to its canonical name ("CSR"/"ELL").
std::string_view ToString(StorageFormat format);

//! Default threshold for treating a dense matrix entry as zero: 500 * Const().EPS
//! at the time of the call, as `CONST_EPS * 500` in the Fortran version
//! (FElib/src/common/scale_sparsemat.F90). See common/scale_const.hpp.
double DefaultSparseMatEps();

//! Read-only view of an ELL matrix in memory space MemSpace. Trivially
//! copyable: capture it by value ([=]) in kernel lambdas. Obtain it from
//! SparseMat::EllHostView() / SparseMat::EllDeviceView().
template <typename MemSpace>
class EllView {
public:
    using Real = double;
    using size_type = std::size_t;

    EllView() = default;
    EllView(utility::View<const Real, 2, MemSpace> val, utility::View<const int, 2, MemSpace> colIdx,
            size_type cols)
        : val_(val), colIdx_(colIdx), cols_(cols)
    {
    }

    size_type Rows() const { return val_.extent(0); }
    size_type Cols() const { return cols_; }
    size_type ColSize() const { return val_.extent(1); }

    //! sum_j A(i, j) * b(j) over the stored entries of row i, where b is a
    //! callable taking a column index (std::size_t) and returning its value,
    //! e.g. [&](std::size_t j) { return q(j, ke); }. Any expression can be
    //! used for b(j), such as b1(j) * b2(j) (the Fortran matmul1_2).
    //! Callable in device code when MemSpace is DeviceSpace.
    template <typename F>
    Real RowDot(size_type i, F&& b) const
    {
        Real s = 0;
        for (size_type k = 0; k < ColSize(); ++k) {
            s += val_(i, k) * b(static_cast<size_type>(colIdx_(i, k)));
        }
        return s;
    }

    //! c = A b for vectors b (Cols()) and c (Rows()) given as pointers, with
    //! the loops of Fortran sparsemat_matmul_ELL_1: the slots of the rows
    //! outside, the rows inside (vectorized), so that the sums are the same
    //! as those of RowDot. Meant for the host, on the small vectors of one
    //! element (e.g. in thread-local work arrays); b and c must not overlap.
    void MatVec(const Real* __restrict b, Real* __restrict c) const
    {
        const size_type m = Rows();
        const Real* __restrict val = val_.data();
        const int* __restrict col = colIdx_.data();
        for (size_type i = 0; i < m; ++i) c[i] = 0;
        for (size_type k = 0; k < ColSize(); ++k) {
            FELIB_OMP_SIMD(omp simd)
            for (size_type i = 0; i < m; ++i) c[i] += val[i + k * m] * b[col[i + k * m]];
        }
    }

private:
    utility::View<const Real, 2, MemSpace> val_;
    utility::View<const int, 2, MemSpace> colIdx_;
    size_type cols_ = 0;
};

class SparseMat {
public:
    using Real = double;
    using DenseView = HostView<const Real, 2>;


    // Move-only (the ELL buffers are device-resident DualArrays).
    SparseMat(const SparseMat&) = delete;
    SparseMat& operator=(const SparseMat&) = delete;
    SparseMat(SparseMat&&) = default;
    SparseMat& operator=(SparseMat&&) = default;

    //! Build the compressed representation of a dense Rows() x Cols() matrix.
    //! For ELL, the matrix is also copied to the device.
    //! @param mat    dense input (column-major); must have mat.extent(0) > 0 and mat.extent(1) > 0.
    //! @param eps    threshold for treating an entry as zero: CSR stores
    //!               abs(v) > eps, ELL stores abs(v) >= eps (as in Fortran).
    //!               Default: DefaultSparseMatEps().
    //! @param format CSR (default) or ELL.
    //! @throws std::invalid_argument if mat is empty or eps < 0.
    //! (The Fortran `call A%Init(mat, ...)`; there is no default constructor,
    //! so no empty SparseMat exists except a moved-from one.)
    explicit SparseMat(DenseView mat,
                       std::optional<Real> eps = std::nullopt,
                       StorageFormat format = StorageFormat::CSR);

    //! Print shape and dense-reconstructed contents to `os` (debug aid).
    void Print(std::ostream& os) const;

    //! Look up A(i,j). Returns std::nullopt if the entry was not stored
    //! (ELL padding slots are never reported as stored).
    //! @throws std::out_of_range if i >= Rows() or j >= Cols().
    std::optional<Real> GetVal(std::size_t i, std::size_t j) const;

    //! Replace A(i,j) with v. Returns false (no-op) if the entry is not stored.
    //! Changes only the host copy: for ELL, call UpdateDevice() before using
    //! the matrix on the device again (the Fortran version does not update
    //! the device either).
    //! @throws std::out_of_range if i >= Rows() or j >= Cols().
    bool ReplaceVal(std::size_t i, std::size_t j, Real v);

    //! Copy the ELL values from the host to the device and wait. No-op for CSR.
    void UpdateDevice(utility::Queue q = utility::kQueueDefault);

    StorageFormat GetStorageFormat() const noexcept { return format_; }
    std::size_t Rows() const noexcept { return M_; }
    std::size_t Cols() const noexcept { return N_; }

    //! Physical length of the internal value/column-index buffers.
    //! For CSR this equals the actual number of stored nonzeros.
    //! For ELL this equals Rows() * ColSize(), i.e. it INCLUDES the padding slots introduced to give every row the same slot count.
    std::size_t StorageSize() const noexcept;

    //! Number of compressed columns per row in ELL format. 0 for CSR.
    std::size_t ColSize() const noexcept { return colSize_; }

    //! Number of entries in the CSR row-pointer array (Rows()+1). 0 for ELL.
    std::size_t RowPtrSize() const noexcept { return rowPtr_.size(); }

    //! Read-only views of an ELL matrix.
    //! @throws std::logic_error if the storage format is not ELL.
    EllView<utility::HostSpace> EllHostView() const;
    EllView<utility::DeviceSpace> EllDeviceView() const;

    friend void MatVec(const SparseMat& A, HostView<const Real, 1> b, HostView<Real, 1> c);
    friend void MatVec2(const SparseMat& A, HostView<const Real, 1> b1,
                        HostView<const Real, 1> b2, HostView<Real, 1> c);
    friend void MatMat(const SparseMat& A, HostView<const Real, 2> b, HostView<Real, 2> c);

private:
    void BuildCSR(DenseView mat, Real eps);
    void BuildELL(DenseView mat, Real eps);

    //! Position of A(i,j) in the storage, or std::nullopt if not stored.
    std::optional<std::size_t> Find(std::size_t i, std::size_t j) const;

    std::size_t M_ = 0;
    std::size_t N_ = 0;
    StorageFormat format_ = StorageFormat::CSR;

    // CSR (host only)
    std::vector<Real> csrVal_;
    std::vector<int> csrColIdx_;        // 0-based column index
    std::vector<std::size_t> rowPtr_;   // size Rows()+1

    // ELL: (M, colSize_) column-major on the host and the device
    utility::DualArray<Real> ellVal_;
    utility::DualArray<int> ellColIdx_;
    std::vector<std::size_t> ellRowCount_;  // stored entries per row (host only; slots beyond are padding)
    std::size_t colSize_ = 0;
};

//! c = A * b (host)
void MatVec(const SparseMat& A, HostView<const SparseMat::Real, 1> b,
            HostView<SparseMat::Real, 1> c);

//! c = A * (b1 elementwise* b2) (host)
void MatVec2(const SparseMat& A, HostView<const SparseMat::Real, 1> b1, HostView<const SparseMat::Real, 1> b2,
             HostView<SparseMat::Real, 1> c);

//! Batched matrix-vector product on the host: c(q, i) = sum_j A(i, j) * b(q, j).
//! b has shape (NQ, Cols()), c has shape (NQ, Rows()); NQ is the first
//! (fastest) index, as in the Fortran matmul2's b(NQ,N) / c(NQ,M).
void MatMat(const SparseMat& A, HostView<const SparseMat::Real, 2> b,
            HostView<SparseMat::Real, 2> c);

//! c(i, e) = sum_j A(i, j) * b(j, e) for every column e (e.g. every element of
//! a field (Np, Ne)), for an ELL matrix. Runs on the device with OpenACC
//! (gangs over e, vector lanes over i), otherwise on the host. Enqueued on
//! queue q: call utility::Fence(q) before reading c on the host.
//! @throws std::logic_error if A is not ELL; std::invalid_argument on a shape mismatch.
void BatchedMatVec(const SparseMat& A, DeviceView<const SparseMat::Real, 2> b,
                   DeviceView<SparseMat::Real, 2> c, utility::Queue q = utility::kQueueDefault);

}  // namespace common
}  // namespace FElib
