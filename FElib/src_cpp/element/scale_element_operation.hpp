/*
 * @par Description
 * Elementwise operations on 3D (hexahedral) elements: differentiation in
 * x1/x2/x3, lifting of face values, and the vertical filter removing the
 * highest vertical mode. Ported from FElib/src/element/scale_element_operation_*.F90.
 *
 * Two operators with the same interface:
 *  - TensorProd3DOp: uses the tensor-product structure (1D matrices only;
 *    O(Np * Nnode) per element for D, O(Np) for Lift). The extents may be
 *    compile-time constants (Fixed<N>) or run-time values, from one source;
 *    the batched functions below dispatch p_h == p_v in [1, kTensorProdMaxOrder]
 *    to the compile-time version (Fortran generates p = 1..15 with erb) and run
 *    the others (p_h != p_v, p > 15) with run-time extents.
 *  - General3DOp: uses the full matrices as ELL SparseMats (Fortran's
 *    ElementOperationGeneral). Works for any 3D element; also a reference
 *    for the tensor-product operator.
 *
 * Both are trivially copyable bundles of device views. Their member functions
 * compute ONE output node (i, j, k) of one element and can be called in
 * kernels: q is a callable giving the element's value at a node index
 * (q(n), n in [0, Np)) or at a face node index (fq(fp), fp in [0, NfpTot)), e.g.
 *     const Real* qe = &qd(0, ke);   // element ke of qd (Np, Ne)
 *     op.Dx([&](std::size_t n) { return qe[n]; }, i, j, k)
 * (reading through a pointer to the element's column avoids the 2D index
 * arithmetic with the run-time extent in every access), so a kernel can combine
 * several operations and its own terms (metric factors, several variables)
 * without temporary arrays. The batched functions (ApplyDx, ..., Div) run such
 * kernels over all elements.
 *
 * Node n = i + j*nh + k*nh*nh (nh = Nnode_h1D, nv = Nnode_v); face nodes as in
 * HexahedralElement (scale_element_hexahedral.hpp).
 *
 * The owners (ElementOperationTensorProd3D, ElementOperationGeneral) build the
 * matrices from an element in their constructors (the Fortran Init) and keep
 * them on the host and the device; DeviceOp()
 * returns the operator for kernels. They do not keep a reference to the element.
 *
 * Modal filters (Fortran: Setup_ModalFilter[_tracer], ModalFilter_tracer/var5)
 * are separate operators built with their parameters, instead of being set up
 * afterwards in the element operators: ModalFilter3DTensorProd (three 1D
 * passes x, y, z with the 1D filter matrices, as the Fortran tensor-product
 * and GPU versions) and ModalFilter3DGeneral (the dense FilterMat of
 * scale_element_modalfilter.hpp). A solver keeps one for the dynamics and one
 * for the tracers. ApplyModalFilter runs them over all elements.
 *
 * FusedDiv runs the divergence of several variables fused with the solver's
 * fluxes and tendencies (the solver gives them as functions of a node, written
 * once for the host and the device): per node on the device, element by element
 * with vectorized 1D passes on the host (tensor-product). The other fused
 * variants of the Fortran version (Div_var5_2, Lift_var5, DxDyDzLift,
 * ModalFilter_var5 with the Gsqrt weight, and the GPU driver's kplane kernels)
 * are left to the solvers, written with the operators' member functions.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

#include "scale_element_base.hpp"
#include "scale_element_modalfilter.hpp"
#include "scale_sparsemat.hpp"
#include "utility/dual_array.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace element {

//! A compile-time extent (an empty type converting to std::size_t).
template <std::size_t N>
using Fixed = std::integral_constant<std::size_t, N>;

//! Highest order (p_h == p_v) with a compile-time specialization of TensorProd3DOp.
inline constexpr int kTensorProdMaxOrder = 15;

// ---------------------------------------------------------------------------
// Sums in the order of the Fortran kernels
// ---------------------------------------------------------------------------

//! The sum of a(l) * b(l) for l in [l0, l1), from the first term (l1 > l0).
template <typename A, typename B>
inline Real PartialSum(std::size_t l0, std::size_t l1, A a, B b)
{
    Real s = a(l0) * b(l0);
    for (std::size_t l = l0 + 1; l < l1; ++l) s += a(l) * b(l);
    return s;
}

//! The sum of a(l) * b(l) for l in [0, n) in the order of the Fortran kernels
//! (element_operation_kernel_matvec_divlike_dirXYZ_P* of
//! scale_element_operation_tensorprod3D_kernel.F90.erb), so that the derivatives agree
//! bit for bit: from the first term for n <= 8 (p <= 7); for n > 8, three partial sums of
//! d = round(n / 3) terms (np_div3 of the template), added as (t1 + t2) + t3. The partial
//! sums are independent and shorten the chain of dependent additions (p = 11: 1.4 times
//! faster than one sum on the CPU). n is std::integral_constant (DispatchExtents) or
//! std::size_t. The GPU kernel (divlike_var5_P*_v2) sums Dy and Dz in this order too, and
//! Dx from the first term for all n (TensorProd3DOp::DivFortranGpuOrder).
template <typename N, typename A, typename B>
inline Real SumFortranOrder(N n_, A a, B b)
{
    const std::size_t n = n_;
    if (n <= 8) return PartialSum(0, n, a, b);
    const std::size_t d = (2 * n + 3) / 6;  // round(n / 3), half away from zero
    const Real t1 = PartialSum(0, d, a, b);
    const Real t2 = PartialSum(d, 2 * d, a, b);
    const Real t3 = PartialSum(2 * d, n, a, b);
    return t1 + t2 + t3;
}

// ---------------------------------------------------------------------------
// Tensor-product operator
// ---------------------------------------------------------------------------

//! NH, NV: std::size_t (run-time extents) or Fixed<N>.
template <typename NH = std::size_t, typename NV = std::size_t, typename MemSpace = utility::DeviceSpace>
struct TensorProd3DOp {
    template <typename T, int R>
    using V = utility::View<const T, R, MemSpace>;

    NH nh{};                   //!< Nnode_h1D
    NV nv{};                   //!< Nnode_v
    V<Real, 2> Dh;             //!< (nh, nh) 1D differential matrix, horizontal: Dh(i, l) = dL_l/dx (x_i)
    V<Real, 2> Dv;             //!< (nv, nv) 1D differential matrix, vertical
    V<Real, 2> LiftH;          //!< (nh, 2) lifting coefficients along the normal of the lateral faces
                               //!< (0: at -1, 1: at +1)
    V<Real, 2> LiftV;          //!< (nv, 2) lifting coefficients along the normal of the bottom (0) and top (1) faces
    V<Real, 2> VFilter;        //!< (nv, nv) 1D vertical filter removing the highest mode
    V<Real, 2> LiftM;          //!< (Np, 6) the lifting coefficient of each node for the face node on its normal line
                               //!< through each face (Fortran: Lift_mat(i,j,k,f) of the GPU kernels)

    std::size_t Np() const { return nh * nh * nv; }
    std::size_t NfpTot() const { return 4 * nh * nv + 2 * nh * nh; }

    template <typename Q>
    Real Dx(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = j * nh + k * nh * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nh; ++l) s += Dh.data()[i + nh * l] * q(base + l);
        return s;
    }
    template <typename Q>
    Real Dy(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = i + k * nh * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nh; ++l) s += Dh.data()[j + nh * l] * q(base + l * nh);
        return s;
    }
    template <typename Q>
    Real Dz(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = i + j * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nv; ++l) s += Dv.data()[k + nv * l] * q(base + l * nh * nh);
        return s;
    }

    //! Lift of the face values fq (fp in [0, NfpTot)) at node (i, j, k).
    //! Only the face nodes on the lines through (i, j, k) normal to each face contribute.
    template <typename FQ>
    Real Lift(FQ&& fq, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t nfph = nh * nv;
        const Real* lh = LiftH.data();  // (nh, 2), with the compile-time stride if nh is Fixed
        return lh[j] * fq(i + k * nh) + lh[i + nh] * fq(nfph + j + k * nh) + lh[j + nh] * fq(2 * nfph + i + k * nh) +
               lh[i] * fq(3 * nfph + j + k * nh) + LiftVertical(fq, i, j, k);
    }
    //! Lift with the bottom and top faces only (the lateral face values are ignored).
    template <typename FQ>
    Real LiftVertical(FQ&& fq, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t is = 4 * nh * nv;
        const Real* lv = LiftV.data();  // (nv, 2)
        return lv[k] * fq(is + i + j * nh) + lv[k + nv] * fq(is + nh * nh + i + j * nh);
    }

    //! The divergence (E11 Dx fx + E22 Dy fy + E33 Dz fz + Lift fq) / g at node (i, j, k) in the
    //! order of the Fortran GPU kernel element_operation_kernel_matvec_divlike_var5_P*_v2
    //! (scale_element_operation_tensorprod3D_kernel_gpu.F90.erb), so that the device agrees
    //! with it: Dx from the first term, Dy and Dz by SumFortranOrder, Lift with LiftM as
    //! (faces 1 + 3) + (faces 2 + 4) + (bottom + top). Unlike Fortran (* invG), it divides by g:
    //! with the product, nvc++ uses 255 registers instead of 128 at p = 3 and the kernel is
    //! 10 % slower for p <= 7 (A100). fx, fy, fz: the fluxes of the element (Np each), fq: its
    //! face values (NfpTot). Written with pointers and loops only: nvc++ miscompiled the sums
    //! as lambdas capturing by reference (wrong results on the device).
    Real DivFortranGpuOrder(const Real* fx, const Real* fy, const Real* fz, const Real* fq, std::size_t i,
                            std::size_t j, std::size_t k, Real e11, Real e22, Real e33, Real g) const
    {
        const std::size_t nh_ = nh, nv_ = nv, nh2 = nh_ * nh_, n = i + nh_ * j + nh2 * k;
        const Real* dh = Dh.data();
        const Real* dv = Dv.data();
        // Dx: one sum from the first term
        const Real* px = fx + j * nh_ + k * nh2;
        Real sx = dh[i] * px[0];
        for (std::size_t l = 1; l < nh_; ++l) sx += dh[i + nh_ * l] * px[l];
        // Dy, Dz: as SumFortranOrder (one sum for n <= 8, else three partial sums)
        const Real* py = fy + i + k * nh2;
        const Real* pz = fz + i + j * nh_;
        Real sy, sz;
        if (nh_ <= 8) {
            sy = py[0] * dh[j];
            for (std::size_t l = 1; l < nh_; ++l) sy += py[l * nh_] * dh[j + nh_ * l];
        } else {
            const std::size_t d = (2 * nh_ + 3) / 6;
            Real t1 = py[0] * dh[j], t2 = py[d * nh_] * dh[j + nh_ * d], t3 = py[2 * d * nh_] * dh[j + nh_ * 2 * d];
            for (std::size_t l = 1; l < d; ++l) t1 += py[l * nh_] * dh[j + nh_ * l];
            for (std::size_t l = d + 1; l < 2 * d; ++l) t2 += py[l * nh_] * dh[j + nh_ * l];
            for (std::size_t l = 2 * d + 1; l < nh_; ++l) t3 += py[l * nh_] * dh[j + nh_ * l];
            sy = t1 + t2 + t3;
        }
        if (nv_ <= 8) {
            sz = pz[0] * dv[k];
            for (std::size_t l = 1; l < nv_; ++l) sz += pz[l * nh2] * dv[k + nv_ * l];
        } else {
            const std::size_t d = (2 * nv_ + 3) / 6;
            Real t1 = pz[0] * dv[k], t2 = pz[d * nh2] * dv[k + nv_ * d], t3 = pz[2 * d * nh2] * dv[k + nv_ * 2 * d];
            for (std::size_t l = 1; l < d; ++l) t1 += pz[l * nh2] * dv[k + nv_ * l];
            for (std::size_t l = d + 1; l < 2 * d; ++l) t2 += pz[l * nh2] * dv[k + nv_ * l];
            for (std::size_t l = 2 * d + 1; l < nv_; ++l) t3 += pz[l * nh2] * dv[k + nv_ * l];
            sz = t1 + t2 + t3;
        }
        // Lift: (faces 1 + 3) + (faces 2 + 4) + (bottom + top)
        const std::size_t np = nh2 * nv_, nfph = nh_ * nv_, is = 4 * nfph;
        const Real* lm = LiftM.data();
        const Real t1 = lm[n] * fq[i + k * nh_] + lm[n + 2 * np] * fq[2 * nfph + i + k * nh_];
        const Real t2 = lm[n + np] * fq[nfph + j + k * nh_] + lm[n + 3 * np] * fq[3 * nfph + j + k * nh_];
        const Real t3 = lm[n + 4 * np] * fq[is + i + j * nh_] + lm[n + 5 * np] * fq[is + nh2 + i + j * nh_];
        const Real lift = t1 + t2 + t3;
        return (sx * e11 + sy * e22 + sz * e33 + lift) / g;
    }

    //! The vertical filter removing the highest vertical mode (Fortran: VFilterPM1).
    template <typename Q>
    Real VFilterPM1(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = i + j * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nv; ++l) s += VFilter.data()[k + nv * l] * q(base + l * nh * nh);
        return s;
    }

    //! The same operator with compile-time extents (nh == NH2, nv == NV2 must hold).
    template <std::size_t NH2, std::size_t NV2>
    TensorProd3DOp<Fixed<NH2>, Fixed<NV2>, MemSpace> WithFixedExtents() const
    {
        return {Fixed<NH2>{}, Fixed<NV2>{}, Dh, Dv, LiftH, LiftV, VFilter, LiftM};
    }
};

// ---------------------------------------------------------------------------
// General operator (full matrices as ELL SparseMats)
// ---------------------------------------------------------------------------

template <typename MemSpace = utility::DeviceSpace>
struct General3DOp {
    std::size_t nh = 0;
    std::size_t nv = 0;
    common::EllView<MemSpace> DxMat, DyMat, DzMat, LiftMat;  //!< (Np, Np) x 3, (Np, NfpTot)
    utility::View<const Real, 2, MemSpace> VFilterMat;        //!< (Np, Np), dense

    std::size_t Np() const { return nh * nh * nv; }
    std::size_t NfpTot() const { return 4 * nh * nv + 2 * nh * nh; }
    std::size_t Node(std::size_t i, std::size_t j, std::size_t k) const { return i + j * nh + k * nh * nh; }

    template <typename Q>
    Real Dx(Q&& q, std::size_t i, std::size_t j, std::size_t k) const { return DxMat.RowDot(Node(i, j, k), q); }
    template <typename Q>
    Real Dy(Q&& q, std::size_t i, std::size_t j, std::size_t k) const { return DyMat.RowDot(Node(i, j, k), q); }
    template <typename Q>
    Real Dz(Q&& q, std::size_t i, std::size_t j, std::size_t k) const { return DzMat.RowDot(Node(i, j, k), q); }
    template <typename FQ>
    Real Lift(FQ&& fq, std::size_t i, std::size_t j, std::size_t k) const { return LiftMat.RowDot(Node(i, j, k), fq); }
    //! Lift with the bottom and top faces only (Fortran: ElementOperationBase_LiftV, which zeroes the lateral faces).
    template <typename FQ>
    Real LiftVertical(FQ&& fq, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t is = 4 * nh * nv;
        return LiftMat.RowDot(Node(i, j, k), [&](std::size_t fp) { return fp >= is ? fq(fp) : Real(0); });
    }
    template <typename Q>
    Real VFilterPM1(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t n = Node(i, j, k);
        Real s = 0;
        for (std::size_t m = 0; m < Np(); ++m) s += VFilterMat(n, m) * q(m);
        return s;
    }
};

// ---------------------------------------------------------------------------
// Modal filter operators
// ---------------------------------------------------------------------------

//! Tensor-product modal filter: FilterMat = K3(Fv, Fh, Fh) is applied as three
//! 1D passes, FilterX, then FilterY, then FilterZ (each a function of the
//! previous pass's values). NH, NV: std::size_t or Fixed<N>, as TensorProd3DOp.
template <typename NH = std::size_t, typename NV = std::size_t, typename MemSpace = utility::DeviceSpace>
struct ModalFilter3DTensorProdOp {
    NH nh{};
    NV nv{};
    utility::View<const Real, 2, MemSpace> Fh;  //!< (nh, nh) 1D filter matrix, horizontal
    utility::View<const Real, 2, MemSpace> Fv;  //!< (nv, nv) 1D filter matrix, vertical

    std::size_t Np() const { return nh * nh * nv; }

    template <typename Q>
    Real FilterX(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = j * nh + k * nh * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nh; ++l) s += Fh.data()[i + nh * l] * q(base + l);
        return s;
    }
    template <typename Q>
    Real FilterY(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = i + k * nh * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nh; ++l) s += Fh.data()[j + nh * l] * q(base + l * nh);
        return s;
    }
    template <typename Q>
    Real FilterZ(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t base = i + j * nh;
        Real s = 0;
        for (std::size_t l = 0; l < nv; ++l) s += Fv.data()[k + nv * l] * q(base + l * nh * nh);
        return s;
    }

    template <std::size_t NH2, std::size_t NV2>
    ModalFilter3DTensorProdOp<Fixed<NH2>, Fixed<NV2>, MemSpace> WithFixedExtents() const
    {
        return {Fixed<NH2>{}, Fixed<NV2>{}, Fh, Fv};
    }
};

//! General modal filter: the dense FilterMat (Np, Np), applied in one pass.
template <typename MemSpace = utility::DeviceSpace>
struct ModalFilter3DGeneralOp {
    std::size_t nh = 0;
    std::size_t nv = 0;
    utility::View<const Real, 2, MemSpace> FilterMat;  //!< (Np, Np)

    std::size_t Np() const { return nh * nh * nv; }

    template <typename Q>
    Real Filter(Q&& q, std::size_t i, std::size_t j, std::size_t k) const
    {
        const std::size_t n = i + j * nh + k * nh * nh;
        Real s = 0;
        for (std::size_t m = 0; m < Np(); ++m) s += FilterMat(n, m) * q(m);
        return s;
    }
};

// ---------------------------------------------------------------------------
// Dispatch to compile-time extents
// ---------------------------------------------------------------------------

namespace operation_detail {
template <typename T>
struct IsFixedExtent : std::false_type {};
template <std::size_t N>
struct IsFixedExtent<Fixed<N>> : std::true_type {};

//! Runs f(ij, k, ke) over all nodes of Ne elements of operator o.
//! Device (OpenACC) with compile-time extents: one flat loop over all Np * Ne nodes
//! (the indices by divisions by compile-time constants), so that every thread works;
//! gangs over (k, ke) keep only nh * nh lanes of each busy, too few for the light
//! (memory-bound) kernels at low orders. Otherwise gangs over (k, ke) and vector over
//! ij (on the host: threads over (k, ke), a vectorized loop over ij).
template <typename O, typename F>
void LaunchNodes(const O& o, std::size_t ne, utility::Queue queue, F f)
{
    using NH = std::decay_t<decltype(o.nh)>;
    using NV = std::decay_t<decltype(o.nv)>;
#ifdef _OPENACC
    constexpr bool kFlat = IsFixedExtent<NH>::value && IsFixedExtent<NV>::value;
#else
    constexpr bool kFlat = false;
#endif
    if constexpr (kFlat) {
        constexpr std::size_t nh2 = NH::value * NH::value, npe = nh2 * NV::value;
        utility::ParallelFor(
            npe * ne,
            [=](std::size_t t) {
                const std::size_t ke = t / npe, r = t - ke * npe, k = r / nh2;
                f(r - k * nh2, k, ke);
            },
            queue);
    } else {
        utility::ParallelForGangVector(o.nh * o.nh, o.nv, ne, f, queue);
    }
}

//! Op: an operator template instance with run-time extents (nh, nv) and WithFixedExtents<NH, NV>().
template <typename Op, typename F, std::size_t... P>
void DispatchFixed(const Op& op, F& f, std::index_sequence<P...>)
{
    // P = 0, 1, ... -> Nnode = P + 2 (p = P + 1)
    const bool done =
        op.nh == op.nv && ((op.nh == P + 2 && (f(op.template WithFixedExtents<P + 2, P + 2>()), true)) || ...);
    if (!done) f(op);
}
}  // namespace operation_detail

//! Calls f(op') with op' = op with compile-time extents if p_h == p_v <= kTensorProdMaxOrder, else f(op).
template <typename MemSpace, typename F>
void DispatchExtents(const TensorProd3DOp<std::size_t, std::size_t, MemSpace>& op, F&& f)
{
    operation_detail::DispatchFixed(op, f, std::make_index_sequence<kTensorProdMaxOrder>{});
}
//! The same for ModalFilter3DTensorProdOp.
template <typename MemSpace, typename F>
void DispatchExtents(const ModalFilter3DTensorProdOp<std::size_t, std::size_t, MemSpace>& op, F&& f)
{
    operation_detail::DispatchFixed(op, f, std::make_index_sequence<kTensorProdMaxOrder>{});
}
//! General3DOp: f(op).
template <typename MemSpace, typename F>
void DispatchExtents(const General3DOp<MemSpace>& op, F&& f)
{
    f(op);
}
//! ModalFilter3DGeneralOp: f(op).
template <typename MemSpace, typename F>
void DispatchExtents(const ModalFilter3DGeneralOp<MemSpace>& op, F&& f)
{
    f(op);
}

// ---------------------------------------------------------------------------
// Owners
// ---------------------------------------------------------------------------

//! Builds and keeps the matrices of TensorProd3DOp (Fortran: ElementOperationTensorProd3D_P*).
class ElementOperationTensorProd3D {
public:
    explicit ElementOperationTensorProd3D(const ElementBase3D& elem);

    TensorProd3DOp<std::size_t, std::size_t, utility::DeviceSpace> DeviceOp() const;
    TensorProd3DOp<std::size_t, std::size_t, utility::HostSpace> HostOp() const;

private:
    void SetDiffMats(const ElementBase3D& elem);  //!< Dh_, Dv_
    void SetLiftMats(const ElementBase3D& elem);  //!< LiftH_, LiftV_, LiftM_
    void SetVFilter(const ElementBase3D& elem);   //!< VFilter_

    std::size_t nh_ = 0, nv_ = 0;
    utility::DualArray<Real> Dh_, Dv_, LiftH_, LiftV_, VFilter_, LiftM_;
};

//! Builds and keeps the matrices of General3DOp (Fortran: ElementOperationGeneral, which
//! receives the SparseMats from its caller; here they are built from elem, in ELL format).
class ElementOperationGeneral {
public:
    explicit ElementOperationGeneral(const ElementBase3D& elem);

    General3DOp<utility::DeviceSpace> DeviceOp() const;
    General3DOp<utility::HostSpace> HostOp() const;

private:
    std::size_t nh_ = 0, nv_ = 0;
    common::SparseMat Dx_, Dy_, Dz_, Lift_;
    utility::DualArray<Real> VFilter_;
};

//! Builds and keeps the 1D filter matrices of ModalFilter3DTensorProdOp
//! (Fortran: Setup_ModalFilter[_tracer] of ElementOperationTensorProd3D_P*,
//! which builds them from line elements of orders p_h and p_v).
class ModalFilter3DTensorProd {
public:
    ModalFilter3DTensorProd(const ElementBase3D& elem, const ModalFilterParams& params_h,
                            const ModalFilterParams& params_v, bool tend_flag = false);

    ModalFilter3DTensorProdOp<std::size_t, std::size_t, utility::DeviceSpace> DeviceOp() const;
    ModalFilter3DTensorProdOp<std::size_t, std::size_t, utility::HostSpace> HostOp() const;

private:
    std::size_t nh_ = 0, nv_ = 0;
    utility::DualArray<Real> Fh_, Fv_;
};

//! Keeps the dense ModalFilter of ModalFilter3DGeneralOp (Fortran: Setup_ModalFilter[_tracer]
//! of ElementOperationGeneral).
class ModalFilter3DGeneral {
public:
    ModalFilter3DGeneral(const ElementBase3D& elem, const ModalFilterParams& params_h,
                         const ModalFilterParams& params_v, bool tend_flag = false);

    ModalFilter3DGeneralOp<utility::DeviceSpace> DeviceOp() const;
    ModalFilter3DGeneralOp<utility::HostSpace> HostOp() const;

private:
    std::size_t nh_ = 0, nv_ = 0;
    ModalFilter filter_;
};

// ---------------------------------------------------------------------------
// Batched operations over all elements: q, out (Np, Ne); fq (NfpTot, Ne).
// Op is TensorProd3DOp<std::size_t, std::size_t> or General3DOp (device).
// Launched on queue `queue`; call utility::Fence(queue) before reading on the host.
// ---------------------------------------------------------------------------

namespace operation_detail {
void CheckShape(std::size_t np, std::size_t nfptot, std::size_t q0, std::size_t q1, std::size_t out0, std::size_t out1,
                bool is_face_input, const char* who);

//! Runs body(op', ij, k, ke) over all nodes ((ij, k): ij = i + j*nh) of Ne elements.
template <typename Op, typename Body>
void ForEachNode(const Op& op, std::size_t ne, utility::Queue queue, Body body)
{
    DispatchExtents(op, [&](const auto& o) {
        LaunchNodes(o, ne, queue, [=](std::size_t ij, std::size_t k, std::size_t ke) { body(o, ij, k, ke); });
    });
}
}  // namespace operation_detail

#define FELIB_ELEMENT_OPERATION_APPLY(NAME, MEMBER, FACE)                                                               \
    template <typename Op>                                                                                              \
    void NAME(const Op& op, utility::DeviceView<const Real, 2> q, utility::DeviceView<Real, 2> out,                     \
              utility::Queue queue = utility::kQueueDefault)                                                            \
    {                                                                                                                   \
        operation_detail::CheckShape(op.Np(), op.NfpTot(), q.extent(0), q.extent(1), out.extent(0), out.extent(1), FACE, \
                                     #NAME);                                                                            \
        operation_detail::ForEachNode(op, q.extent(1), queue,                                                           \
                                      [=](const auto& o, std::size_t ij, std::size_t k, std::size_t ke) {               \
                                          const std::size_t i = ij % o.nh, j = ij / o.nh;                               \
                                          const Real* qe = &q(0, ke);                                                   \
                                          out(ij + k * o.nh * o.nh, ke) = o.MEMBER([&](std::size_t n) { return qe[n]; }, i, j, k); \
                                      });                                                                               \
    }

//! out = Dx q
FELIB_ELEMENT_OPERATION_APPLY(ApplyDx, Dx, false)
//! out = Dy q
FELIB_ELEMENT_OPERATION_APPLY(ApplyDy, Dy, false)
//! out = Dz q
FELIB_ELEMENT_OPERATION_APPLY(ApplyDz, Dz, false)
//! out = VFilterPM1 q
FELIB_ELEMENT_OPERATION_APPLY(ApplyVFilterPM1, VFilterPM1, false)
#ifndef _OPENACC
namespace operation_detail {
//! out(i) = s + sum of a(i, c) * x(incx * c) for the K columns of a (column-major, m rows), in the
//! order of the columns, with s = 0 (Add = false) or s = out(i). The loop over the rows is vectorized.
template <std::size_t K, bool Add, typename M>
inline void ColumnsHost(M m_, const Real* __restrict a, const Real* __restrict x, std::size_t incx,
                        Real* __restrict out)
{
    const std::size_t m = m_;
    FELIB_OMP_SIMD(omp simd)
    for (std::size_t i = 0; i < m; ++i) {
        Real s = Add ? out[i] : Real(0);
        for (std::size_t c = 0; c < K; ++c) s += a[i + m * c] * x[incx * c];
        out[i] = s;
    }
}

//! out = A x for a dense matrix A (m, n) (column-major) on the host; the elements of x are incx
//! apart. The columns are taken four at a time (first the n % 4 columns that are left over): so the
//! coefficients and the partial sums fit in the registers for any n, and A is read along the
//! columns. The terms are added in the order of the columns, as in the dot product of each row
//! (VFilterPM1, FilterX, ...), so the results are the same. The dot products of a dense (Np, Np)
//! matrix read A with a stride of Np reals (4 KiB for p = 7), which was about 8 times slower
//! for p = 7. m, n: std::size_t or Fixed<N>; up to Fixed<6>, all the columns are taken at once.
template <typename M, typename N>
inline void DenseMatVecHost(M m, N n_, const Real* __restrict a, const Real* __restrict x, std::size_t incx,
                            Real* __restrict out)
{
    if constexpr (!std::is_same_v<N, std::size_t>) {
        if constexpr (N::value <= 6) {  // all fit in the registers: 7 % faster for p = 5
            ColumnsHost<N::value, false>(m, a, x, incx, out);
            return;
        }
    }
    const std::size_t n = n_;
    std::size_t c = n % 4;
    if (c == 0) {
        c = 4;
        ColumnsHost<4, false>(m, a, x, incx, out);
    } else if (c == 1) {
        ColumnsHost<1, false>(m, a, x, incx, out);
    } else if (c == 2) {
        ColumnsHost<2, false>(m, a, x, incx, out);
    } else {
        ColumnsHost<3, false>(m, a, x, incx, out);
    }
    for (; c < n; c += 4) ColumnsHost<4, true>(m, a + m * c, x + incx * c, incx, out);
}
}  // namespace operation_detail

//! ApplyVFilterPM1 of the general operator on the host: element by element (DenseMatVecHost).
//! out must not share memory with q.
template <typename MemSpace>
void ApplyVFilterPM1(const General3DOp<MemSpace>& op, utility::DeviceView<const Real, 2> q,
                     utility::DeviceView<Real, 2> out, utility::Queue = utility::kQueueDefault)
{
    operation_detail::CheckShape(op.Np(), op.NfpTot(), q.extent(0), q.extent(1), out.extent(0), out.extent(1), false,
                                 "ApplyVFilterPM1");
    const std::size_t ne = q.extent(1);
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < ne; ++ke) {
        operation_detail::DenseMatVecHost(op.Np(), op.Np(), op.VFilterMat.data(), &q(0, ke), 1, &out(0, ke));
    }
}
#endif

//! out = Lift fq   (q is the face values, (NfpTot, Ne))
FELIB_ELEMENT_OPERATION_APPLY(ApplyLift, Lift, true)
//! out = Lift fq with the bottom and top faces only (Fortran: LiftV)
FELIB_ELEMENT_OPERATION_APPLY(ApplyLiftVertical, LiftVertical, true)

#undef FELIB_ELEMENT_OPERATION_APPLY

//! out = Dx fx + Dy fy + Dz fz + Lift fq: the divergence in the reference
//! coordinates with the face term. (Fortran's Div returns the four terms
//! separately so that the solvers can weight them; use the member functions
//! for that.)
template <typename Op>
void Div(const Op& op, utility::DeviceView<const Real, 2> fx, utility::DeviceView<const Real, 2> fy,
         utility::DeviceView<const Real, 2> fz, utility::DeviceView<const Real, 2> fq, utility::DeviceView<Real, 2> out,
         utility::Queue queue = utility::kQueueDefault)
{
    const std::size_t ne = out.extent(1);
    for (auto f : {fx, fy, fz}) {
        operation_detail::CheckShape(op.Np(), op.NfpTot(), f.extent(0), f.extent(1), out.extent(0), ne, false, "Div");
    }
    operation_detail::CheckShape(op.Np(), op.NfpTot(), fq.extent(0), fq.extent(1), out.extent(0), ne, true, "Div");
    operation_detail::ForEachNode(op, ne, queue, [=](const auto& o, std::size_t ij, std::size_t k, std::size_t ke) {
        const std::size_t i = ij % o.nh, j = ij / o.nh;
        const Real *fxe = &fx(0, ke), *fye = &fy(0, ke), *fze = &fz(0, ke), *fqe = &fq(0, ke);
        out(ij + k * o.nh * o.nh, ke) = o.Dx([&](std::size_t n) { return fxe[n]; }, i, j, k) +
                                        o.Dy([&](std::size_t n) { return fye[n]; }, i, j, k) +
                                        o.Dz([&](std::size_t n) { return fze[n]; }, i, j, k) +
                                        o.Lift([&](std::size_t fp) { return fqe[fp]; }, i, j, k);
    });
}

// ---------------------------------------------------------------------------
// Fused divergence with the solver's fluxes and tendencies
// ---------------------------------------------------------------------------

//! A node of FusedDiv: (ij, k) of element ke, ij = i + j*nh, n = ij + k*nh*nh.
struct NodeIndex {
    std::size_t ij, k, n, ke;
};

//! The metric factors of FusedDiv, (Np, Ne) each.
struct DivMetric {
    utility::DeviceView<const Real, 2> e11, e22, e33, gsqrt;
};

namespace operation_detail {
void CheckFusedDivArgs(std::size_t np, std::size_t nfptot, std::size_t nvar, std::size_t ne,
                       utility::DeviceView<const Real, 3> fq, const DivMetric& metric,
                       utility::DeviceView<Real, 4> work, bool use_work);

template <typename T>
struct IsTensorProd3DOp : std::false_type {};
template <typename NH, typename NV, typename MemSpace>
struct IsTensorProd3DOp<TensorProd3DOp<NH, NV, MemSpace>> : std::true_type {};

//! Per node (the device): kernel 1 writes the fluxes of
//! all nodes to work, kernel 2 computes div at each node and calls tend (TensorProd3DOp:
//! in the order of the Fortran GPU kernel, DivFortranGpuOrder).
template <std::size_t NVar, typename O, typename FluxFn, typename TendFn>
void FusedDivPerNode(const O& o, std::size_t ne, FluxFn flux, utility::DeviceView<const Real, 3> fq,
                     const DivMetric& mt, TendFn tend, utility::DeviceView<Real, 4> work, utility::Queue queue)
{
    LaunchNodes(o, ne, queue, [=](std::size_t ij, std::size_t k, std::size_t ke) {
        const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
        Real f[3][NVar];
        flux(o, nd, f);
        for (std::size_t v = 0; v < NVar; ++v)
            for (std::size_t d = 0; d < 3; ++d) work(nd.n, d, v, ke) = f[d][v];
    });
    const utility::DeviceView<const Real, 4> wc = work;
    // div at a node for variable v
    const auto div_v = [=](const NodeIndex& nd, std::size_t v, std::size_t i, std::size_t j) {
        const std::size_t k = nd.k, ke = nd.ke;
        const Real *fx = &wc(0, 0, v, ke), *fy = &wc(0, 1, v, ke), *fz = &wc(0, 2, v, ke);
        const Real* fqe = &fq(0, v, ke);
        if constexpr (IsTensorProd3DOp<O>::value) {
            return o.DivFortranGpuOrder(fx, fy, fz, fqe, i, j, k, mt.e11(nd.n, ke), mt.e22(nd.n, ke), mt.e33(nd.n, ke),
                                        mt.gsqrt(nd.n, ke));
        }
        return (mt.e11(nd.n, ke) * o.Dx([&](std::size_t m) { return fx[m]; }, i, j, k) +
                mt.e22(nd.n, ke) * o.Dy([&](std::size_t m) { return fy[m]; }, i, j, k) +
                mt.e33(nd.n, ke) * o.Dz([&](std::size_t m) { return fz[m]; }, i, j, k) +
                o.Lift([&](std::size_t fp) { return fqe[fp]; }, i, j, k)) /
               mt.gsqrt(nd.n, ke);
    };
    LaunchNodes(o, ne, queue, [=](std::size_t ij, std::size_t k, std::size_t ke) {
        const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
        const std::size_t i = ij % o.nh, j = ij / o.nh;
        Real div[NVar];
        for (std::size_t v = 0; v < NVar; ++v) div[v] = div_v(nd, v, i, j);
        tend(o, nd, div);
    });
}

#ifndef _OPENACC
//! A work buffer of the calling thread (host), at least n reals, kept between calls:
//! allocating it in every call cost up to 5 % of the tendency on the CPU (S4f).
inline Real* HostThreadBuffer(std::size_t n)
{
    static thread_local std::vector<Real> buf;
    if (buf.size() < n) buf.resize(n);
    return buf.data();
}

//! The leading dimension of the host work buffers for arrays of n reals: n rounded up to
//! 8 reals (64 bytes, a cache line), plus 8 if the number of cache lines is even.
constexpr std::size_t BufferLeadingDim(std::size_t n)
{
    const std::size_t ld = (n + 7) / 8 * 8;
    return (ld / 8) % 2 == 0 ? ld + 8 : ld;
}

//! dx = Dx f, dy = Dy f, dz = Dz f for one element (host, tensor-product), for the gradient: the 1D
//! passes of DivTensorProdHost, which does not call these functions because it became slower with
//! them (by 13 % in the tendencies of the HEVE scheme, GCC 12).
template <typename NH, typename NV>
inline void DiffXHost(NH nh, NV nv, const Real* __restrict dh, const Real* __restrict f, Real* __restrict dx)
{
    for (std::size_t jk = 0; jk < nh * nv; ++jk) {
        FELIB_OMP_SIMD(omp simd)
        for (std::size_t i = 0; i < nh; ++i) {
            dx[i + nh * jk] = SumFortranOrder(
                nh, [&](std::size_t l) { return dh[i + nh * l]; }, [&](std::size_t l) { return f[l + nh * jk]; });
        }
    }
}
template <typename NH, typename NV>
inline void DiffYHost(NH nh, NV nv, const Real* __restrict dh, const Real* __restrict f, Real* __restrict dy)
{
    const std::size_t nh2 = nh * nh;
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            FELIB_OMP_SIMD(omp simd)
            for (std::size_t i = 0; i < nh; ++i) {
                dy[i + nh * j + nh2 * k] = SumFortranOrder(
                    nh, [&](std::size_t l) { return f[i + nh * l + nh2 * k]; },
                    [&](std::size_t l) { return dh[j + nh * l]; });
            }
        }
    }
}
template <typename NH, typename NV>
inline void DiffZHost(NH nh, NV nv, const Real* __restrict dv, const Real* __restrict f, Real* __restrict dz)
{
    const std::size_t nh2 = nh * nh;
    for (std::size_t k = 0; k < nv; ++k) {
        FELIB_OMP_SIMD(omp simd)
        for (std::size_t ij = 0; ij < nh2; ++ij) {
            dz[ij + nh2 * k] = SumFortranOrder(
                nv, [&](std::size_t l) { return f[ij + nh2 * l]; }, [&](std::size_t l) { return dv[k + nv * l]; });
        }
    }
}

//! out = e d + Lift fq for one element (host, tensor-product; see TensorProd3DOp::Lift).
template <typename NH, typename NV>
inline void AddLiftHost(NH nh, NV nv, const Real* __restrict lh, const Real* __restrict lv, const Real* __restrict fq,
                        const Real* __restrict e, const Real* __restrict d, Real* __restrict out)
{
    const std::size_t nh2 = nh * nh, nfph = nh * nv, is = 4 * nfph;
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            FELIB_OMP_SIMD(omp simd)
            for (std::size_t i = 0; i < nh; ++i) {
                const Real lift = lh[j] * fq[i + k * nh] + lh[i + nh] * fq[nfph + j + k * nh] +
                                  lh[j + nh] * fq[2 * nfph + i + k * nh] + lh[i] * fq[3 * nfph + j + k * nh] +
                                  lv[k] * fq[is + i + j * nh] + lv[k + nv] * fq[is + nh2 + i + j * nh];
                const std::size_t n = i + nh * j + nh2 * k;
                out[n] = e[n] * d[n] + lift;
            }
        }
    }
}

//! out = (E11 Dx fx + E22 Dy fy + E33 Dz fz + Lift fq) / g for one element and one
//! variable (host, tensor-product), as the Fortran CPU kernels (Div_var5 and the tendency
//! loop of cal_tend): 1D passes with i (or ij) innermost that write the derivatives only
//! (dx, dy, dz: Np each, work), with the sums of SumFortranOrder, then one loop that
//! applies the metric and Lift. The __restrict parameters let the compiler keep the
//! coefficients in registers.
template <typename NH, typename NV>
inline void DivTensorProdHost(NH nh, NV nv, const Real* __restrict dh, const Real* __restrict dv,
                              const Real* __restrict lh, const Real* __restrict lv, const Real* __restrict fx,
                              const Real* __restrict fy, const Real* __restrict fz, const Real* __restrict fq,
                              const Real* __restrict e11, const Real* __restrict e22, const Real* __restrict e33,
                              const Real* __restrict g, Real* __restrict dx, Real* __restrict dy,
                              Real* __restrict dz, Real* __restrict out)
{
    const std::size_t nh2 = nh * nh;
    for (std::size_t jk = 0; jk < nh * nv; ++jk) {
        FELIB_OMP_SIMD(omp simd)
        for (std::size_t i = 0; i < nh; ++i) {
            dx[i + nh * jk] = SumFortranOrder(
                nh, [&](std::size_t l) { return dh[i + nh * l]; }, [&](std::size_t l) { return fx[l + nh * jk]; });
        }
    }
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            FELIB_OMP_SIMD(omp simd)
            for (std::size_t i = 0; i < nh; ++i) {
                dy[i + nh * j + nh2 * k] = SumFortranOrder(
                    nh, [&](std::size_t l) { return fy[i + nh * l + nh2 * k]; },
                    [&](std::size_t l) { return dh[j + nh * l]; });
            }
        }
    }
    for (std::size_t k = 0; k < nv; ++k) {
        FELIB_OMP_SIMD(omp simd)
        for (std::size_t ij = 0; ij < nh2; ++ij) {
            dz[ij + nh2 * k] = SumFortranOrder(
                nv, [&](std::size_t l) { return fz[ij + nh2 * l]; }, [&](std::size_t l) { return dv[k + nv * l]; });
        }
    }
    // Lift: the face nodes on the lines through the node normal to each face (TensorProd3DOp::Lift)
    const std::size_t nfph = nh * nv, is = 4 * nfph;
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            FELIB_OMP_SIMD(omp simd)
            for (std::size_t i = 0; i < nh; ++i) {
                const Real lift = lh[j] * fq[i + k * nh] + lh[i + nh] * fq[nfph + j + k * nh] +
                                  lh[j + nh] * fq[2 * nfph + i + k * nh] + lh[i] * fq[3 * nfph + j + k * nh] +
                                  lv[k] * fq[is + i + j * nh] + lv[k + nv] * fq[is + nh2 + i + j * nh];
                const std::size_t n = i + nh * j + nh2 * k;
                out[n] = (e11[n] * dx[n] + e22[n] * dy[n] + e33[n] * dz[n] + lift) * (1.0 / g[n]);
            }
        }
    }
}

//! out = (E11 Dx fx + E22 Dy fy + E33 Dz fz + Lift fq) / g for one element and one
//! variable (host, General3DOp), as the Fortran CPU kernels (element_operation_general_Div
//! and the tendency loop of cal_tend): the ELL products run over the rows in the innermost
//! loop (EllView::MatVec). With the row-wise products of the member functions (RowDot at
//! each node), nothing was vectorized, and the tracer advection took 1.6 times as long.
//! dx, dy, dz, dl: Np each, work; no array may overlap another.
template <typename O>
inline void DivGeneralHost(const O& o, const Real* __restrict fx, const Real* __restrict fy,
                           const Real* __restrict fz, const Real* __restrict fq, const Real* __restrict e11,
                           const Real* __restrict e22, const Real* __restrict e33, const Real* __restrict g,
                           Real* __restrict dx, Real* __restrict dy, Real* __restrict dz, Real* __restrict dl,
                           Real* __restrict out)
{
    o.DxMat.MatVec(fx, dx);
    o.DyMat.MatVec(fy, dy);
    o.DzMat.MatVec(fz, dz);
    o.LiftMat.MatVec(fq, dl);
    const std::size_t np = o.Np();
    FELIB_OMP_SIMD(omp simd)
    for (std::size_t n = 0; n < np; ++n) {
        out[n] = (e11[n] * dx[n] + e22[n] * dy[n] + e33[n] * dz[n] + dl[n]) / g[n];
    }
}

//! Host: element by element, the fluxes in a per-thread buffer (3 NVar arrays), div by
//! DivTensorProdHost or DivGeneralHost (NVar arrays, with up to 4 arrays of work for the
//! terms of one variable), then tend; the loops over the nodes are vectorized over ij.
template <std::size_t NVar, typename O, typename FluxFn, typename TendFn>
void FusedDivHost(const O& o, std::size_t ne, FluxFn flux, utility::DeviceView<const Real, 3> fq,
                  const DivMetric& mt, TendFn tend)
{
    const std::size_t np = o.Np();
    // The leading dimension of the buffers: Np rounded up to a cache line (8 reals), and an odd
    // number of cache lines, so that up to 64 arrays start in different L1 cache sets. With
    // ld = Np = 512 (p = 7), the arrays started 4 KiB apart: the 15 flux streams shared the same
    // L1 cache sets and the loads aliased the stores (the tendency was 25 % slower).
    const std::size_t ld = BufferLeadingDim(np);
    FELIB_OMP(omp parallel)
    {
        const FluxFn fl = flux;  // per-thread copies (no reloads through a shared functor)
        const TendFn tl = tend;
        Real* const fb = HostThreadBuffer((4 * NVar + 4) * ld);  // fb[(v * 3 + d) * ld + n]
        Real* const db = fb + 3 * NVar * ld;  // db[v * ld + n]
        Real* const tb = db + NVar * ld;  // tb[d * ld + n]: the derivatives (and Lift) of one variable
        FELIB_OMP(omp for)
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t k = 0; k < o.nv; ++k) {
                FELIB_OMP_SIMD(omp simd)
                for (std::size_t ij = 0; ij < o.nh * o.nh; ++ij) {
                    const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
                    Real f[3][NVar];
                    fl(o, nd, f);
                    for (std::size_t v = 0; v < NVar; ++v)
                        for (std::size_t d = 0; d < 3; ++d) fb[(v * 3 + d) * ld + nd.n] = f[d][v];
                }
            }
            for (std::size_t v = 0; v < NVar; ++v) {
                const Real* fv = fb + 3 * v * ld;
                if constexpr (IsTensorProd3DOp<O>::value) {
                    DivTensorProdHost(o.nh, o.nv, o.Dh.data(), o.Dv.data(), o.LiftH.data(), o.LiftV.data(), fv,
                                      fv + ld, fv + 2 * ld, &fq(0, v, ke), &mt.e11(0, ke), &mt.e22(0, ke),
                                      &mt.e33(0, ke), &mt.gsqrt(0, ke), tb, tb + ld, tb + 2 * ld, db + v * ld);
                } else {
                    DivGeneralHost(o, fv, fv + ld, fv + 2 * ld, &fq(0, v, ke), &mt.e11(0, ke), &mt.e22(0, ke),
                                   &mt.e33(0, ke), &mt.gsqrt(0, ke), tb, tb + ld, tb + 2 * ld, tb + 3 * ld,
                                   db + v * ld);
                }
            }
            for (std::size_t k = 0; k < o.nv; ++k) {
                FELIB_OMP_SIMD(omp simd)
                for (std::size_t ij = 0; ij < o.nh * o.nh; ++ij) {
                    const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
                    Real div[NVar];
                    for (std::size_t v = 0; v < NVar; ++v) div[v] = db[v * ld + nd.n];
                    tl(o, nd, div);
                }
            }
        }
    }
}
#endif
}  // namespace operation_detail

//! The divergence of NVar variables fused with the solver's fluxes and tendencies
//! (Fortran: the flux loop, Div_var5 / ElementOperationGPU_DivVar5 and the tendency
//! loop of the solvers, e.g. atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend[_interior_gpu]):
//! at every node of the Ne elements,
//!
//!   tend(o, nd, div)   with  div[v] = (E11 Dx Fx_v + E22 Dy Fy_v + E33 Dz Fz_v + Lift fq_v) / Gsqrt,
//!   flux(o, nd, F)     giving F[0][v] = Fx_v, F[1][v] = Fy_v, F[2][v] = Fz_v at node nd,
//!
//! for v in [0, NVar). The solver writes flux and tend once for the host and the
//! device; o is op with compile-time extents if available (DispatchExtents), nd the
//! node (NodeIndex). Signatures (generic lambdas capturing views by value):
//!   flux: void(const auto& o, const NodeIndex& nd, Real (&F)[3][NVar])
//!   tend: void(const auto& o, const NodeIndex& nd, const Real (&div)[NVar])
//! flux may read anything except the outputs of tend; tend may write node (nd.n, nd.ke)
//! of its outputs only (the implementations call them in different orders).
//!
//! fq: (NfpTot, NVar, Ne), the face terms (e.g. the boundary flux differences);
//! metric: E11, E22, E33, Gsqrt (Np, Ne);
//! work: (Np, 3, NVar, Ne), the fluxes of all nodes for the per-node implementation.
//!
//! Implementations:
//!  - device: per node (two kernels: the fluxes to work, then div and tend at each node
//!    with the member functions)
//!  - host (built without OpenACC): element by element, the fluxes in a per-thread buffer
//!    and div by vectorized loops over the nodes (TensorProd3DOp: 1D passes, General3DOp:
//!    the ELL products column by column), as the Fortran CPU kernels; work is not touched
//!    and may be empty.
//! @throws std::invalid_argument on a shape mismatch.
template <std::size_t NVar, typename Op, typename FluxFn, typename TendFn>
void FusedDiv(const Op& op, std::size_t ne, FluxFn flux, utility::DeviceView<const Real, 3> fq,
              const DivMetric& metric, TendFn tend, utility::DeviceView<Real, 4> work,
              utility::Queue queue = utility::kQueueDefault)
{
    static_assert(NVar > 0, "FusedDiv: NVar must be positive");
    operation_detail::CheckFusedDivArgs(op.Np(), op.NfpTot(), NVar, ne, fq, metric, work, utility::kHasDevice);
    if (ne == 0) return;
    DispatchExtents(op, [&](const auto& o) {
#ifdef _OPENACC
        operation_detail::FusedDivPerNode<NVar>(o, ne, flux, fq, metric, tend, work, queue);
#else
        (void)queue;
        operation_detail::FusedDivHost<NVar>(o, ne, flux, fq, metric, tend);
#endif
    });
}

namespace operation_detail {
void CheckFusedGradArgs(std::size_t np, std::size_t nfptot, std::size_t ne, utility::DeviceView<const Real, 3> fq,
                        const DivMetric& metric, utility::DeviceView<Real, 3> work, bool use_work);

//! Device: kernel 1 writes the values of all nodes to work, kernel 2 computes the gradient at each node.
template <typename O, typename ValFn, typename OutFn>
void FusedGradPerNode(const O& o, std::size_t ne, ValFn val, utility::DeviceView<const Real, 3> fq,
                      const DivMetric& mt, OutFn out, utility::DeviceView<Real, 3> work, bool vertical,
                      utility::Queue queue)
{
    LaunchNodes(o, ne, queue, [=](std::size_t ij, std::size_t k, std::size_t ke) {
        const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
        Real q[2];
        val(o, nd, q);
        work(nd.n, 0, ke) = q[0];
        work(nd.n, 1, ke) = q[1];
    });
    const utility::DeviceView<const Real, 3> wc = work;
    LaunchNodes(o, ne, queue, [=](std::size_t ij, std::size_t k, std::size_t ke) {
        const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
        const std::size_t i = ij % o.nh, j = ij / o.nh;
        const Real *qh = &wc(0, 0, ke), *qv = &wc(0, 1, ke);
        const Real *f0 = &fq(0, 0, ke), *f1 = &fq(0, 1, ke), *f2 = &fq(0, 2, ke);
        Real g[3];
        g[0] = mt.e11(nd.n, ke) * o.Dx([&](std::size_t m) { return qh[m]; }, i, j, k) +
               o.Lift([&](std::size_t fp) { return f0[fp]; }, i, j, k);
        g[1] = mt.e22(nd.n, ke) * o.Dy([&](std::size_t m) { return qh[m]; }, i, j, k) +
               o.Lift([&](std::size_t fp) { return f1[fp]; }, i, j, k);
        g[2] = 0.0;
        if (vertical) {
            g[2] = mt.e33(nd.n, ke) * o.Dz([&](std::size_t m) { return qv[m]; }, i, j, k) +
                   o.Lift([&](std::size_t fp) { return f2[fp]; }, i, j, k);
        }
        out(o, nd, g);
    });
}

#ifndef _OPENACC
//! Host: element by element, with the values and the gradient in a per-thread buffer and
//! vectorized loops over the nodes, as FusedDivHost.
template <typename O, typename ValFn, typename OutFn>
void FusedGradHost(const O& o, std::size_t ne, ValFn val, utility::DeviceView<const Real, 3> fq, const DivMetric& mt,
                   OutFn out, bool vertical)
{
    const std::size_t np = o.Np();
    const std::size_t ld = BufferLeadingDim(np);
    FELIB_OMP(omp parallel)
    {
        const ValFn vl = val;
        const OutFn ol = out;
        Real* const qh = HostThreadBuffer(7 * ld);
        Real *const qv = qh + ld, *const gb = qh + 2 * ld, *const d = qh + 5 * ld, *const lf = qh + 6 * ld;
        for (std::size_t n = 0; n < np; ++n) gb[2 * ld + n] = 0.0;
        FELIB_OMP(omp for)
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t k = 0; k < o.nv; ++k) {
                FELIB_OMP_SIMD(omp simd)
                for (std::size_t ij = 0; ij < o.nh * o.nh; ++ij) {
                    const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
                    Real q[2];
                    vl(o, nd, q);
                    qh[nd.n] = q[0];
                    qv[nd.n] = q[1];
                }
            }
            const Real* const e[3] = {&mt.e11(0, ke), &mt.e22(0, ke), &mt.e33(0, ke)};
            for (std::size_t c = 0; c < (vertical ? 3u : 2u); ++c) {
                Real* const g = gb + c * ld;
                if constexpr (IsTensorProd3DOp<O>::value) {
                    if (c == 0) DiffXHost(o.nh, o.nv, o.Dh.data(), qh, d);
                    if (c == 1) DiffYHost(o.nh, o.nv, o.Dh.data(), qh, d);
                    if (c == 2) DiffZHost(o.nh, o.nv, o.Dv.data(), qv, d);
                    AddLiftHost(o.nh, o.nv, o.LiftH.data(), o.LiftV.data(), &fq(0, c, ke), e[c], d, g);
                } else {
                    (c == 0 ? o.DxMat : (c == 1 ? o.DyMat : o.DzMat)).MatVec(c == 2 ? qv : qh, d);
                    o.LiftMat.MatVec(&fq(0, c, ke), lf);
                    const Real* const ec = e[c];
                    FELIB_OMP_SIMD(omp simd)
                    for (std::size_t n = 0; n < np; ++n) g[n] = ec[n] * d[n] + lf[n];
                }
            }
            for (std::size_t k = 0; k < o.nv; ++k) {
                FELIB_OMP_SIMD(omp simd)
                for (std::size_t ij = 0; ij < o.nh * o.nh; ++ij) {
                    const NodeIndex nd{ij, k, ij + k * o.nh * o.nh, ke};
                    const Real g[3] = {gb[nd.n], gb[ld + nd.n], gb[2 * ld + nd.n]};
                    ol(o, nd, g);
                }
            }
        }
    }
}
#endif
}  // namespace operation_detail

//! The gradient of a scalar with the face terms (local DGM), fused with the evaluation of the
//! scalar and the use of the result: at every node of the Ne elements,
//!
//!   out(o, nd, g)  with  g[0] = E11 Dx q0 + Lift fq_0, g[1] = E22 Dy q0 + Lift fq_1,
//!                        g[2] = E33 Dz q1 + Lift fq_2   (0 unless vertical),
//!   val(o, nd, q)  giving q[0] = q0 (differentiated horizontally) and q[1] = q1 (vertically).
//!
//! Signatures and rules as FusedDiv:
//!   val: void(const auto& o, const NodeIndex& nd, Real (&q)[2])
//!   out: void(const auto& o, const NodeIndex& nd, const Real (&g)[3])
//! fq: (NfpTot, 3, Ne), the face terms of the three components; metric: gsqrt is not used;
//! work: (Np, 2, Ne) on the device, not touched on the host (may be empty).
//! @throws std::invalid_argument on a shape mismatch.
template <typename Op, typename ValFn, typename OutFn>
void FusedGrad(const Op& op, std::size_t ne, ValFn val, utility::DeviceView<const Real, 3> fq, const DivMetric& metric,
               OutFn out, utility::DeviceView<Real, 3> work, bool vertical = true,
               utility::Queue queue = utility::kQueueDefault)
{
    operation_detail::CheckFusedGradArgs(op.Np(), op.NfpTot(), ne, fq, metric, work, utility::kHasDevice);
    if (ne == 0) return;
    DispatchExtents(op, [&](const auto& o) {
#ifdef _OPENACC
        operation_detail::FusedGradPerNode(o, ne, val, fq, metric, out, work, vertical, queue);
#else
        (void)queue;
        operation_detail::FusedGradHost(o, ne, val, fq, metric, out, vertical);
#endif
    });
}

namespace operation_detail {
void CheckFilterArgs(std::size_t np, utility::DeviceView<const Real, 2> q, utility::DeviceView<Real, 2> out,
                     utility::DeviceView<Real, 2> work, bool use_work);

#ifndef _OPENACC
//! nh * nh, as a compile-time extent if nh is one.
template <std::size_t N>
constexpr Fixed<N * N> Square(Fixed<N>) { return {}; }
constexpr std::size_t Square(std::size_t n) { return n * n; }

//! out = FilterMat in for one element (host). The tensor-product filter runs its three 1D passes
//! in a row, as the Fortran CPU kernel (element_operation_kernel_matvec_ModalFilter_P*): in x, each
//! line in x is the product of Fh and the line; in y and z, the layers in y or z are the columns and
//! a row of the 1D matrix the coefficients. work: 2 Np reals. The arrays must not overlap.
template <typename NH, typename NV, typename MemSpace>
inline void ModalFilterElementHost(const ModalFilter3DTensorProdOp<NH, NV, MemSpace>& o, const Real* __restrict in,
                                   Real* __restrict work, Real* __restrict out)
{
    const std::size_t nh = o.nh, nv = o.nv, nh2 = nh * nh;
    const Real *const fh = o.Fh.data(), *const fv = o.Fv.data();
    Real* const w2 = work + nh2 * nv;
    for (std::size_t jk = 0; jk < nh * nv; ++jk) DenseMatVecHost(o.nh, o.nh, fh, in + nh * jk, 1, work + nh * jk);
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            DenseMatVecHost(o.nh, o.nh, work + nh2 * k, fh + j, nh, w2 + nh * j + nh2 * k);
        }
    }
    for (std::size_t k = 0; k < nv; ++k) DenseMatVecHost(Square(o.nh), o.nv, w2, fv + k, nv, out + nh2 * k);
}
template <typename MemSpace>
inline void ModalFilterElementHost(const ModalFilter3DGeneralOp<MemSpace>& o, const Real* __restrict in, Real*,
                                   Real* __restrict out)
{
    DenseMatVecHost(o.Np(), o.Np(), o.FilterMat.data(), in, 1, out);
}

//! ApplyModalFilter on the host: element by element, so that q and out are each accessed once
//! (the three batched passes of the tensor-product filter move the data three times).
template <typename Op>
void ApplyModalFilterHost(const Op& op, utility::DeviceView<const Real, 2> q, utility::DeviceView<Real, 2> out)
{
    DispatchExtents(op, [&](const auto& o) {
        const std::size_t ne = q.extent(1);
        FELIB_OMP(omp parallel)
        {
            Real* const work = HostThreadBuffer(2 * o.Np());
            FELIB_OMP(omp for)
            for (std::size_t ke = 0; ke < ne; ++ke) ModalFilterElementHost(o, &q(0, ke), work, &out(0, ke));
        }
    });
}
#endif
}  // namespace operation_detail

//! out = FilterMat q (Fortran: ModalFilter_tracer, and ModalFilter_var5 for each variable).
//! The tensor-product filter runs three kernels, q -> out -> work -> out; work (Np, Ne) is
//! scratch. The general filter runs one kernel and does not touch work. On the host (built
//! without OpenACC) both run element by element instead (ModalFilterElementHost) and do not
//! touch work.
//! @throws std::invalid_argument on a shape mismatch, or if out shares memory with q
//!         (or, for the tensor-product filter, work with q or out).
template <typename MemSpace>
void ApplyModalFilter(const ModalFilter3DTensorProdOp<std::size_t, std::size_t, MemSpace>& op,
                      utility::DeviceView<const Real, 2> q, utility::DeviceView<Real, 2> out,
                      utility::DeviceView<Real, 2> work, utility::Queue queue = utility::kQueueDefault)
{
    operation_detail::CheckFilterArgs(op.Np(), q, out, work, true);
#ifndef _OPENACC
    (void)queue;
    operation_detail::ApplyModalFilterHost(op, q, out);
#else
    const std::size_t ne = q.extent(1);
    const utility::DeviceView<const Real, 2> outc = out, workc = work;
    operation_detail::ForEachNode(op, ne, queue, [=](const auto& o, std::size_t ij, std::size_t k, std::size_t ke) {
        const Real* qe = &q(0, ke);
        out(ij + k * o.nh * o.nh, ke) = o.FilterX([&](std::size_t n) { return qe[n]; }, ij % o.nh, ij / o.nh, k);
    });
    operation_detail::ForEachNode(op, ne, queue, [=](const auto& o, std::size_t ij, std::size_t k, std::size_t ke) {
        const Real* qe = &outc(0, ke);
        work(ij + k * o.nh * o.nh, ke) = o.FilterY([&](std::size_t n) { return qe[n]; }, ij % o.nh, ij / o.nh, k);
    });
    operation_detail::ForEachNode(op, ne, queue, [=](const auto& o, std::size_t ij, std::size_t k, std::size_t ke) {
        const Real* qe = &workc(0, ke);
        out(ij + k * o.nh * o.nh, ke) = o.FilterZ([&](std::size_t n) { return qe[n]; }, ij % o.nh, ij / o.nh, k);
    });
#endif
}

template <typename MemSpace>
void ApplyModalFilter(const ModalFilter3DGeneralOp<MemSpace>& op, utility::DeviceView<const Real, 2> q,
                      utility::DeviceView<Real, 2> out, utility::DeviceView<Real, 2> work,
                      utility::Queue queue = utility::kQueueDefault)
{
    operation_detail::CheckFilterArgs(op.Np(), q, out, work, false);
#ifndef _OPENACC
    (void)queue;
    operation_detail::ApplyModalFilterHost(op, q, out);
#else
    const std::size_t ne = q.extent(1);
    operation_detail::ForEachNode(op, ne, queue, [=](const auto& o, std::size_t ij, std::size_t k, std::size_t ke) {
        const Real* qe = &q(0, ke);
        out(ij + k * o.nh * o.nh, ke) = o.Filter([&](std::size_t n) { return qe[n]; }, ij % o.nh, ij / o.nh, k);
    });
#endif
}

}  // namespace element
}  // namespace FElib
