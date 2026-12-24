/*
 * @par Description
 * Elementwise operations on 3D elements. See scale_element_operation.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "scale_element_operation.hpp"

#include <stdexcept>
#include <string>

#include "scale_element_line.hpp"

namespace FElib {
namespace element {

namespace operation_detail {

void CheckShape(std::size_t np, std::size_t nfptot, std::size_t q0, std::size_t q1, std::size_t out0, std::size_t out1,
                bool is_face_input, const char* who)
{
    const std::size_t nin = is_face_input ? nfptot : np;
    if (q0 != nin || out0 != np || q1 != out1) {
        throw std::invalid_argument(std::string(who) + ": shape mismatch");
    }
}

void CheckFilterArgs(std::size_t np, utility::DeviceView<const Real, 2> q, utility::DeviceView<Real, 2> out,
                     utility::DeviceView<Real, 2> work, bool use_work)
{
    if (q.extent(0) != np || out.extent(0) != np || q.extent(1) != out.extent(1) ||
        (use_work && (work.extent(0) != np || work.extent(1) != q.extent(1)))) {
        throw std::invalid_argument("ApplyModalFilter: shape mismatch");
    }
    if (q.extent(1) == 0) return;
    auto overlap = [](const Real* a, const Real* b, std::size_t n) { return a < b + n && b < a + n; };
    const std::size_t n = q.size();
    if (overlap(q.data(), out.data(), n) ||
        (use_work && (overlap(work.data(), q.data(), n) || overlap(work.data(), out.data(), n)))) {
        throw std::invalid_argument("ApplyModalFilter: q, out and work must not share memory");
    }
}

void CheckFusedDivArgs(std::size_t np, std::size_t nfptot, std::size_t nvar, std::size_t ne,
                       utility::DeviceView<const Real, 3> fq, const DivMetric& metric, utility::DeviceView<Real, 4> work,
                       bool use_work)
{
    bool ok = fq.extent(0) == nfptot && fq.extent(1) == nvar && fq.extent(2) == ne;
    for (const auto& m : {metric.e11, metric.e22, metric.e33, metric.gsqrt}) {
        ok = ok && m.extent(0) == np && m.extent(1) == ne;
    }
    if (use_work) {
        ok = ok && work.extent(0) == np && work.extent(1) == 3 && work.extent(2) == nvar && work.extent(3) == ne;
    }
    if (!ok) throw std::invalid_argument("FusedDiv: shape mismatch");
}

void CheckFusedGradArgs(std::size_t np, std::size_t nfptot, std::size_t ne, utility::DeviceView<const Real, 3> fq,
                        const DivMetric& metric, utility::DeviceView<Real, 3> work, bool use_work)
{
    bool ok = fq.extent(0) == nfptot && fq.extent(1) == 3 && fq.extent(2) == ne;
    for (const auto& m : {metric.e11, metric.e22, metric.e33}) ok = ok && m.extent(0) == np && m.extent(1) == ne;
    if (use_work) ok = ok && work.extent(0) == np && work.extent(1) == 2 && work.extent(2) == ne;
    if (!ok) throw std::invalid_argument("FusedGrad: shape mismatch");
}

}  // namespace operation_detail

// ---------------------------------------------------------------------------
// ElementOperationTensorProd3D
// ---------------------------------------------------------------------------

ElementOperationTensorProd3D::ElementOperationTensorProd3D(const ElementBase3D& elem)
    : nh_(static_cast<std::size_t>(elem.Nnode_h1D())),
      nv_(static_cast<std::size_t>(elem.Nnode_v())),
      Dh_(nh_ * nh_),
      Dv_(nv_ * nv_),
      LiftH_(nh_ * 2),
      LiftV_(nv_ * 2),
      VFilter_(nv_ * nv_),
      LiftM_(nh_ * nh_ * nv_ * 6)
{
    const std::size_t nh = nh_, nv = nv_, nh2 = nh * nh;
    const std::size_t nfph = nh * nv;

    auto Dh = Dh_.HostView<2>(nh, nh);
    auto Dv = Dv_.HostView<2>(nv, nv);
    auto LiftH = LiftH_.HostView<2>(nh, 2);
    auto LiftV = LiftV_.HostView<2>(nv, 2);
    auto VFilter = VFilter_.HostView<2>(nv, nv);

    // The 3D matrices are tensor products; take the 1D factors from a line of nodes.
    const auto Dx1 = elem.Dx1();
    const auto Dx3 = elem.Dx3();
    const auto Lift = elem.Lift();
    for (std::size_t l = 0; l < nh; ++l) {
        for (std::size_t i = 0; i < nh; ++i) Dh(i, l) = Dx1(i, l);
    }
    for (std::size_t l = 0; l < nv; ++l) {
        for (std::size_t k = 0; k < nv; ++k) Dv(k, l) = Dx3(k * nh2, l * nh2);
    }
    // Face 3 (x1 = -1) and face 1 (x1 = +1) at the face node (j, k) = (0, 0): nodes (i, 0, 0).
    for (std::size_t i = 0; i < nh; ++i) {
        LiftH(i, 0) = Lift(i, 3 * nfph);
        LiftH(i, 1) = Lift(i, 1 * nfph);
    }
    // Bottom (face 4) and top (face 5) at the face node (i, j) = (0, 0): nodes (0, 0, k).
    for (std::size_t k = 0; k < nv; ++k) {
        LiftV(k, 0) = Lift(k * nh2, 4 * nfph);
        LiftV(k, 1) = Lift(k * nh2, 4 * nfph + nh2);
    }

    // The lifting coefficient of each node for the face node on its normal line through each
    // face, as Lift_mat(i,j,k,f) of Fortran setup_elem_operator (used by the GPU kernels).
    // The entries of Lift differ from the 1D factors above by 1 ULP at some nodes.
    {
        auto LiftM = LiftM_.HostView<2>(nh2 * nv, 6);
        const std::size_t is = 4 * nfph;
        for (std::size_t k = 0; k < nv; ++k)
            for (std::size_t j = 0; j < nh; ++j)
                for (std::size_t i = 0; i < nh; ++i) {
                    const std::size_t n = i + nh * j + nh2 * k;
                    LiftM(n, 0) = Lift(n, i + k * nh);
                    LiftM(n, 1) = Lift(n, nfph + j + k * nh);
                    LiftM(n, 2) = Lift(n, 2 * nfph + i + k * nh);
                    LiftM(n, 3) = Lift(n, 3 * nfph + j + k * nh);
                    LiftM(n, 4) = Lift(n, is + i + j * nh);
                    LiftM(n, 5) = Lift(n, is + nh2 + i + j * nh);
                }
    }

    // Fortran: IntrpMat_VPOrdM1 = Generate_ModalTruncationMat(PolyOrder_h, PolyOrder_v - 1)
    const std::size_t np = static_cast<std::size_t>(elem.Np());
    utility::DualArray<Real> full(np * np);
    auto F = full.HostView<2>(np, np);
    elem.GenModalTruncationMat(elem.PolyOrder_h(), elem.PolyOrder_v() - 1, F);
    for (std::size_t l = 0; l < nv; ++l) {
        for (std::size_t k = 0; k < nv; ++k) VFilter(k, l) = F(k * nh2, l * nh2);
    }

    Dh_.UpdateDevice();
    Dv_.UpdateDevice();
    LiftH_.UpdateDevice();
    LiftV_.UpdateDevice();
    VFilter_.UpdateDevice();
    LiftM_.UpdateDevice();
}

TensorProd3DOp<std::size_t, std::size_t, utility::DeviceSpace> ElementOperationTensorProd3D::DeviceOp() const
{
    return {nh_,
            nv_,
            Dh_.DeviceView<2>(nh_, nh_),
            Dv_.DeviceView<2>(nv_, nv_),
            LiftH_.DeviceView<2>(nh_, 2),
            LiftV_.DeviceView<2>(nv_, 2),
            VFilter_.DeviceView<2>(nv_, nv_),
            LiftM_.DeviceView<2>(nh_ * nh_ * nv_, 6)};
}

TensorProd3DOp<std::size_t, std::size_t, utility::HostSpace> ElementOperationTensorProd3D::HostOp() const
{
    return {nh_,
            nv_,
            Dh_.HostView<2>(nh_, nh_),
            Dv_.HostView<2>(nv_, nv_),
            LiftH_.HostView<2>(nh_, 2),
            LiftV_.HostView<2>(nv_, 2),
            VFilter_.HostView<2>(nv_, nv_),
            LiftM_.HostView<2>(nh_ * nh_ * nv_, 6)};
}

// ---------------------------------------------------------------------------
// ElementOperationGeneral
// ---------------------------------------------------------------------------

ElementOperationGeneral::ElementOperationGeneral(const ElementBase3D& elem)
    : nh_(static_cast<std::size_t>(elem.Nnode_h1D())),
      nv_(static_cast<std::size_t>(elem.Nnode_v())),
      Dx_(elem.Dx1(), std::nullopt, common::StorageFormat::ELL),
      Dy_(elem.Dx2(), std::nullopt, common::StorageFormat::ELL),
      Dz_(elem.Dx3(), std::nullopt, common::StorageFormat::ELL),
      Lift_(elem.Lift(), std::nullopt, common::StorageFormat::ELL),
      VFilter_(static_cast<std::size_t>(elem.Np()) * static_cast<std::size_t>(elem.Np()))
{
    const std::size_t np = static_cast<std::size_t>(elem.Np());
    elem.GenModalTruncationMat(elem.PolyOrder_h(), elem.PolyOrder_v() - 1, VFilter_.HostView<2>(np, np));
    VFilter_.UpdateDevice();
}

General3DOp<utility::DeviceSpace> ElementOperationGeneral::DeviceOp() const
{
    const std::size_t np = nh_ * nh_ * nv_;
    return {nh_, nv_, Dx_.EllDeviceView(), Dy_.EllDeviceView(), Dz_.EllDeviceView(), Lift_.EllDeviceView(),
            VFilter_.DeviceView<2>(np, np)};
}

General3DOp<utility::HostSpace> ElementOperationGeneral::HostOp() const
{
    const std::size_t np = nh_ * nh_ * nv_;
    return {nh_, nv_, Dx_.EllHostView(), Dy_.EllHostView(), Dz_.EllHostView(), Lift_.EllHostView(),
            VFilter_.HostView<2>(np, np)};
}

// ---------------------------------------------------------------------------
// ModalFilter3DTensorProd
// ---------------------------------------------------------------------------

ModalFilter3DTensorProd::ModalFilter3DTensorProd(const ElementBase3D& elem, const ModalFilterParams& params_h,
                                                 const ModalFilterParams& params_v, bool tend_flag)
    : nh_(static_cast<std::size_t>(elem.Nnode_h1D())),
      nv_(static_cast<std::size_t>(elem.Nnode_v())),
      Fh_(nh_ * nh_),
      Fv_(nv_ * nv_)
{
    // The 1D filters of line elements of orders p_h and p_v (as the Fortran version).
    const ModalFilter fh(LineElement(elem.PolyOrder_h(), false), params_h, tend_flag);
    const ModalFilter fv(LineElement(elem.PolyOrder_v(), false), params_v, tend_flag);
    auto copy = [](HostView<const Real, 2> from, HostView<Real, 2> to) {
        for (std::size_t j = 0; j < to.extent(1); ++j)
            for (std::size_t i = 0; i < to.extent(0); ++i) to(i, j) = from(i, j);
    };
    copy(fh.FilterMat(), Fh_.HostView<2>(nh_, nh_));
    copy(fv.FilterMat(), Fv_.HostView<2>(nv_, nv_));
    Fh_.UpdateDevice();
    Fv_.UpdateDevice();
}

ModalFilter3DTensorProdOp<std::size_t, std::size_t, utility::DeviceSpace> ModalFilter3DTensorProd::DeviceOp() const
{
    return {nh_, nv_, Fh_.DeviceView<2>(nh_, nh_), Fv_.DeviceView<2>(nv_, nv_)};
}

ModalFilter3DTensorProdOp<std::size_t, std::size_t, utility::HostSpace> ModalFilter3DTensorProd::HostOp() const
{
    return {nh_, nv_, Fh_.HostView<2>(nh_, nh_), Fv_.HostView<2>(nv_, nv_)};
}

// ---------------------------------------------------------------------------
// ModalFilter3DGeneral
// ---------------------------------------------------------------------------

ModalFilter3DGeneral::ModalFilter3DGeneral(const ElementBase3D& elem, const ModalFilterParams& params_h,
                                           const ModalFilterParams& params_v, bool tend_flag)
    : nh_(static_cast<std::size_t>(elem.Nnode_h1D())),
      nv_(static_cast<std::size_t>(elem.Nnode_v())),
      filter_(elem, params_h, params_v, tend_flag)
{
}

ModalFilter3DGeneralOp<utility::DeviceSpace> ModalFilter3DGeneral::DeviceOp() const
{
    return {nh_, nv_, filter_.FilterMatDevice()};
}

ModalFilter3DGeneralOp<utility::HostSpace> ModalFilter3DGeneral::HostOp() const
{
    return {nh_, nv_, filter_.FilterMat()};
}

}  // namespace element
}  // namespace FElib
