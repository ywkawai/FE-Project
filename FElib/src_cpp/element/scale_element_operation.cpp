/*
 * @par Description
 * Elementwise operations on 3D elements. See scale_element_operation.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "scale_element_operation.hpp"

#include <stdexcept>
#include <string>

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
      VFilter_(nv_ * nv_)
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
}

TensorProd3DOp<std::size_t, std::size_t, utility::DeviceSpace> ElementOperationTensorProd3D::DeviceOp() const
{
    return {nh_,
            nv_,
            Dh_.DeviceView<2>(nh_, nh_),
            Dv_.DeviceView<2>(nv_, nv_),
            LiftH_.DeviceView<2>(nh_, 2),
            LiftV_.DeviceView<2>(nv_, 2),
            VFilter_.DeviceView<2>(nv_, nv_)};
}

TensorProd3DOp<std::size_t, std::size_t, utility::HostSpace> ElementOperationTensorProd3D::HostOp() const
{
    return {nh_,
            nv_,
            Dh_.HostView<2>(nh_, nh_),
            Dv_.HostView<2>(nv_, nv_),
            LiftH_.HostView<2>(nh_, 2),
            LiftV_.HostView<2>(nv_, 2),
            VFilter_.HostView<2>(nv_, nv_)};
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

}  // namespace element
}  // namespace FElib
