#include "scale_element_base.hpp"

#include <stdexcept>
#include <string>
#include <vector>

#include "scale_linalgebra.hpp"

namespace FElib {
namespace element {

namespace {

void CheckSquare(HostView<const Real, 2> A, const char* name, const char* who)
{
    if (A.extent(0) != A.extent(1)) {
        throw std::invalid_argument(std::string(who) + ": " + name + " must be square");
    }
}

}  // namespace

void ElementBase::InitBase(bool lumped_mat_flag)
{
    lumped_mat_flag_ = lumped_mat_flag;

    const std::size_t n = np();
    M_ = utility::DualArray<Real>(n * n);
    invM_ = utility::DualArray<Real>(n * n);
    V_ = utility::DualArray<Real>(n * n);
    invV_ = utility::DualArray<Real>(n * n);
    Lift_ = utility::DualArray<Real>(n * nfpTot());
    IntWeightLgl_ = utility::DualArray<Real>(n);
}

void ElementBase::SyncToDeviceBase()
{
    M_.UpdateDevice();
    invM_.UpdateDevice();
    V_.UpdateDevice();
    invV_.UpdateDevice();
    Lift_.UpdateDevice();
    IntWeightLgl_.UpdateDevice();
}

void ElementBase::FillDeviceData(ElementBaseData<utility::DeviceSpace>& d) const
{
    d.Np = np();
    d.Nfaces = static_cast<std::size_t>(Nfaces_);
    d.NfpTot = nfpTot();
    d.Nv = static_cast<std::size_t>(Nv_);
    d.V = V_.DeviceView<2>(np(), np());
    d.invV = invV_.DeviceView<2>(np(), np());
    d.M = M_.DeviceView<2>(np(), np());
    d.invM = invM_.DeviceView<2>(np(), np());
    d.Lift = Lift_.DeviceView<2>(np(), nfpTot());
    d.IntWeightLgl = IntWeightLgl_.DeviceView<1>(np());
}

ElementBaseData<utility::DeviceSpace> ElementBase::DeviceData() const
{
    ElementBaseData<utility::DeviceSpace> d;
    FillDeviceData(d);
    return d;
}

void ElementBase1D::InitBase1D(bool lumped_mat_flag)
{
    InitBase(lumped_mat_flag);

    const std::size_t n = np();
    x1_ = utility::DualArray<Real>(n);
    Fmask_ = utility::DualArray<int>(nfp() * nfaces());
    Dx1_ = utility::DualArray<Real>(n * n);
    Sx1_ = utility::DualArray<Real>(n * n);
}

void ElementBase1D::SyncToDevice1D()
{
    SyncToDeviceBase();
    x1_.UpdateDevice();
    Fmask_.UpdateDevice();
    Dx1_.UpdateDevice();
    Sx1_.UpdateDevice();
}

ElementBase1DData<utility::DeviceSpace> ElementBase1D::DeviceData() const
{
    ElementBase1DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.PolyOrder = static_cast<std::size_t>(PolyOrder_);
    d.Nfp = nfp();
    d.Fmask = Fmask_.DeviceView<2>(nfp(), nfaces());
    d.x1 = x1_.DeviceView<1>(np());
    d.Dx1 = Dx1_.DeviceView<2>(np(), np());
    d.Sx1 = Sx1_.DeviceView<2>(np(), np());
    return d;
}

void ElementBase2D::InitBase2D(bool lumped_mat_flag)
{
    InitBase(lumped_mat_flag);

    const std::size_t n = np();
    Fmask_ = utility::DualArray<int>(nfp() * nfaces());
    x1_ = utility::DualArray<Real>(n);
    x2_ = utility::DualArray<Real>(n);
    Dx1_ = utility::DualArray<Real>(n * n);
    Dx2_ = utility::DualArray<Real>(n * n);
    Sx1_ = utility::DualArray<Real>(n * n);
    Sx2_ = utility::DualArray<Real>(n * n);
}

void ElementBase2D::SyncToDevice2D()
{
    SyncToDeviceBase();
    Fmask_.UpdateDevice();
    x1_.UpdateDevice();
    x2_.UpdateDevice();
    Dx1_.UpdateDevice();
    Dx2_.UpdateDevice();
    Sx1_.UpdateDevice();
    Sx2_.UpdateDevice();
}

ElementBase2DData<utility::DeviceSpace> ElementBase2D::DeviceData() const
{
    ElementBase2DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.PolyOrder = static_cast<std::size_t>(PolyOrder_);
    d.Nfp = nfp();
    d.Fmask = Fmask_.DeviceView<2>(nfp(), nfaces());
    d.x1 = x1_.DeviceView<1>(np());
    d.x2 = x2_.DeviceView<1>(np());
    d.Dx1 = Dx1_.DeviceView<2>(np(), np());
    d.Dx2 = Dx2_.DeviceView<2>(np(), np());
    d.Sx1 = Sx1_.DeviceView<2>(np(), np());
    d.Sx2 = Sx2_.DeviceView<2>(np(), np());
    return d;
}

void ElementBase2D::GenL2ProjMat(const ElementBase2D& elem_in, HostView<Real, 2> out) const
{
    if (PolyOrder_ > elem_in.PolyOrder_) {
        throw std::invalid_argument("ElementBase2D::GenL2ProjMat: the order of this element must be <= elem_in's");
    }
    GenNodalTransferMat(elem_in, PolyOrder_, out, "ElementBase2D::GenL2ProjMat");
}

void ElementBase2D::GenInterpMat(const ElementBase2D& elem_in, HostView<Real, 2> out) const
{
    if (PolyOrder_ < elem_in.PolyOrder_) {
        throw std::invalid_argument("ElementBase2D::GenInterpMat: the order of this element must be >= elem_in's");
    }
    GenNodalTransferMat(elem_in, elem_in.PolyOrder_, out, "ElementBase2D::GenInterpMat");
}

void ElementBase2D::GenModalTruncationMat(int poly_order_tr, HostView<Real, 2> out) const
{
    if (poly_order_tr < 0 || poly_order_tr > PolyOrder_) {
        throw std::invalid_argument("ElementBase2D::GenModalTruncationMat: poly_order_tr must be in [0, PolyOrder()]");
    }
    GenNodalTransferMat(*this, poly_order_tr, out, "ElementBase2D::GenModalTruncationMat");
}

void ElementBase2D::GenNodalTransferMat(const ElementBase2D& elem_in, int pmax, HostView<Real, 2> out,
                                        const char* who) const
{
    const std::size_t n_out = np();
    const std::size_t n_in = elem_in.np();
    if (out.extent(0) != n_out || out.extent(1) != n_in) {
        throw std::invalid_argument(std::string(who) + ": out must have the shape (Np, elem_in.Np())");
    }

    // InvV_in(p_out, :) = elem_in.invV(p_in, :) for the common modes, 0 otherwise.
    std::vector<Real> buf(n_out * n_in, 0.0);
    HostView<Real, 2> InvV_in(buf.data(), n_out, n_in);
    const auto invV_in = elem_in.InvV();
    const auto pm = static_cast<std::size_t>(pmax);
    const std::size_t nm_out = static_cast<std::size_t>(PolyOrder_) + 1;
    const std::size_t nm_in = static_cast<std::size_t>(elem_in.PolyOrder_) + 1;
    for (std::size_t p2 = 0; p2 <= pm; ++p2) {
        for (std::size_t p1 = 0; p1 <= pm; ++p1) {
            const std::size_t p_out = p1 + p2 * nm_out;
            const std::size_t p_in = p1 + p2 * nm_in;
            for (std::size_t m = 0; m < n_in; ++m) InvV_in(p_out, m) = invV_in(p_in, m);
        }
    }
    common::linalgebra::MatMul(V(), InvV_in, out);
}

void ConstructMassMat(HostView<const Real, 2> V, HostView<Real, 2> mass_mat, HostView<Real, 2> inv_mass_mat)
{
    CheckSquare(V, "V", "ConstructMassMat");
    const std::size_t n = V.extent(0);
    if (mass_mat.extent(0) != n || mass_mat.extent(1) != n) {
        throw std::invalid_argument("ConstructMassMat: mass_mat's shape must match V's shape");
    }
    if (inv_mass_mat.extent(0) != n || inv_mass_mat.extent(1) != n) {
        throw std::invalid_argument("ConstructMassMat: inv_mass_mat's shape must match V's shape");
    }

    // invMassMat = V * V^T
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            Real s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += V(i, k) * V(j, k);
            inv_mass_mat(i, j) = s;
        }
    }

    common::linalgebra::Inv(inv_mass_mat, mass_mat);
}

void ConstructStiffMat(HostView<const Real, 2> mass_mat, HostView<const Real, 2> inv_mass_mat,
                       HostView<const Real, 2> d_mat, HostView<Real, 2> stiff_mat)
{
    CheckSquare(mass_mat, "mass_mat", "ConstructStiffMat");
    const std::size_t n = mass_mat.extent(0);
    if (inv_mass_mat.extent(0) != n || inv_mass_mat.extent(1) != n) {
        throw std::invalid_argument("ConstructStiffMat: inv_mass_mat's shape must match mass_mat's shape");
    }
    if (d_mat.extent(0) != n || d_mat.extent(1) != n) {
        throw std::invalid_argument("ConstructStiffMat: d_mat's shape must match mass_mat's shape");
    }
    if (stiff_mat.extent(0) != n || stiff_mat.extent(1) != n) {
        throw std::invalid_argument("ConstructStiffMat: stiff_mat's shape must match mass_mat's shape");
    }

    // tmp1 = MassMat * DMat
    std::vector<Real> tmp1_buf(n * n);
    HostView<Real, 2> tmp1(tmp1_buf.data(), n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            Real s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += mass_mat(i, k) * d_mat(k, j);
            tmp1(i, j) = s;
        }
    }

    // StiffMat = InvMassMat * tmp1^T
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            Real s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += inv_mass_mat(i, k) * tmp1(j, k);
            stiff_mat(i, j) = s;
        }
    }
}

void ConstructLiftMat(HostView<const Real, 2> inv_mass_mat, HostView<const Real, 2> e_mat,
                      HostView<Real, 2> lift_mat)
{
    CheckSquare(inv_mass_mat, "inv_mass_mat", "ConstructLiftMat");
    const std::size_t n = inv_mass_mat.extent(0);
    const std::size_t nfp_tot = e_mat.extent(1);
    if (e_mat.extent(0) != n) {
        throw std::invalid_argument("ConstructLiftMat: e_mat's row count must match inv_mass_mat's size");
    }
    if (lift_mat.extent(0) != n || lift_mat.extent(1) != nfp_tot) {
        throw std::invalid_argument("ConstructLiftMat: lift_mat's shape must match (inv_mass_mat rows, e_mat cols)");
    }

    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < nfp_tot; ++j) {
            Real s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += inv_mass_mat(i, k) * e_mat(k, j);
            lift_mat(i, j) = s;
        }
    }
}

}  // namespace element
}  // namespace FElib
