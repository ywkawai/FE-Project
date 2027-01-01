#include "scale_element_base.hpp"

#include <algorithm>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

#include "scale_element_lgl1d.hpp"
#include "scale_linalgebra.hpp"

namespace FElib {
namespace element {

using common::linalgebra::Gemm;
using common::linalgebra::Op;

namespace {

//! @throws std::invalid_argument unless the shape of A is (n0, n1).
void CheckShape(HostView<const Real, 2> A, std::size_t n0, std::size_t n1, const char* name, const char* who)
{
    if (A.extent(0) != n0 || A.extent(1) != n1) {
        throw std::invalid_argument(std::string(who) + ": " + name + " must have the shape (" + std::to_string(n0) +
                                    ", " + std::to_string(n1) + ")");
    }
}

}  // namespace

void ElementBase::AllocateBase(bool lumped_mat_flag)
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
    d.Nfaces = Nfaces_;
    d.NfpTot = nfpTot();
    d.Nv = Nv_;
    d.V = V_.DeviceView<2>(np(), np());
    d.invV = invV_.DeviceView<2>(np(), np());
    d.M = M_.DeviceView<2>(np(), np());
    d.invM = invM_.DeviceView<2>(np(), np());
    d.Lift = Lift_.DeviceView<2>(np(), nfpTot());
    d.IntWeightLgl = IntWeightLgl_.DeviceView<1>(np());
}

void ElementBase::SetMassMat()
{
    const auto M = M_.HostView<2>(np(), np()), invM = invM_.HostView<2>(np(), np());
    if (!IsLumpedMatrix()) {
        ConstructMassMat(V(), M, invM);
        return;
    }
    const auto w = IntWeightLgl();
    for (int l = 0; l < Np_; ++l) {  // the other entries are zero since the allocation
        M(l, l) = w(l);
        invM(l, l) = 1.0 / w(l);
    }
}

ElementBaseData<utility::DeviceSpace> ElementBase::DeviceData() const
{
    ElementBaseData<utility::DeviceSpace> d;
    FillDeviceData(d);
    return d;
}

void ElementBase1D::AllocateBase1D(bool lumped_mat_flag)
{
    AllocateBase(lumped_mat_flag);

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
    d.PolyOrder = PolyOrder_;
    d.Nfp = nfp();
    d.Fmask = Fmask_.DeviceView<2>(nfp(), nfaces());
    d.x1 = x1_.DeviceView<1>(np());
    d.Dx1 = Dx1_.DeviceView<2>(np(), np());
    d.Sx1 = Sx1_.DeviceView<2>(np(), np());
    return d;
}

void ElementBase2D::AllocateBase2D(bool lumped_mat_flag)
{
    AllocateBase(lumped_mat_flag);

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
    d.PolyOrder = PolyOrder_;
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
    CheckShape(out, np(), elem_in.np(), "out", who);

    // InvV_in(p_out, :) = elem_in.invV(p_in, :) for the common modes, 0 otherwise.
    std::vector<Real> buf(np() * elem_in.np(), 0.0);
    const HostView<Real, 2> InvV_in(buf.data(), np(), elem_in.np());
    const auto invV_in = elem_in.InvV();
    for (int p2 = 0; p2 <= pmax; ++p2) {
        for (int p1 = 0; p1 <= pmax; ++p1) {
            const int p_out = p1 + p2 * (PolyOrder_ + 1);
            const int p_in = p1 + p2 * (elem_in.PolyOrder_ + 1);
            for (int n = 0; n < elem_in.Np_; ++n) InvV_in(p_out, n) = invV_in(p_in, n);
        }
    }
    common::linalgebra::MatMul(V(), InvV_in, out);
}

void ElementBase3D::AllocateBase3D(bool lumped_mat_flag)
{
    AllocateBase(lumped_mat_flag);

    const std::size_t n = np();
    Fmask_h_ = utility::DualArray<int>(nfp_h() * nfaces_h());
    Fmask_v_ = utility::DualArray<int>(nfp_v() * nfaces_v());
    Colmask_ = utility::DualArray<int>(nnode_v() * nfp_v());
    Hslice_ = utility::DualArray<int>(nfp_v() * nnode_v());
    IndexH2Dto3D_ = utility::DualArray<int>(n);
    IndexH2Dto3D_bnd_ = utility::DualArray<int>(nfpTot());
    IndexZ1Dto3D_ = utility::DualArray<int>(n);
    x1_ = utility::DualArray<Real>(n);
    x2_ = utility::DualArray<Real>(n);
    x3_ = utility::DualArray<Real>(n);
    Dx1_ = utility::DualArray<Real>(n * n);
    Dx2_ = utility::DualArray<Real>(n * n);
    Dx3_ = utility::DualArray<Real>(n * n);
    Sx1_ = utility::DualArray<Real>(n * n);
    Sx2_ = utility::DualArray<Real>(n * n);
    Sx3_ = utility::DualArray<Real>(n * n);
}

void ElementBase3D::SyncToDevice3D()
{
    SyncToDeviceBase();
    for (auto* a : {&Fmask_h_, &Fmask_v_, &Colmask_, &Hslice_, &IndexH2Dto3D_, &IndexH2Dto3D_bnd_, &IndexZ1Dto3D_}) {
        a->UpdateDevice();
    }
    for (auto* a : {&x1_, &x2_, &x3_, &Dx1_, &Dx2_, &Dx3_, &Sx1_, &Sx2_, &Sx3_}) a->UpdateDevice();
}

ElementBase3DData<utility::DeviceSpace> ElementBase3D::DeviceData() const
{
    ElementBase3DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.PolyOrder_h = PolyOrder_h_;
    d.Nnode_h1D = nnode_h1D();
    d.Nfaces_h = nfaces_h();
    d.Nfp_h = nfp_h();
    d.PolyOrder_v = PolyOrder_v_;
    d.Nnode_v = nnode_v();
    d.Nfaces_v = nfaces_v();
    d.Nfp_v = nfp_v();
    d.Fmask_h = Fmask_h_.DeviceView<2>(nfp_h(), nfaces_h());
    d.Fmask_v = Fmask_v_.DeviceView<2>(nfp_v(), nfaces_v());
    d.Colmask = Colmask_.DeviceView<2>(nnode_v(), nfp_v());
    d.Hslice = Hslice_.DeviceView<2>(nfp_v(), nnode_v());
    d.IndexH2Dto3D = IndexH2Dto3D_.DeviceView<1>(np());
    d.IndexH2Dto3D_bnd = IndexH2Dto3D_bnd_.DeviceView<1>(nfpTot());
    d.IndexZ1Dto3D = IndexZ1Dto3D_.DeviceView<1>(np());
    d.x1 = x1_.DeviceView<1>(np());
    d.x2 = x2_.DeviceView<1>(np());
    d.x3 = x3_.DeviceView<1>(np());
    d.Dx1 = Dx1_.DeviceView<2>(np(), np());
    d.Dx2 = Dx2_.DeviceView<2>(np(), np());
    d.Dx3 = Dx3_.DeviceView<2>(np(), np());
    d.Sx1 = Sx1_.DeviceView<2>(np(), np());
    d.Sx2 = Sx2_.DeviceView<2>(np(), np());
    d.Sx3 = Sx3_.DeviceView<2>(np(), np());
    return d;
}

void ElementBase3D::GenFaceIntWeight(HostView<Real, 2> out) const
{
    CheckShape(out, Nfaces_, nfpTot(), "out", "ElementBase3D::GenFaceIntWeight");
    const detail::Lgl1D lgl_h(PolyOrder_h_), lgl_v(PolyOrder_v_);
    const auto intWeight_h = lgl_h.Weights(), intWeight_v = lgl_v.Weights();

    std::fill_n(out.data(), out.size(), 0.0);
    for (int f = 0; f < Nfaces_h_; ++f) {
        const int is = f * Nfp_h_;
        for (int k = 0; k < Nnode_v_; ++k) {
            for (int i = 0; i < Nnode_h1D_; ++i) out(f, is + i + k * Nnode_h1D_) = intWeight_h(i) * intWeight_v(k);
        }
    }
    for (int f = 0; f < Nfaces_v_; ++f) {
        const int is = Nfaces_h_ * Nfp_h_ + f * Nfp_v_;
        for (int j = 0; j < Nnode_h1D_; ++j) {
            for (int i = 0; i < Nnode_h1D_; ++i) {
                out(Nfaces_h_ + f, is + i + j * Nnode_h1D_) = intWeight_h(i) * intWeight_h(j);
            }
        }
    }
}

void ElementBase3D::GenL2ProjMat(const ElementBase3D& elem_in, HostView<Real, 2> out) const
{
    if (PolyOrder_h_ > elem_in.PolyOrder_h_ || PolyOrder_v_ > elem_in.PolyOrder_v_) {
        throw std::invalid_argument("ElementBase3D::GenL2ProjMat: the orders of this element must be <= elem_in's");
    }
    GenNodalTransferMat(elem_in, PolyOrder_h_, PolyOrder_v_, out, "ElementBase3D::GenL2ProjMat");
}

void ElementBase3D::GenInterpMat(const ElementBase3D& elem_in, HostView<Real, 2> out) const
{
    if (PolyOrder_h_ < elem_in.PolyOrder_h_ || PolyOrder_v_ < elem_in.PolyOrder_v_) {
        throw std::invalid_argument("ElementBase3D::GenInterpMat: the orders of this element must be >= elem_in's");
    }
    GenNodalTransferMat(elem_in, elem_in.PolyOrder_h_, elem_in.PolyOrder_v_, out, "ElementBase3D::GenInterpMat");
}

void ElementBase3D::GenModalTruncationMat(int poly_order_h_tr, int poly_order_v_tr, HostView<Real, 2> out) const
{
    if (poly_order_h_tr < 0 || poly_order_h_tr > PolyOrder_h_ || poly_order_v_tr < 0 ||
        poly_order_v_tr > PolyOrder_v_) {
        throw std::invalid_argument(
            "ElementBase3D::GenModalTruncationMat: the orders must be in [0, PolyOrder_h()] and [0, PolyOrder_v()]");
    }
    GenNodalTransferMat(*this, poly_order_h_tr, poly_order_v_tr, out, "ElementBase3D::GenModalTruncationMat");
}

void ElementBase3D::GenNodalTransferMat(const ElementBase3D& elem_in, int pmax_h, int pmax_v, HostView<Real, 2> out,
                                        const char* who) const
{
    CheckShape(out, np(), elem_in.np(), "out", who);

    // InvV_in(p_out, :) = elem_in.invV(p_in, :) for the common modes, 0 otherwise.
    std::vector<Real> buf(np() * elem_in.np(), 0.0);
    const HostView<Real, 2> InvV_in(buf.data(), np(), elem_in.np());
    const auto invV_in = elem_in.InvV();
    const int nh_out = Nnode_h1D_, nh_in = elem_in.Nnode_h1D_;
    for (int p3 = 0; p3 <= pmax_v; ++p3) {
        for (int p2 = 0; p2 <= pmax_h; ++p2) {
            for (int p1 = 0; p1 <= pmax_h; ++p1) {
                const int p_out = p1 + p2 * nh_out + p3 * nh_out * nh_out;
                const int p_in = p1 + p2 * nh_in + p3 * nh_in * nh_in;
                for (int n = 0; n < elem_in.Np_; ++n) InvV_in(p_out, n) = invV_in(p_in, n);
            }
        }
    }
    common::linalgebra::MatMul(V(), InvV_in, out);
}

void ConstructMassMat(HostView<const Real, 2> V, HostView<Real, 2> mass_mat, HostView<Real, 2> inv_mass_mat)
{
    const char* who = "ConstructMassMat";
    const std::size_t n = V.extent(0);
    CheckShape(V, n, n, "V", who);
    CheckShape(mass_mat, n, n, "mass_mat", who);
    CheckShape(inv_mass_mat, n, n, "inv_mass_mat", who);

    // invMassMat = V * V^T
    Gemm(Op::N, Op::T, 1.0, V, V, 0.0, inv_mass_mat);
    common::linalgebra::Inv(inv_mass_mat, mass_mat);
}

void ConstructStiffMat(HostView<const Real, 2> mass_mat, HostView<const Real, 2> inv_mass_mat,
                       HostView<const Real, 2> d_mat, HostView<Real, 2> stiff_mat)
{
    const char* who = "ConstructStiffMat";
    const std::size_t n = mass_mat.extent(0);
    CheckShape(mass_mat, n, n, "mass_mat", who);
    CheckShape(inv_mass_mat, n, n, "inv_mass_mat", who);
    CheckShape(d_mat, n, n, "d_mat", who);
    CheckShape(stiff_mat, n, n, "stiff_mat", who);

    // MD = MassMat * DMat,  StiffMat = InvMassMat * MD^T
    std::vector<Real> buf(n * n);
    const HostView<Real, 2> MD(buf.data(), n, n);
    Gemm(Op::N, Op::N, 1.0, mass_mat, d_mat, 0.0, MD);
    Gemm(Op::N, Op::T, 1.0, inv_mass_mat, MD, 0.0, stiff_mat);
}

void ConstructFaceMassMat(bool lumped, HostView<const Real, 2> V, const std::vector<Real>& w,
                          HostView<Real, 2> mass_edge)
{
    if (!lumped) {
        std::vector<Real> inv_mass_edge(mass_edge.size());  // not used
        ConstructMassMat(V, mass_edge, HostView<Real, 2>(inv_mass_edge.data(), V.extent(0), V.extent(1)));
        return;
    }
    std::fill_n(mass_edge.data(), mass_edge.size(), 0.0);
    for (std::size_t l = 0; l < w.size(); ++l) mass_edge(l, l) = w[l];
}

void SetFacesOfEMat(HostView<const int, 2> Fmask, HostView<const Real, 2> mass_edge, int is, HostView<Real, 2> Emat)
{
    const std::size_t Nfp = Fmask.extent(0);
    for (std::size_t f = 0; f < Fmask.extent(1); ++f) {
        for (std::size_t l = 0; l < Nfp; ++l) {
            for (std::size_t k = 0; k < Nfp; ++k) Emat(Fmask(k, f), is + f * Nfp + l) = mass_edge(k, l);
        }
    }
}

void ConstructLiftMat(HostView<const Real, 2> inv_mass_mat, HostView<const Real, 2> e_mat,
                      HostView<Real, 2> lift_mat)
{
    const char* who = "ConstructLiftMat";
    const std::size_t n = inv_mass_mat.extent(0);
    CheckShape(inv_mass_mat, n, n, "inv_mass_mat", who);
    CheckShape(e_mat, n, e_mat.extent(1), "e_mat", who);
    CheckShape(lift_mat, n, e_mat.extent(1), "lift_mat", who);
    Gemm(Op::N, Op::N, 1.0, inv_mass_mat, e_mat, 0.0, lift_mat);
}

}  // namespace element
}  // namespace FElib
