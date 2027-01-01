#include "scale_element_hexahedral.hpp"

#include <cmath>
#include <stdexcept>

#include "scale_element_lgl1d.hpp"
#include "scale_linalgebra.hpp"
#include "scale_polynomial.hpp"

namespace FElib {
namespace element {

using detail::LegendreNormFac;
using detail::Lgl1D;

HexahedralElement::HexahedralElement(int elem_order_h, int elem_order_v, bool lumped_mass_mat_flag)
{
    if (elem_order_h < 1 || elem_order_v < 1) {
        throw std::invalid_argument("HexahedralElement: elem_order_h and elem_order_v must be >= 1");
    }
    PolyOrder_h_ = elem_order_h;
    PolyOrder_v_ = elem_order_v;
    Nnode_h1D_ = elem_order_h + 1;
    Nnode_v_ = elem_order_v + 1;

    Nv_ = 8;
    Nfaces_h_ = 4;
    Nfaces_v_ = 2;
    Nfaces_ = Nfaces_h_ + Nfaces_v_;

    Nfp_h_ = Nnode_h1D_ * Nnode_v_;
    Nfp_v_ = Nnode_h1D_ * Nnode_h1D_;
    NfpTot_ = Nfp_h_ * Nfaces_h_ + Nfp_v_ * Nfaces_v_;

    Np_ = Nfp_v_ * Nnode_v_;

    AllocateBase3D(lumped_mass_mat_flag);
    ConstructElement();
    SyncToDevice3D();
}

void HexahedralElement::ConstructElement()
{
    const Lgl1D lgl_h(PolyOrder_h_), lgl_v(PolyOrder_v_);

    SetNodeIndices();
    SetCoordAndMatrices(lgl_h, lgl_v);

    //- The mass and stiffness matrices
    SetMassMat();
    ConstructStiffMat(M(), InvM(), Dx1(), Sx1_.HostView<2>(np(), np()));
    ConstructStiffMat(M(), InvM(), Dx2(), Sx2_.HostView<2>(np(), np()));
    ConstructStiffMat(M(), InvM(), Dx3(), Sx3_.HostView<2>(np(), np()));

    SetLiftMat(lgl_h, lgl_v);
}

void HexahedralElement::SetNodeIndices()
{
    const int nh = Nnode_h1D_, nv = Nnode_v_;
    const auto node = [=](int i, int j, int k) { return i + j * nh + k * nh * nh; };

    //- Fmask_h, Fmask_v: the nodes of the faces
    const auto Fmask_h = Fmask_h_.HostView<2>(nfp_h(), nfaces_h());
    const auto Fmask_v = Fmask_v_.HostView<2>(nfp_v(), nfaces_v());
    for (int k = 0; k < nv; ++k) {
        for (int i = 0; i < nh; ++i) {
            const int fp = i + k * nh;
            Fmask_h(fp, 0) = node(i, 0, k);
            Fmask_h(fp, 1) = node(nh - 1, i, k);
            Fmask_h(fp, 2) = node(i, nh - 1, k);
            Fmask_h(fp, 3) = node(0, i, k);
        }
    }
    for (int fp = 0; fp < Nfp_v_; ++fp) {
        Fmask_v(fp, 0) = fp;
        Fmask_v(fp, 1) = fp + (nv - 1) * Nfp_v_;
    }

    //- Colmask, Hslice, IndexH2Dto3D, IndexZ1Dto3D: node n is horizontal node n2 of layer k
    const auto Colmask = Colmask_.HostView<2>(nnode_v(), nfp_v());
    const auto Hslice = Hslice_.HostView<2>(nfp_v(), nnode_v());
    const auto IndexH2Dto3D = IndexH2Dto3D_.HostView<1>(np());
    const auto IndexZ1Dto3D = IndexZ1Dto3D_.HostView<1>(np());
    for (int k = 0; k < nv; ++k) {
        for (int n2 = 0; n2 < Nfp_v_; ++n2) {
            const int n = n2 + k * Nfp_v_;
            Colmask(k, n2) = n;
            Hslice(n2, k) = n;
            IndexH2Dto3D(n) = n2;
            IndexZ1Dto3D(n) = k;
        }
    }

    //- IndexH2Dto3D_bnd: the horizontal node of each face node (Fortran takes it from the Fmask of a
    //  QuadrilateralElement)
    const auto IndexH2Dto3D_bnd = IndexH2Dto3D_bnd_.HostView<1>(nfpTot());
    int fp_tot = 0;
    for (int f = 0; f < Nfaces_h_; ++f) {
        for (int fp = 0; fp < Nfp_h_; ++fp) IndexH2Dto3D_bnd(fp_tot++) = IndexH2Dto3D(Fmask_h(fp, f));
    }
    for (int f = 0; f < Nfaces_v_; ++f) {
        for (int fp = 0; fp < Nfp_v_; ++fp) IndexH2Dto3D_bnd(fp_tot++) = IndexH2Dto3D(Fmask_v(fp, f));
    }
}

void HexahedralElement::SetCoordAndMatrices(const Lgl1D& lgl_h, const Lgl1D& lgl_v)
{
    const int nh = Nnode_h1D_, nv = Nnode_v_;
    const auto lglPts1D_h = lgl_h.Pts(), lglPts1D_v = lgl_v.Pts();
    const auto intWeight_h = lgl_h.Weights(), intWeight_v = lgl_v.Weights();
    const auto P1D_ori_h = lgl_h.P(), P1D_ori_v = lgl_v.P();
    const auto DLagr1D_h = lgl_h.DLagr(), DLagr1D_v = lgl_v.DLagr();

    const auto x1 = x1_.HostView<1>(np()), x2 = x2_.HostView<1>(np()), x3 = x3_.HostView<1>(np());
    const auto w = IntWeightLgl_.HostView<1>(np());
    const auto V = V_.HostView<2>(np(), np());
    const auto Dx1 = Dx1_.HostView<2>(np(), np());  // Dx1, Dx2 and Dx3 are zero-filled
    const auto Dx2 = Dx2_.HostView<2>(np(), np());
    const auto Dx3 = Dx3_.HostView<2>(np(), np());
    for (int k = 0; k < nv; ++k) {
        for (int j = 0; j < nh; ++j) {
            for (int i = 0; i < nh; ++i) {
                const int n = i + j * nh + k * nh * nh;
                x1(n) = lglPts1D_h(i);
                x2(n) = lglPts1D_h(j);
                x3(n) = lglPts1D_v(k);
                w(n) = intWeight_h(i) * intWeight_h(j) * intWeight_v(k);
                for (int p3 = 0; p3 < nv; ++p3) {
                    for (int p2 = 0; p2 < nh; ++p2) {
                        for (int p1 = 0; p1 < nh; ++p1) {
                            const int l = p1 + p2 * nh + p3 * nh * nh;
                            V(n, l) = (P1D_ori_h(i, p1) * P1D_ori_h(j, p2) * P1D_ori_v(k, p3)) *
                                      std::sqrt((p1 + 0.5) * (p2 + 0.5) * (p3 + 0.5));
                            if (p2 == j && p3 == k) Dx1(n, l) = DLagr1D_h(p1, i);
                            if (p1 == i && p3 == k) Dx2(n, l) = DLagr1D_h(p2, j);
                            if (p1 == i && p2 == j) Dx3(n, l) = DLagr1D_v(p3, k);
                        }
                    }
                }
            }
        }
    }
    common::linalgebra::Inv(V, invV_.HostView<2>(np(), np()));
}

namespace {

//! The mass matrix of a face whose nodes are the tensor product of the 1D nodes lgl1 (fastest) and lgl2.
std::vector<Real> TensorProdFaceMassMat(const Lgl1D& lgl1, const Lgl1D& lgl2, bool lumped)
{
    const int n1 = lgl1.Order() + 1, n2 = lgl2.Order() + 1, Nfp = n1 * n2;
    const auto P1 = lgl1.P(), P2 = lgl2.P();
    std::vector<Real> V2D_buf(Nfp * Nfp), w2D(Nfp), mass_edge(Nfp * Nfp);
    const HostView<Real, 2> V2D(V2D_buf.data(), Nfp, Nfp);
    for (int j = 0; j < n2; ++j) {
        for (int i = 0; i < n1; ++i) {
            const int n = i + j * n1;
            w2D[n] = lgl1.Weights()(i) * lgl2.Weights()(j);
            for (int p2 = 0; p2 < n2; ++p2) {
                for (int p1 = 0; p1 < n1; ++p1) {
                    V2D(n, p1 + p2 * n1) = P1(i, p1) * P2(j, p2) * std::sqrt((p1 + 0.5) * (p2 + 0.5));
                }
            }
        }
    }
    ConstructFaceMassMat(lumped, V2D, w2D, HostView<Real, 2>(mass_edge.data(), Nfp, Nfp));
    return mass_edge;
}

}  // namespace

void HexahedralElement::SetLiftMat(const Lgl1D& lgl_h, const Lgl1D& lgl_v)
{
    // The mass matrix is the same for all the lateral faces, and for the bottom and top faces
    const std::vector<Real> mass_edge_h = TensorProdFaceMassMat(lgl_h, lgl_v, IsLumpedMatrix());
    const std::vector<Real> mass_edge_v = TensorProdFaceMassMat(lgl_h, lgl_h, IsLumpedMatrix());

    std::vector<Real> Emat_buf(np() * nfpTot(), 0.0);
    const HostView<Real, 2> Emat(Emat_buf.data(), np(), nfpTot());
    SetFacesOfEMat(Fmask_h(), HostView<const Real, 2>(mass_edge_h.data(), nfp_h(), nfp_h()), 0, Emat);
    SetFacesOfEMat(Fmask_v(), HostView<const Real, 2>(mass_edge_v.data(), nfp_v(), nfp_v()), Nfaces_h_ * Nfp_h_,
                   Emat);
    ConstructLiftMat(InvM(), Emat, Lift_.HostView<2>(np(), nfpTot()));
}

HexahedralElement::IntrpResult HexahedralElement::GenIntGaussLegendreIntrpMat(int interp_poly_order) const
{
    using namespace common::polynomial;

    const int ni = interp_poly_order, nh = Nnode_h1D_, nv = Nnode_v_;
    const std::vector<Real> r_int1D = GenGaussLegendrePt(ni);
    const std::vector<Real> r_int1Dw = GenGaussLegendrePtIntWeight(ni);
    // P_int1D_ori_h(p1_, p1): the Legendre polynomial of degree p1 at point p1_
    const HostView<const Real, 1> r(r_int1D.data(), ni);
    const std::vector<Real> P_h_buf = GenLegendrePoly(PolyOrder_h_, r), P_v_buf = GenLegendrePoly(PolyOrder_v_, r);
    const HostView<const Real, 2> P_int1D_ori_h(P_h_buf.data(), ni, nh), P_int1D_ori_v(P_v_buf.data(), ni, nv);

    IntrpResult result;
    const std::size_t intrp_np = ni * ni * ni;
    result.weights.resize(intrp_np);
    result.x.resize(intrp_np);
    result.y.resize(intrp_np);
    result.z.resize(intrp_np);
    std::vector<Real> Vint_buf(intrp_np * np());
    const HostView<Real, 2> Vint(Vint_buf.data(), intrp_np, np());
    for (int p3_ = 0; p3_ < ni; ++p3_) {
        for (int p2_ = 0; p2_ < ni; ++p2_) {
            for (int p1_ = 0; p1_ < ni; ++p1_) {
                const int n_ = p1_ + p2_ * ni + p3_ * ni * ni;
                result.weights[n_] = r_int1Dw[p1_] * r_int1Dw[p2_] * r_int1Dw[p3_];
                result.x[n_] = r_int1D[p1_];
                result.y[n_] = r_int1D[p2_];
                result.z[n_] = r_int1D[p3_];
                for (int l = 0; l < Np_; ++l) {
                    const int p1 = l % nh, p2 = l / nh % nh, p3 = l / (nh * nh);
                    Vint(n_, l) = P_int1D_ori_h(p1_, p1) * LegendreNormFac(p1) *
                                  P_int1D_ori_h(p2_, p2) * LegendreNormFac(p2) *
                                  P_int1D_ori_v(p3_, p3) * LegendreNormFac(p3);
                }
            }
        }
    }

    // IntrpMat = Vint * invV
    result.matrix.assign(intrp_np * np(), 0.0);
    common::linalgebra::MatMul(Vint, InvV(), HostView<Real, 2>(result.matrix.data(), intrp_np, np()));
    return result;
}

}  // namespace element
}  // namespace FElib
