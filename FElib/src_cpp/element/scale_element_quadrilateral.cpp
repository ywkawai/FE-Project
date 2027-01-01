#include "scale_element_quadrilateral.hpp"

#include <stdexcept>

#include "scale_element_lgl1d.hpp"
#include "scale_linalgebra.hpp"
#include "scale_polynomial.hpp"

namespace FElib {
namespace element {

using detail::LegendreNormFac;
using detail::Lgl1D;

QuadrilateralElement::QuadrilateralElement(int elem_order, bool lumped_mass_mat_flag)
{
    if (elem_order < 1) {
        throw std::invalid_argument("QuadrilateralElement: elem_order must be >= 1");
    }
    PolyOrder_ = elem_order;
    Nv_ = 4;
    Np_ = (elem_order + 1) * (elem_order + 1);
    Nfp_ = elem_order + 1;
    Nfaces_ = 4;
    NfpTot_ = Nfp_ * Nfaces_;

    AllocateBase2D(lumped_mass_mat_flag);
    ConstructElement();
    SyncToDevice2D();
}

void QuadrilateralElement::ConstructElement()
{
    const Lgl1D lgl(PolyOrder_);

    SetFmask();
    SetCoordAndMatrices(lgl);

    //- The mass and stiffness matrices
    SetMassMat();
    ConstructStiffMat(M(), InvM(), Dx1(), Sx1_.HostView<2>(np(), np()));
    ConstructStiffMat(M(), InvM(), Dx2(), Sx2_.HostView<2>(np(), np()));

    SetLiftMat(lgl);
}

void QuadrilateralElement::SetFmask()
{
    const int Nfp = Nfp_;
    const auto node = [=](int i, int j) { return i + j * Nfp; };
    const auto Fmask = Fmask_.HostView<2>(nfp(), nfaces());
    for (int k = 0; k < Nfp; ++k) {
        Fmask(k, 0) = node(k, 0);
        Fmask(k, 1) = node(Nfp - 1, k);
        Fmask(k, 2) = node(k, Nfp - 1);
        Fmask(k, 3) = node(0, k);
    }
}

void QuadrilateralElement::SetCoordAndMatrices(const Lgl1D& lgl)
{
    const auto lglPts1D = lgl.Pts(), intWeight = lgl.Weights();
    const auto P1D_ori = lgl.P(), DLagr1D = lgl.DLagr();
    const auto x1 = x1_.HostView<1>(np()), x2 = x2_.HostView<1>(np());
    const auto w = IntWeightLgl_.HostView<1>(np());
    const auto V = V_.HostView<2>(np(), np());
    const auto Dx1 = Dx1_.HostView<2>(np(), np()), Dx2 = Dx2_.HostView<2>(np(), np());  // zero-filled
    for (int j = 0; j < Nfp_; ++j) {
        for (int i = 0; i < Nfp_; ++i) {
            const int n = i + j * Nfp_;
            x1(n) = lglPts1D(i);
            x2(n) = lglPts1D(j);
            w(n) = intWeight(i) * intWeight(j);
            for (int p2 = 0; p2 < Nfp_; ++p2) {
                for (int p1 = 0; p1 < Nfp_; ++p1) {
                    const int l = p1 + p2 * Nfp_;
                    V(n, l) = (P1D_ori(i, p1) * P1D_ori(j, p2)) * std::sqrt((p1 + 0.5) * (p2 + 0.5));
                    if (p2 == j) Dx1(n, l) = DLagr1D(p1, i);
                    if (p1 == i) Dx2(n, l) = DLagr1D(p2, j);
                }
            }
        }
    }
    common::linalgebra::Inv(V, invV_.HostView<2>(np(), np()));
}

void QuadrilateralElement::SetLiftMat(const Lgl1D& lgl)
{
    const std::vector<Real> intWeight(lgl.Weights().data(), lgl.Weights().data() + Nfp_);
    std::vector<Real> mass_buf(nfp() * nfp());
    const HostView<Real, 2> mass_edge(mass_buf.data(), nfp(), nfp());
    ConstructFaceMassMat(IsLumpedMatrix(), lgl.V(), intWeight, mass_edge);

    std::vector<Real> Emat_buf(np() * nfpTot(), 0.0);
    const HostView<Real, 2> Emat(Emat_buf.data(), np(), nfpTot());
    SetFacesOfEMat(Fmask(), mass_edge, 0, Emat);
    ConstructLiftMat(InvM(), Emat, Lift_.HostView<2>(np(), nfpTot()));
}

QuadrilateralElement::IntrpResult QuadrilateralElement::GenIntGaussLegendreIntrpMat(int interp_poly_order) const
{
    using namespace common::polynomial;

    const int ni = interp_poly_order;
    const std::vector<Real> r_int1D = GenGaussLegendrePt(ni);
    const std::vector<Real> r_int1Dw = GenGaussLegendrePtIntWeight(ni);
    // P_int1D_ori(p1_, p1): the Legendre polynomial of degree p1 at point p1_
    const std::vector<Real> P_buf = GenLegendrePoly(PolyOrder_, HostView<const Real, 1>(r_int1D.data(), ni));
    const HostView<const Real, 2> P_int1D_ori(P_buf.data(), ni, Nfp_);

    IntrpResult result;
    const std::size_t intrp_np = ni * ni;
    result.weights.resize(intrp_np);
    result.x.resize(intrp_np);
    result.y.resize(intrp_np);
    std::vector<Real> Vint_buf(intrp_np * np());
    const HostView<Real, 2> Vint(Vint_buf.data(), intrp_np, np());
    for (int p2_ = 0; p2_ < ni; ++p2_) {
        for (int p1_ = 0; p1_ < ni; ++p1_) {
            const int n_ = p1_ + p2_ * ni;
            result.weights[n_] = r_int1Dw[p1_] * r_int1Dw[p2_];
            result.x[n_] = r_int1D[p1_];
            result.y[n_] = r_int1D[p2_];
            for (int p2 = 0; p2 < Nfp_; ++p2) {
                for (int p1 = 0; p1 < Nfp_; ++p1) {
                    Vint(n_, p1 + p2 * Nfp_) = P_int1D_ori(p1_, p1) * LegendreNormFac(p1) *
                                               P_int1D_ori(p2_, p2) * LegendreNormFac(p2);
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
