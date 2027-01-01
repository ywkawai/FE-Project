#include "scale_element_line.hpp"

#include <stdexcept>

#include "scale_element_lgl1d.hpp"
#include "scale_linalgebra.hpp"
#include "scale_polynomial.hpp"

namespace FElib {
namespace element {

using detail::LegendreNormFac;
using detail::Lgl1D;

LineElement::LineElement(int elem_order, bool lumped_mass_mat_flag)
{
    if (elem_order < 1) {
        throw std::invalid_argument("LineElement: elem_order must be >= 1");
    }
    PolyOrder_ = elem_order;
    Nv_ = 2;
    Np_ = elem_order + 1;
    Nfp_ = 1;
    Nfaces_ = 2;
    NfpTot_ = Nfp_ * Nfaces_;

    AllocateBase1D(lumped_mass_mat_flag);
    ConstructElement();
    SyncToDevice1D();
}

void LineElement::ConstructElement()
{
    const Lgl1D lgl(PolyOrder_);
    const auto lglPts1D = lgl.Pts(), intWeight = lgl.Weights();
    const auto V1D = lgl.V(), DLagr1D = lgl.DLagr();

    //- The nodes of the faces: the left and right ends
    const auto Fmask = Fmask_.HostView<2>(nfp(), nfaces());
    Fmask(0, 0) = 0;
    Fmask(0, 1) = Np_ - 1;

    //- The coordinates of the LGL points, the Vandermonde and differential matrices, and the weights
    const auto x1 = x1_.HostView<1>(np()), w = IntWeightLgl_.HostView<1>(np());
    const auto V = V_.HostView<2>(np(), np()), Dx1 = Dx1_.HostView<2>(np(), np());
    for (int n = 0; n < Np_; ++n) {
        x1(n) = lglPts1D(n);
        w(n) = intWeight(n);
        for (int l = 0; l < Np_; ++l) {
            V(n, l) = V1D(n, l);
            Dx1(n, l) = DLagr1D(l, n);
        }
    }
    common::linalgebra::Inv(V, invV_.HostView<2>(np(), np()));

    //- The mass and stiffness matrices
    SetMassMat();
    ConstructStiffMat(M(), InvM(), Dx1, Sx1_.HostView<2>(np(), np()));

    //- The lift matrix (a face is a point: its mass matrix is 1)
    const Real mass_edge = 1.0;
    std::vector<Real> Emat_buf(np() * nfpTot(), 0.0);
    const HostView<Real, 2> Emat(Emat_buf.data(), np(), nfpTot());
    SetFacesOfEMat(Fmask, HostView<const Real, 2>(&mass_edge, 1, 1), 0, Emat);
    ConstructLiftMat(InvM(), Emat, Lift_.HostView<2>(np(), nfpTot()));
}

LineElement::IntrpResult LineElement::GenIntGaussLegendreIntrpMat(int interp_poly_order) const
{
    using namespace common::polynomial;

    const int ni = interp_poly_order;
    IntrpResult result;
    result.points = GenGaussLegendrePt(ni);
    result.weights = GenGaussLegendrePtIntWeight(ni);

    // P_int1D_ori(p1_, p1): the Legendre polynomial of degree p1 at point p1_
    const std::vector<Real> P_buf = GenLegendrePoly(PolyOrder_, HostView<const Real, 1>(result.points.data(), ni));
    const HostView<const Real, 2> P_int1D_ori(P_buf.data(), ni, Np_);

    std::vector<Real> Vint_buf(ni * np());
    const HostView<Real, 2> Vint(Vint_buf.data(), ni, Np_);
    for (int p1 = 0; p1 < Np_; ++p1) {
        for (int p1_ = 0; p1_ < ni; ++p1_) Vint(p1_, p1) = P_int1D_ori(p1_, p1) * LegendreNormFac(p1);
    }

    // IntrpMat = Vint * invV
    result.matrix.assign(ni * np(), 0.0);
    common::linalgebra::MatMul(Vint, InvV(), HostView<Real, 2>(result.matrix.data(), ni, Np_));
    return result;
}

}  // namespace element
}  // namespace FElib
