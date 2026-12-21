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
    const std::size_t n = np();
    const Lgl1D basis(PolyOrder_);
    const auto pts = basis.Pts();
    const auto DLagr = basis.DLagr();

    // Fmask(:, 0) = the single boundary node on the left face (node 0);
    // Fmask(:, 1) = the single boundary node on the right face (node Np-1).
    const auto fmask = Fmask_.HostView<2>(nfp(), nfaces());
    fmask(0, 0) = 0;
    fmask(0, 1) = static_cast<int>(n) - 1;

    const auto x1 = x1_.HostView<1>(n);
    const auto V = V_.HostView<2>(n, n);
    const auto Dx1 = Dx1_.HostView<2>(n, n);
    const auto V1D = basis.V();
    for (std::size_t l = 0; l < n; ++l) {
        for (std::size_t i = 0; i < n; ++i) {
            V(i, l) = V1D(i, l);
            Dx1(i, l) = DLagr(l, i);
        }
    }
    for (std::size_t i = 0; i < n; ++i) x1(i) = pts(i);
    common::linalgebra::Inv(V, invV_.HostView<2>(n, n));

    const auto w = IntWeightLgl_.HostView<1>(n);
    const auto w_lgl = basis.Weights();
    for (std::size_t i = 0; i < n; ++i) w(i) = w_lgl(i);

    const auto M = M_.HostView<2>(n, n);
    const auto invM = invM_.HostView<2>(n, n);
    if (IsLumpedMatrix()) {
        // M_ / invM_ are zero-filled by AllocateBase.
        for (std::size_t i = 0; i < n; ++i) {
            M(i, i) = w(i);
            invM(i, i) = 1.0 / w(i);
        }
    } else {
        ConstructMassMat(V, M, invM);
    }

    ConstructStiffMat(M, invM, Dx1, Sx1_.HostView<2>(n, n));

    // Emat(Np, NfpTot): for each face f, the Nfp x Nfp identity block
    // (MassEdge; a face of a line is a point) is scattered into rows
    // Fmask(:,f), columns [f*Nfp, (f+1)*Nfp). Only the diagonal entries are
    // nonzero, so only they are written.
    std::vector<Real> Emat_buf(n * nfpTot(), 0.0);
    HostView<Real, 2> Emat(Emat_buf.data(), n, nfpTot());
    for (std::size_t f = 0; f < nfaces(); ++f) {
        for (std::size_t k = 0; k < nfp(); ++k) {
            Emat(static_cast<std::size_t>(fmask(k, f)), f * nfp() + k) = 1.0;
        }
    }
    ConstructLiftMat(invM, Emat, Lift_.HostView<2>(n, nfpTot()));
}

LineElement::IntrpResult LineElement::GenIntGaussLegendreIntrpMat(int interp_poly_order) const
{
    using common::polynomial::GenGaussLegendrePt;
    using common::polynomial::GenGaussLegendrePtIntWeight;
    using common::polynomial::GenLegendrePoly;

    IntrpResult result;
    result.points = GenGaussLegendrePt(interp_poly_order);
    result.weights = GenGaussLegendrePtIntWeight(interp_poly_order);

    const auto n_intrp = static_cast<std::size_t>(interp_poly_order);
    const std::size_t n = np();

    HostView<const Real, 1> pts_view(result.points.data(), n_intrp);
    // P_int1D_ori(p1_, p1) = value of the degree-p1 Legendre polynomial at result.points[p1_].
    const std::vector<Real> P_int1D_ori = GenLegendrePoly(PolyOrder_, pts_view);
    HostView<const Real, 2> P_int1D_view(P_int1D_ori.data(), n_intrp, n);

    std::vector<Real> Vint_buf(n_intrp * n);
    HostView<Real, 2> Vint(Vint_buf.data(), n_intrp, n);
    for (std::size_t p1 = 0; p1 < n; ++p1) {
        for (std::size_t p1_ = 0; p1_ < n_intrp; ++p1_) {
            Vint(p1_, p1) = P_int1D_view(p1_, p1) * LegendreNormFac(p1);
        }
    }

    // IntrpMat = Vint * invV  (column-major, shape (interp_poly_order, Np) as in Fortran)
    result.matrix.assign(n_intrp * n, 0.0);
    common::linalgebra::MatMul(Vint, InvV(), HostView<Real, 2>(result.matrix.data(), n_intrp, n));
    return result;
}

}  // namespace element
}  // namespace FElib
