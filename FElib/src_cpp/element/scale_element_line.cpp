#include "scale_element_line.hpp"

#include <algorithm>
#include <cmath>

#include "scale_linalgebra.hpp"
#include "scale_polynomial.hpp"

namespace FElib {
namespace element {

void LineElement::Init(int elem_order, bool lumped_mass_mat_flag)
{
    PolyOrder_ = elem_order;
    Nv_ = 2;
    Np_ = elem_order + 1;
    Nfp_ = 1;
    Nfaces_ = 2;
    NfpTot_ = Nfp_ * Nfaces_;

    InitBase1D(lumped_mass_mat_flag);
    ConstructElement();
    SyncToDevice1D();
}

void LineElement::ConstructElement()
{
    using common::polynomial::GenDLagrangePoly_lglpt;
    using common::polynomial::GenGaussLobattoPt;
    using common::polynomial::GenGaussLobattoPtIntWeight;
    using common::polynomial::GenLegendrePoly;

    const std::size_t n = np();

    const std::vector<Real> lgl_pts = GenGaussLobattoPt(PolyOrder_);
    HostView<const Real, 1> lgl_pts_view(lgl_pts.data(), n);

    // P1D_ori(i, l) = value of the degree-l Legendre polynomial at lgl_pts[i].
    const std::vector<Real> P1D_ori = GenLegendrePoly(PolyOrder_, lgl_pts_view);
    HostView<const Real, 2> P1D_view(P1D_ori.data(), n, n);

    // DLagr1D(k, n) = derivative of the k-th Lagrange basis function at lgl_pts[n].
    // scale_element_line.F90 also computes polynomial_genDLegendrePoly(...) into a
    // local (DP1D_ori) that is never subsequently read -- that dead computation is
    // not reproduced here.
    const std::vector<Real> DLagr1D = GenDLagrangePoly_lglpt(PolyOrder_, lgl_pts_view);
    HostView<const Real, 2> DLagr1D_view(DLagr1D.data(), n, n);

    // Fmask(:, 0) = the single boundary node on the left face (node 0);
    // Fmask(:, 1) = the single boundary node on the right face (node Np-1).
    const auto fmask = Fmask_.HostView<2>(nfp(), nfaces());
    fmask(0, 0) = 0;
    fmask(0, 1) = static_cast<int>(n) - 1;

    const auto x1 = x1_.HostView<1>(n);
    const auto V = V_.HostView<2>(n, n);
    const auto Dx1 = Dx1_.HostView<2>(n, n);
    for (std::size_t l = 0; l < n; ++l) {
        for (std::size_t i = 0; i < n; ++i) {
            V(i, l) = P1D_view(i, l) * std::sqrt(static_cast<Real>(l) + 0.5);
            Dx1(i, l) = DLagr1D_view(l, i);
        }
    }
    for (std::size_t i = 0; i < n; ++i) x1(i) = lgl_pts[i];
    common::linalgebra::Inv(V, invV_.HostView<2>(n, n));

    const auto w = IntWeightLgl_.HostView<1>(n);
    const std::vector<Real> w_lgl = GenGaussLobattoPtIntWeight(PolyOrder_);
    for (std::size_t i = 0; i < n; ++i) w(i) = w_lgl[i];

    const auto M = M_.HostView<2>(n, n);
    const auto invM = invM_.HostView<2>(n, n);
    if (IsLumpedMatrix()) {
        // M_ / invM_ are zero-filled by InitBase.
        for (std::size_t i = 0; i < n; ++i) {
            M(i, i) = w(i);
            invM(i, i) = 1.0 / w(i);
        }
    } else {
        ConstructMassMat(V, M, invM);
    }

    ConstructStiffMat(M, invM, Dx1, Sx1_.HostView<2>(n, n));

    // Emat(Np, NfpTot): for each face f, the Nfp x Nfp identity block
    // (MassEdge) is scattered into rows Fmask(:,f), columns [f*Nfp, (f+1)*Nfp).
    // Since MassEdge is diagonal and Emat starts at zero, only the diagonal
    // entries need to be written (the Fortran source's full MassEdge loop --
    // which also assigns the always-zero off-diagonal entries -- collapses
    // to this without changing the result).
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
            Vint(p1_, p1) = P_int1D_view(p1_, p1) * std::sqrt(static_cast<Real>(p1) + 0.5);
        }
    }

    // IntrpMat = Vint * invV  (column-major, shape (interp_poly_order, Np) as in Fortran)
    result.matrix.assign(n_intrp * n, 0.0);
    HostView<Real, 2> intrp_mat(result.matrix.data(), n_intrp, n);
    const auto inv_v = InvV();
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n_intrp; ++i) {
            Real s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += Vint(i, k) * inv_v(k, j);
            intrp_mat(i, j) = s;
        }
    }

    return result;
}

}  // namespace element
}  // namespace FElib
