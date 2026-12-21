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
    const std::size_t n = np();
    const std::size_t nf = nfp();
    const Lgl1D basis(PolyOrder_);
    const auto pts = basis.Pts();
    const auto P = basis.P();
    const auto DLagr = basis.DLagr();
    const auto w1D = basis.Weights();

    auto node = [nf](std::size_t i, std::size_t j) { return static_cast<int>(i + j * nf); };

    // Face masks
    const auto fmask = Fmask_.HostView<2>(nf, nfaces());
    for (std::size_t k = 0; k < nf; ++k) {
        fmask(k, 0) = node(k, 0);
        fmask(k, 1) = node(nf - 1, k);
        fmask(k, 2) = node(k, nf - 1);
        fmask(k, 3) = node(0, k);
    }

    // Coordinates, Vandermonde and differential matrices
    const auto x1 = x1_.HostView<1>(n);
    const auto x2 = x2_.HostView<1>(n);
    const auto V = V_.HostView<2>(n, n);
    const auto Dx1 = Dx1_.HostView<2>(n, n);  // zero-filled
    const auto Dx2 = Dx2_.HostView<2>(n, n);
    for (std::size_t j = 0; j < nf; ++j) {
        for (std::size_t i = 0; i < nf; ++i) {
            const std::size_t nn = i + j * nf;
            x1(nn) = pts(i);
            x2(nn) = pts(j);
            for (std::size_t p2 = 0; p2 < nf; ++p2) {
                for (std::size_t p1 = 0; p1 < nf; ++p1) {
                    const std::size_t l = p1 + p2 * nf;
                    V(nn, l) = (P(i, p1) * P(j, p2)) *
                               std::sqrt((static_cast<Real>(p1) + 0.5) * (static_cast<Real>(p2) + 0.5));
                    if (p2 == j) Dx1(nn, l) = DLagr(p1, i);
                    if (p1 == i) Dx2(nn, l) = DLagr(p2, j);
                }
            }
        }
    }
    common::linalgebra::Inv(V, invV_.HostView<2>(n, n));

    // Integration weights
    const auto w = IntWeightLgl_.HostView<1>(n);
    for (std::size_t j = 0; j < nf; ++j) {
        for (std::size_t i = 0; i < nf; ++i) w(i + j * nf) = w1D(i) * w1D(j);
    }

    // Mass matrix
    const auto M = M_.HostView<2>(n, n);
    const auto invM = invM_.HostView<2>(n, n);
    if (IsLumpedMatrix()) {
        for (std::size_t l = 0; l < n; ++l) {
            M(l, l) = w(l);
            invM(l, l) = 1.0 / w(l);
        }
    } else {
        ConstructMassMat(V, M, invM);
    }

    // Stiffness matrices
    ConstructStiffMat(M, invM, Dx1, Sx1_.HostView<2>(n, n));
    ConstructStiffMat(M, invM, Dx2, Sx2_.HostView<2>(n, n));

    // Lift matrix: the mass matrix of a face (an edge; the same for every face)
    std::vector<Real> mass_edge_buf(nf * nf, 0.0);
    HostView<Real, 2> mass_edge(mass_edge_buf.data(), nf, nf);
    if (IsLumpedMatrix()) {
        for (std::size_t l = 0; l < nf; ++l) mass_edge(l, l) = w1D(l);
    } else {
        std::vector<Real> inv_buf(nf * nf);
        ConstructMassMat(basis.V(), mass_edge, HostView<Real, 2>(inv_buf.data(), nf, nf));
    }

    std::vector<Real> Emat_buf(n * nfpTot(), 0.0);
    HostView<Real, 2> Emat(Emat_buf.data(), n, nfpTot());
    for (std::size_t f = 0; f < nfaces(); ++f) {
        for (std::size_t m = 0; m < nf; ++m) {
            for (std::size_t k = 0; k < nf; ++k) {
                Emat(static_cast<std::size_t>(fmask(k, f)), f * nf + m) = mass_edge(k, m);
            }
        }
    }
    ConstructLiftMat(invM, Emat, Lift_.HostView<2>(n, nfpTot()));
}

QuadrilateralElement::IntrpResult QuadrilateralElement::GenIntGaussLegendreIntrpMat(int interp_poly_order) const
{
    using common::polynomial::GenGaussLegendrePt;
    using common::polynomial::GenGaussLegendrePtIntWeight;
    using common::polynomial::GenLegendrePoly;

    const std::vector<Real> r = GenGaussLegendrePt(interp_poly_order);
    const std::vector<Real> rw = GenGaussLegendrePtIntWeight(interp_poly_order);
    const auto ni = static_cast<std::size_t>(interp_poly_order);
    const std::size_t nf = nfp();
    const std::size_t n = np();

    // P_int(p1_, p1) = Legendre polynomial of degree p1 at r[p1_].
    const std::vector<Real> P_int_buf = GenLegendrePoly(PolyOrder_, HostView<const Real, 1>(r.data(), ni));
    HostView<const Real, 2> P_int(P_int_buf.data(), ni, nf);

    IntrpResult result;
    const std::size_t nn = ni * ni;
    result.weights.resize(nn);
    result.x.resize(nn);
    result.y.resize(nn);
    std::vector<Real> Vint_buf(nn * n);
    HostView<Real, 2> Vint(Vint_buf.data(), nn, n);
    for (std::size_t p2_ = 0; p2_ < ni; ++p2_) {
        for (std::size_t p1_ = 0; p1_ < ni; ++p1_) {
            const std::size_t n_ = p1_ + p2_ * ni;
            result.weights[n_] = rw[p1_] * rw[p2_];
            result.x[n_] = r[p1_];
            result.y[n_] = r[p2_];
            for (std::size_t p2 = 0; p2 < nf; ++p2) {
                for (std::size_t p1 = 0; p1 < nf; ++p1) {
                    Vint(n_, p1 + p2 * nf) = P_int(p1_, p1) * LegendreNormFac(p1) * P_int(p2_, p2) * LegendreNormFac(p2);
                }
            }
        }
    }

    // IntrpMat = Vint * invV
    result.matrix.assign(nn * n, 0.0);
    common::linalgebra::MatMul(Vint, InvV(), HostView<Real, 2>(result.matrix.data(), nn, n));
    return result;
}

}  // namespace element
}  // namespace FElib
