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

namespace {

//! Mass matrix of a face from its 2D Vandermonde matrix (or the lumped one from the weights).
void FaceMassMat(bool lumped, HostView<const Real, 2> V2D, const std::vector<Real>& w2D, HostView<Real, 2> mass)
{
    const std::size_t n = V2D.extent(0);
    if (lumped) {
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i) mass(i, j) = (i == j) ? w2D[i] : 0.0;
    } else {
        std::vector<Real> inv_buf(n * n);
        ConstructMassMat(V2D, mass, HostView<Real, 2>(inv_buf.data(), n, n));
    }
}

}  // namespace

void HexahedralElement::ConstructElement()
{
    const std::size_t n = np();
    const std::size_t nh = nnode_h1D();
    const std::size_t nv = nnode_v();
    const Lgl1D lgl_h(PolyOrder_h_);
    const Lgl1D lgl_v(PolyOrder_v_);
    const auto pts_h = lgl_h.Pts();
    const auto pts_v = lgl_v.Pts();
    const auto Ph = lgl_h.P();
    const auto Pv = lgl_v.P();
    const auto DLh = lgl_h.DLagr();
    const auto DLv = lgl_v.DLagr();
    const auto wh = lgl_h.Weights();
    const auto wv = lgl_v.Weights();

    auto node = [nh](std::size_t i, std::size_t j, std::size_t k) { return static_cast<int>(i + j * nh + k * nh * nh); };
    // Node index on an edge of the 2D (horizontal) element (QuadrilateralElement's Fmask).
    auto quad_fmask = [nh](std::size_t k, std::size_t f) -> int {
        switch (f) {
            case 0: return static_cast<int>(k);
            case 1: return static_cast<int>(nh - 1 + k * nh);
            case 2: return static_cast<int>(k + (nh - 1) * nh);
            default: return static_cast<int>(k * nh);
        }
    };

    // Face masks
    const auto fmask_h = Fmask_h_.HostView<2>(nfp_h(), nfaces_h());
    const auto fmask_v = Fmask_v_.HostView<2>(nfp_v(), nfaces_v());
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t a = 0; a < nh; ++a) {
            const std::size_t fp = a + k * nh;
            fmask_h(fp, 0) = node(a, 0, k);
            fmask_h(fp, 1) = node(nh - 1, a, k);
            fmask_h(fp, 2) = node(a, nh - 1, k);
            fmask_h(fp, 3) = node(0, a, k);
        }
    }
    for (std::size_t j = 0; j < nh; ++j) {
        for (std::size_t i = 0; i < nh; ++i) {
            fmask_v(i + j * nh, 0) = node(i, j, 0);
            fmask_v(i + j * nh, 1) = node(i, j, nv - 1);
        }
    }

    // Colmask, Hslice, IndexH2Dto3D, IndexZ1Dto3D
    const auto colmask = Colmask_.HostView<2>(nv, nfp_v());
    const auto hslice = Hslice_.HostView<2>(nfp_v(), nv);
    const auto h2d = IndexH2Dto3D_.HostView<1>(n);
    const auto z1d = IndexZ1Dto3D_.HostView<1>(n);
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            for (std::size_t i = 0; i < nh; ++i) {
                const std::size_t n2 = i + j * nh;
                const auto nn = static_cast<std::size_t>(node(i, j, k));
                colmask(k, n2) = node(i, j, k);
                hslice(n2, k) = node(i, j, k);
                h2d(nn) = static_cast<int>(n2);
                z1d(nn) = static_cast<int>(k);
            }
        }
    }

    // IndexH2Dto3D_bnd: the horizontal node of each face node. Fortran builds a
    // temporary QuadrilateralElement for its Fmask; the same formula is used directly.
    const auto h2d_bnd = IndexH2Dto3D_bnd_.HostView<1>(nfpTot());
    for (std::size_t f = 0; f < nfaces_h(); ++f)
        for (std::size_t k = 0; k < nv; ++k)
            for (std::size_t a = 0; a < nh; ++a) h2d_bnd(a + k * nh + f * nfp_h()) = quad_fmask(a, f);
    for (std::size_t f = 0; f < nfaces_v(); ++f)
        for (std::size_t j = 0; j < nh; ++j)
            for (std::size_t i = 0; i < nh; ++i)
                h2d_bnd(i + j * nh + f * nfp_v() + nfaces_h() * nfp_h()) = static_cast<int>(i + j * nh);

    // Coordinates, Vandermonde and differential matrices
    const auto x1 = x1_.HostView<1>(n);
    const auto x2 = x2_.HostView<1>(n);
    const auto x3 = x3_.HostView<1>(n);
    const auto V = V_.HostView<2>(n, n);
    const auto Dx1 = Dx1_.HostView<2>(n, n);  // zero-filled
    const auto Dx2 = Dx2_.HostView<2>(n, n);
    const auto Dx3 = Dx3_.HostView<2>(n, n);
    for (std::size_t k = 0; k < nv; ++k) {
        for (std::size_t j = 0; j < nh; ++j) {
            for (std::size_t i = 0; i < nh; ++i) {
                const auto nn = static_cast<std::size_t>(node(i, j, k));
                x1(nn) = pts_h(i);
                x2(nn) = pts_h(j);
                x3(nn) = pts_v(k);
                for (std::size_t p3 = 0; p3 < nv; ++p3) {
                    for (std::size_t p2 = 0; p2 < nh; ++p2) {
                        for (std::size_t p1 = 0; p1 < nh; ++p1) {
                            const auto l = static_cast<std::size_t>(node(p1, p2, p3));
                            V(nn, l) = (Ph(i, p1) * Ph(j, p2) * Pv(k, p3)) *
                                       std::sqrt((static_cast<Real>(p1) + 0.5) * (static_cast<Real>(p2) + 0.5) *
                                                 (static_cast<Real>(p3) + 0.5));
                            if (p2 == j && p3 == k) Dx1(nn, l) = DLh(p1, i);
                            if (p1 == i && p3 == k) Dx2(nn, l) = DLh(p2, j);
                            if (p1 == i && p2 == j) Dx3(nn, l) = DLv(p3, k);
                        }
                    }
                }
            }
        }
    }
    common::linalgebra::Inv(V, invV_.HostView<2>(n, n));

    // Integration weights
    const auto w = IntWeightLgl_.HostView<1>(n);
    for (std::size_t k = 0; k < nv; ++k)
        for (std::size_t j = 0; j < nh; ++j)
            for (std::size_t i = 0; i < nh; ++i) w(static_cast<std::size_t>(node(i, j, k))) = wh(i) * wh(j) * wv(k);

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
    ConstructStiffMat(M, invM, Dx3, Sx3_.HostView<2>(n, n));

    // Lift matrix. The face mass matrices are the same for all horizontal
    // faces and for both vertical faces, so each is built once (Fortran
    // rebuilds them for every face).
    const std::size_t nfph = nfp_h();
    const std::size_t nfpv = nfp_v();
    std::vector<Real> V2D_h_buf(nfph * nfph), V2D_v_buf(nfpv * nfpv);
    HostView<Real, 2> V2D_h(V2D_h_buf.data(), nfph, nfph);
    HostView<Real, 2> V2D_v(V2D_v_buf.data(), nfpv, nfpv);
    std::vector<Real> w2D_h(nfph), w2D_v(nfpv);
    for (std::size_t k = 0; k < nv; ++k)
        for (std::size_t i = 0; i < nh; ++i) {
            const std::size_t r = i + k * nh;
            w2D_h[r] = wh(i) * wv(k);
            for (std::size_t p3 = 0; p3 < nv; ++p3)
                for (std::size_t p1 = 0; p1 < nh; ++p1)
                    V2D_h(r, p1 + p3 * nh) = Ph(i, p1) * Pv(k, p3) *
                                             std::sqrt((static_cast<Real>(p1) + 0.5) * (static_cast<Real>(p3) + 0.5));
        }
    for (std::size_t j = 0; j < nh; ++j)
        for (std::size_t i = 0; i < nh; ++i) {
            const std::size_t r = i + j * nh;
            w2D_v[r] = wh(i) * wh(j);
            for (std::size_t p2 = 0; p2 < nh; ++p2)
                for (std::size_t p1 = 0; p1 < nh; ++p1)
                    V2D_v(r, p1 + p2 * nh) = Ph(i, p1) * Ph(j, p2) *
                                             std::sqrt((static_cast<Real>(p1) + 0.5) * (static_cast<Real>(p2) + 0.5));
        }

    std::vector<Real> mass_h_buf(nfph * nfph), mass_v_buf(nfpv * nfpv);
    HostView<Real, 2> mass_h(mass_h_buf.data(), nfph, nfph);
    HostView<Real, 2> mass_v(mass_v_buf.data(), nfpv, nfpv);
    FaceMassMat(IsLumpedMatrix(), V2D_h, w2D_h, mass_h);
    FaceMassMat(IsLumpedMatrix(), V2D_v, w2D_v, mass_v);

    std::vector<Real> Emat_buf(n * nfpTot(), 0.0);
    HostView<Real, 2> Emat(Emat_buf.data(), n, nfpTot());
    for (std::size_t f = 0; f < nfaces_h(); ++f)
        for (std::size_t m = 0; m < nfph; ++m)
            for (std::size_t k = 0; k < nfph; ++k)
                Emat(static_cast<std::size_t>(fmask_h(k, f)), f * nfph + m) = mass_h(k, m);
    for (std::size_t f = 0; f < nfaces_v(); ++f)
        for (std::size_t m = 0; m < nfpv; ++m)
            for (std::size_t k = 0; k < nfpv; ++k)
                Emat(static_cast<std::size_t>(fmask_v(k, f)), nfaces_h() * nfph + f * nfpv + m) = mass_v(k, m);
    ConstructLiftMat(invM, Emat, Lift_.HostView<2>(n, nfpTot()));
}

HexahedralElement::IntrpResult HexahedralElement::GenIntGaussLegendreIntrpMat(int interp_poly_order) const
{
    using common::polynomial::GenGaussLegendrePt;
    using common::polynomial::GenGaussLegendrePtIntWeight;
    using common::polynomial::GenLegendrePoly;

    const std::vector<Real> r = GenGaussLegendrePt(interp_poly_order);
    const std::vector<Real> rw = GenGaussLegendrePtIntWeight(interp_poly_order);
    const auto ni = static_cast<std::size_t>(interp_poly_order);
    const std::size_t nh = nnode_h1D();
    const std::size_t nv = nnode_v();
    const std::size_t n = np();

    HostView<const Real, 1> r_view(r.data(), ni);
    const std::vector<Real> Ph_buf = GenLegendrePoly(PolyOrder_h_, r_view);
    const std::vector<Real> Pv_buf = GenLegendrePoly(PolyOrder_v_, r_view);
    HostView<const Real, 2> Ph(Ph_buf.data(), ni, nh);
    HostView<const Real, 2> Pv(Pv_buf.data(), ni, nv);

    IntrpResult result;
    const std::size_t nn = ni * ni * ni;
    result.weights.resize(nn);
    result.x.resize(nn);
    result.y.resize(nn);
    result.z.resize(nn);
    std::vector<Real> Vint_buf(nn * n);
    HostView<Real, 2> Vint(Vint_buf.data(), nn, n);
    for (std::size_t p3_ = 0; p3_ < ni; ++p3_)
        for (std::size_t p2_ = 0; p2_ < ni; ++p2_)
            for (std::size_t p1_ = 0; p1_ < ni; ++p1_) {
                const std::size_t n_ = p1_ + p2_ * ni + p3_ * ni * ni;
                result.weights[n_] = rw[p1_] * rw[p2_] * rw[p3_];
                result.x[n_] = r[p1_];
                result.y[n_] = r[p2_];
                result.z[n_] = r[p3_];
                for (std::size_t p3 = 0; p3 < nv; ++p3)
                    for (std::size_t p2 = 0; p2 < nh; ++p2)
                        for (std::size_t p1 = 0; p1 < nh; ++p1)
                            Vint(n_, p1 + p2 * nh + p3 * nh * nh) = Ph(p1_, p1) * LegendreNormFac(p1) *
                                                                    Ph(p2_, p2) * LegendreNormFac(p2) *
                                                                    Pv(p3_, p3) * LegendreNormFac(p3);
            }

    // IntrpMat = Vint * invV
    result.matrix.assign(nn * n, 0.0);
    common::linalgebra::MatMul(Vint, InvV(), HostView<Real, 2>(result.matrix.data(), nn, n));
    return result;
}

}  // namespace element
}  // namespace FElib
