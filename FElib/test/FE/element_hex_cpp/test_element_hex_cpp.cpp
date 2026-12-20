// Unit test of ElementBase3D / HexahedralElement.
//
// Reference values are derived independently (no narrow Fortran unit test exists):
//  - The hexahedral element is the tensor product of the line elements of
//    orders p_h (x1, x2) and p_v (x3). With node n = i + j*nh + k*nh^2 and
//    K3(A, B, C)(i + j*nh + k*nh^2, p + q*nh + r*nh^2) = A(k, r) B(j, q) C(i, p):
//      Dx1 = K3(Iv, Ih, Dh), Dx2 = K3(Iv, Dh, Ih), Dx3 = K3(Dv, Ih, Ih),
//      M = K3(Mv, Mh, Mh), invM, V, invV likewise, Sx1 = K3(Iv, Ih, Sh), ...
//    and the Lift matrix has a closed form in terms of the 1D Lift matrices
//    (e.g. face 0, x2 = -1, face node (b, r): Lift(n, b + r*nh) = d(i,b) d(k,r) Lift_h(j, 0)).
//  - IndexH2Dto3D_bnd of the lateral faces equals the Fmask of
//    QuadrilateralElement (how the Fortran source builds it).
//  - The index arrays are checked against the node coordinates.
//  - Polynomial exactness, transfer matrices, Gauss-Legendre interpolation,
//    face integration weights, and the device data.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using FElib::element::HexahedralElement;
using FElib::element::LineElement;
using FElib::element::QuadrilateralElement;
using FElib::utility::DualArray;
using FElib::utility::Fence;
using FElib::utility::HostView;
using namespace FElib::test;

namespace {

constexpr double kExactEps = 1.0e-13;
constexpr double kTol = 1.0e-11;

using Mat = HostView<const double, 2>;

double Delta(std::size_t a, std::size_t b) { return a == b ? 1.0 : 0.0; }

//! max |X - K3(A, B, C)| relative to max |K3(A, B, C)| (A: nv x nv, B, C: nh x nh).
double Kron3Diff(Mat X, Mat A, Mat B, Mat C)
{
    const std::size_t nv = A.extent(0), nh = B.extent(0);
    double d = 0.0, s = 0.0;
    for (std::size_t r = 0; r < nv; ++r)
        for (std::size_t q = 0; q < nh; ++q)
            for (std::size_t p = 0; p < nh; ++p)
                for (std::size_t k = 0; k < nv; ++k)
                    for (std::size_t j = 0; j < nh; ++j)
                        for (std::size_t i = 0; i < nh; ++i) {
                            const double ref = A(k, r) * B(j, q) * C(i, p);
                            const double x = X(i + j * nh + k * nh * nh, p + q * nh + r * nh * nh);
                            d = std::max(d, std::abs(x - ref));
                            s = std::max(s, std::abs(ref));
                        }
    return d / std::max(s, 1.0e-300);
}

std::vector<double> Identity(std::size_t n)
{
    std::vector<double> I(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) I[i + i * n] = 1.0;
    return I;
}

std::string Tag(int ph, int pv, bool lumped)
{
    return " (p_h=" + std::to_string(ph) + ", p_v=" + std::to_string(pv) + (lumped ? ", lumped)" : ")");
}

void TestTensorProductOfLines(int ph, int pv, bool lumped)
{
    LineElement lh, lv;
    lh.Init(ph, lumped);
    lv.Init(pv, lumped);
    HexahedralElement hex;
    hex.Init(ph, pv, lumped);
    const std::string tag = Tag(ph, pv, lumped);
    const std::size_t nh = static_cast<std::size_t>(ph) + 1, nv = static_cast<std::size_t>(pv) + 1;
    const std::size_t np = nh * nh * nv;

    Check(hex.Np() == static_cast<int>(np) && hex.Nnode_h1D() == static_cast<int>(nh) &&
              hex.Nnode_v() == static_cast<int>(nv) && hex.Nfaces() == 6 && hex.Nfaces_h() == 4 &&
              hex.Nfaces_v() == 2 && hex.Nfp_h() == static_cast<int>(nh * nv) && hex.Nfp_v() == static_cast<int>(nh * nh) &&
              hex.NfpTot() == static_cast<int>(4 * nh * nv + 2 * nh * nh) && hex.Nv() == 8 && hex.PolyOrder_h() == ph &&
              hex.PolyOrder_v() == pv && hex.IsLumpedMatrix() == lumped,
          "sizes" + tag);

    bool coords = true, weights = true;
    for (std::size_t k = 0; k < nv; ++k)
        for (std::size_t j = 0; j < nh; ++j)
            for (std::size_t i = 0; i < nh; ++i) {
                const std::size_t n = i + j * nh + k * nh * nh;
                coords = coords && hex.x1()(n) == lh.x1()(i) && hex.x2()(n) == lh.x1()(j) && hex.x3()(n) == lv.x1()(k);
                weights = weights && hex.IntWeightLgl()(n) == lh.IntWeightLgl()(i) * lh.IntWeightLgl()(j) * lv.IntWeightLgl()(k);
            }
    Check(coords, "x1, x2, x3 are the tensor product of the line nodes" + tag);
    Check(weights, "IntWeightLgl = w_h(i) w_h(j) w_v(k)" + tag);

    const auto Ih_buf = Identity(nh), Iv_buf = Identity(nv);
    const Mat Ih(Ih_buf.data(), nh, nh), Iv(Iv_buf.data(), nv, nv);
    Check(Kron3Diff(hex.Dx1(), Iv, Ih, lh.Dx1()) < kExactEps, "Dx1 = K3(Iv, Ih, Dh)" + tag);
    Check(Kron3Diff(hex.Dx2(), Iv, lh.Dx1(), Ih) < kExactEps, "Dx2 = K3(Iv, Dh, Ih)" + tag);
    Check(Kron3Diff(hex.Dx3(), lv.Dx1(), Ih, Ih) < kExactEps, "Dx3 = K3(Dv, Ih, Ih)" + tag);
    Check(Kron3Diff(hex.V(), lv.V(), lh.V(), lh.V()) < kExactEps, "V = K3(Vv, Vh, Vh)" + tag);
    Check(Kron3Diff(hex.InvV(), lv.InvV(), lh.InvV(), lh.InvV()) < kTol, "invV = K3(invVv, invVh, invVh)" + tag);
    Check(Kron3Diff(hex.M(), lv.M(), lh.M(), lh.M()) < kTol, "M = K3(Mv, Mh, Mh)" + tag);
    Check(Kron3Diff(hex.InvM(), lv.InvM(), lh.InvM(), lh.InvM()) < kTol, "invM = K3(invMv, invMh, invMh)" + tag);
    Check(Kron3Diff(hex.Sx1(), Iv, Ih, lh.Sx1()) < kTol, "Sx1 = K3(Iv, Ih, Sh)" + tag);
    Check(Kron3Diff(hex.Sx2(), Iv, lh.Sx1(), Ih) < kTol, "Sx2 = K3(Iv, Sh, Ih)" + tag);
    Check(Kron3Diff(hex.Sx3(), lv.Sx1(), Ih, Ih) < kTol, "Sx3 = K3(Sv, Ih, Ih)" + tag);

    // Lift (closed form; see the comment at the top)
    const auto L = hex.Lift();
    const auto Lh = lh.Lift();
    const auto Lv = lv.Lift();
    const std::size_t nfph = nh * nv, nfpv = nh * nh;
    double d = 0.0, s = 0.0;
    for (std::size_t k = 0; k < nv; ++k)
        for (std::size_t j = 0; j < nh; ++j)
            for (std::size_t i = 0; i < nh; ++i) {
                const std::size_t n = i + j * nh + k * nh * nh;
                for (std::size_t r = 0; r < nv; ++r)
                    for (std::size_t b = 0; b < nh; ++b) {
                        const std::size_t m = b + r * nh;
                        const double ref[4] = {Delta(i, b) * Delta(k, r) * Lh(j, 0), Delta(j, b) * Delta(k, r) * Lh(i, 1),
                                               Delta(i, b) * Delta(k, r) * Lh(j, 1), Delta(j, b) * Delta(k, r) * Lh(i, 0)};
                        for (std::size_t f = 0; f < 4; ++f) {
                            d = std::max(d, std::abs(L(n, f * nfph + m) - ref[f]));
                            s = std::max(s, std::abs(ref[f]));
                        }
                    }
                for (std::size_t c = 0; c < nh; ++c)
                    for (std::size_t b = 0; b < nh; ++b) {
                        const std::size_t m = b + c * nh;
                        const double ref[2] = {Delta(i, b) * Delta(j, c) * Lv(k, 0), Delta(i, b) * Delta(j, c) * Lv(k, 1)};
                        for (std::size_t f = 0; f < 2; ++f) {
                            d = std::max(d, std::abs(L(n, 4 * nfph + f * nfpv + m) - ref[f]));
                            s = std::max(s, std::abs(ref[f]));
                        }
                    }
            }
    Check(d / s < kTol, "Lift from the 1D Lift matrices on all 6 faces" + tag);
}

void TestIndexArrays(int ph, int pv)
{
    HexahedralElement hex;
    hex.Init(ph, pv, false);
    QuadrilateralElement quad;
    quad.Init(ph, false);
    const std::string tag = Tag(ph, pv, false);
    const std::size_t nh = static_cast<std::size_t>(ph) + 1, nv = static_cast<std::size_t>(pv) + 1;
    const std::size_t np = nh * nh * nv, nfph = nh * nv, nfpv = nh * nh;
    const auto x = hex.x1();
    const auto y = hex.x2();
    const auto z = hex.x3();
    const auto qx = quad.x1();
    const auto qy = quad.x2();
    LineElement lv;
    lv.Init(pv, false);
    const auto zv = lv.x1();

    // Faces: 0: y = -1, 1: x = +1, 2: y = +1, 3: x = -1, 4: z = -1, 5: z = +1
    bool on_face = true;
    for (std::size_t fp = 0; fp < nfph; ++fp) {
        on_face = on_face && y(static_cast<std::size_t>(hex.Fmask_h()(fp, 0))) == -1.0 &&
                  x(static_cast<std::size_t>(hex.Fmask_h()(fp, 1))) == 1.0 &&
                  y(static_cast<std::size_t>(hex.Fmask_h()(fp, 2))) == 1.0 &&
                  x(static_cast<std::size_t>(hex.Fmask_h()(fp, 3))) == -1.0;
    }
    for (std::size_t fp = 0; fp < nfpv; ++fp) {
        on_face = on_face && z(static_cast<std::size_t>(hex.Fmask_v()(fp, 0))) == -1.0 &&
                  z(static_cast<std::size_t>(hex.Fmask_v()(fp, 1))) == 1.0;
    }
    Check(on_face, "Fmask_h, Fmask_v: the nodes of each face lie on it" + tag);

    // IndexH2Dto3D, IndexZ1Dto3D: the horizontal/vertical node of every node
    bool h2d = true, z1d = true;
    for (std::size_t n = 0; n < np; ++n) {
        const auto n2 = static_cast<std::size_t>(hex.IndexH2Dto3D()(n));
        const auto k = static_cast<std::size_t>(hex.IndexZ1Dto3D()(n));
        h2d = h2d && qx(n2) == x(n) && qy(n2) == y(n);
        z1d = z1d && zv(k) == z(n);
    }
    Check(h2d, "IndexH2Dto3D gives the horizontal node (same x1, x2)" + tag);
    Check(z1d, "IndexZ1Dto3D gives the vertical node (same x3)" + tag);

    // Colmask, Hslice
    bool col = true;
    for (std::size_t n2 = 0; n2 < nfpv; ++n2)
        for (std::size_t k = 0; k < nv; ++k) {
            const auto n = static_cast<std::size_t>(hex.Colmask()(k, n2));
            col = col && hex.Hslice()(n2, k) == hex.Colmask()(k, n2) && x(n) == qx(n2) && y(n) == qy(n2) && z(n) == zv(k);
        }
    Check(col, "Colmask(k, n2) = Hslice(n2, k) is the node above horizontal node n2 at level k" + tag);

    // IndexH2Dto3D_bnd: the horizontal node of every face node, and QuadrilateralElement's Fmask on the lateral faces
    bool bnd = true, bnd_quad = true;
    for (std::size_t f = 0; f < 4; ++f)
        for (std::size_t fp = 0; fp < nfph; ++fp) {
            const int ib = hex.IndexH2Dto3D_bnd()(f * nfph + fp);
            bnd = bnd && ib == hex.IndexH2Dto3D()(static_cast<std::size_t>(hex.Fmask_h()(fp, f)));
            bnd_quad = bnd_quad && ib == quad.Fmask()(fp % nh, f);
        }
    for (std::size_t f = 0; f < 2; ++f)
        for (std::size_t fp = 0; fp < nfpv; ++fp) {
            const int ib = hex.IndexH2Dto3D_bnd()(4 * nfph + f * nfpv + fp);
            bnd = bnd && ib == hex.IndexH2Dto3D()(static_cast<std::size_t>(hex.Fmask_v()(fp, f)));
        }
    Check(bnd, "IndexH2Dto3D_bnd = IndexH2Dto3D at the face nodes" + tag);
    Check(bnd_quad, "IndexH2Dto3D_bnd on the lateral faces = QuadrilateralElement's Fmask" + tag);

    // GenFaceIntWeight
    const std::size_t nfptot = 4 * nfph + 2 * nfpv;
    std::vector<double> fw(6 * nfptot, -1.0);
    hex.GenFaceIntWeight(HostView<double, 2>(fw.data(), 6, nfptot));
    bool own_block = true;
    double max_err = 0.0;
    for (std::size_t f = 0; f < 6; ++f) {
        const std::size_t is = f < 4 ? f * nfph : 4 * nfph + (f - 4) * nfpv;
        const std::size_t ie = is + (f < 4 ? nfph : nfpv);
        double area = 0.0, second_moment = 0.0;
        const auto fm = [&](std::size_t fp) {
            return static_cast<std::size_t>(f < 4 ? hex.Fmask_h()(fp - is, f) : hex.Fmask_v()(fp - is, f - 4));
        };
        for (std::size_t fp = 0; fp < nfptot; ++fp) {
            const double wv = fw[f + fp * 6];
            if (fp < is || fp >= ie) {
                own_block = own_block && wv == 0.0;
                continue;
            }
            area += wv;
            const std::size_t n = fm(fp);
            // the in-face coordinates squared: x^2 on faces 0, 2, 4, 5 and y^2 on faces 1, 3 (both integrate to 4/3)
            second_moment += wv * ((f == 1 || f == 3) ? y(n) * y(n) : x(n) * x(n));
        }
        max_err = std::max(max_err, std::abs(area - 4.0));
        // LGL with p_h + 1 points is exact up to degree 2 p_h - 1: x^2 needs p_h >= 2.
        if (ph >= 2) max_err = std::max(max_err, std::abs(second_moment - 4.0 / 3.0));
    }
    Check(own_block, "GenFaceIntWeight: row f is zero outside the nodes of face f" + tag);
    Check(max_err < kExactEps, "GenFaceIntWeight: each face integrates 1 to 4 (and x^2 or y^2 to 4/3 if p_h >= 2)" + tag);
}

std::vector<double> Apply(const std::vector<double>& A, std::size_t m, const std::vector<double>& f)
{
    std::vector<double> out(m, 0.0);
    for (std::size_t j = 0; j < f.size(); ++j)
        for (std::size_t i = 0; i < m; ++i) out[i] += A[i + j * m] * f[j];
    return out;
}

std::vector<double> Eval(const HexahedralElement& e, double (*f)(double, double, double))
{
    std::vector<double> v(static_cast<std::size_t>(e.Np()));
    for (std::size_t n = 0; n < v.size(); ++n) v[n] = f(e.x1()(n), e.x2()(n), e.x3()(n));
    return v;
}

double MaxDiff(const std::vector<double>& a, const std::vector<double>& b)
{
    double d = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
    return d;
}

void TestPolynomialExactness()
{
    constexpr int kPh = 3, kPv = 2;
    HexahedralElement hex;
    hex.Init(kPh, kPv, false);
    const std::size_t np = static_cast<std::size_t>(hex.Np());
    const auto x = hex.x1();
    const auto y = hex.x2();
    const auto z = hex.x3();
    auto integ1 = [](int a) { return (a % 2 == 0) ? 2.0 / (a + 1) : 0.0; };
    double err_d = 0.0, err_int = 0.0, wsum = 0.0;
    for (std::size_t n = 0; n < np; ++n) wsum += hex.IntWeightLgl()(n);
    for (int c = 0; c <= kPv; ++c)
        for (int b = 0; b <= kPh; ++b)
            for (int a = 0; a <= kPh; ++a) {
                std::vector<double> f(np);
                for (std::size_t n = 0; n < np; ++n) f[n] = std::pow(x(n), a) * std::pow(y(n), b) * std::pow(z(n), c);
                double integ = 0.0;
                for (std::size_t n = 0; n < np; ++n) {
                    double d1 = 0.0, d2 = 0.0, d3 = 0.0;
                    for (std::size_t l = 0; l < np; ++l) {
                        d1 += hex.Dx1()(n, l) * f[l];
                        d2 += hex.Dx2()(n, l) * f[l];
                        d3 += hex.Dx3()(n, l) * f[l];
                    }
                    const double xa = std::pow(x(n), a), yb = std::pow(y(n), b), zc = std::pow(z(n), c);
                    const double e1 = a > 0 ? a * std::pow(x(n), a - 1) * yb * zc : 0.0;
                    const double e2 = b > 0 ? b * xa * std::pow(y(n), b - 1) * zc : 0.0;
                    const double e3 = c > 0 ? c * xa * yb * std::pow(z(n), c - 1) : 0.0;
                    err_d = std::max({err_d, std::abs(d1 - e1), std::abs(d2 - e2), std::abs(d3 - e3)});
                    integ += hex.IntWeightLgl()(n) * f[n];
                }
                err_int = std::max(err_int, std::abs(integ - integ1(a) * integ1(b) * integ1(c)));
            }
    Check(std::abs(wsum - 8.0) < kExactEps, "IntWeightLgl sums to the volume 8");
    Check(err_d < kTol, "Dx1, Dx2, Dx3 differentiate x^a y^b z^c (a, b <= 3, c <= 2) exactly");
    Check(err_int < kExactEps, "IntWeightLgl integrates x^a y^b z^c (a, b <= 3, c <= 2) exactly");

    CheckThrows([] { HexahedralElement h; h.Init(0, 1, false); }, "Init(0, 1) throws");
    CheckThrows([] { HexahedralElement h; h.Init(1, 0, false); }, "Init(1, 0) throws");
}

void TestTransferMatrices()
{
    HexahedralElement lo, hi;
    lo.Init(2, 1, false);
    hi.Init(4, 3, false);
    const std::size_t nlo = static_cast<std::size_t>(lo.Np()), nhi = static_cast<std::size_t>(hi.Np());

    std::vector<double> interp(nhi * nlo), proj(nlo * nhi);
    hi.GenInterpMat(lo, HostView<double, 2>(interp.data(), nhi, nlo));
    lo.GenL2ProjMat(hi, HostView<double, 2>(proj.data(), nlo, nhi));
    double d = 0.0;
    for (std::size_t j = 0; j < nlo; ++j)
        for (std::size_t i = 0; i < nlo; ++i) {
            double s = 0.0;
            for (std::size_t k = 0; k < nhi; ++k) s += proj[i + k * nlo] * interp[k + j * nhi];
            d = std::max(d, std::abs(s - Delta(i, j)));
        }
    Check(d < kTol, "GenL2ProjMat((2,1) <- (4,3)) * GenInterpMat((4,3) <- (2,1)) = I");

    auto f = [](double x, double y, double z) { return 1.0 + x * y * z - 2.0 * x * x * y + 0.5 * y * y * z; };
    Check(MaxDiff(Apply(interp, nhi, Eval(lo, f)), Eval(hi, f)) < kTol, "GenInterpMat reproduces polynomials of the low-order space");
    Check(MaxDiff(Apply(proj, nlo, Eval(hi, f)), Eval(lo, f)) < kTol, "GenL2ProjMat keeps polynomials of the low-order space");

    HexahedralElement e;
    e.Init(3, 2, false);
    const std::size_t n = static_cast<std::size_t>(e.Np());
    std::vector<double> T(n * n), T11(n * n);
    e.GenModalTruncationMat(3, 2, HostView<double, 2>(T.data(), n, n));
    e.GenModalTruncationMat(1, 1, HostView<double, 2>(T11.data(), n, n));
    Check(MaxDiff(T, Identity(n)) < kTol, "GenModalTruncationMat(p_h, p_v) = I");
    auto g = [](double x, double y, double z) { return x * x * x * y * z * z; };
    // x^3 = (3/5) P1 + (2/5) P3, z^2 = (1/3) P0 + (2/3) P2  ->  x^3 y z^2 -> (3/5) x y (1/3)
    auto g_tr = [](double x, double y, double) { return 0.2 * x * y; };
    Check(MaxDiff(Apply(T11, n, Eval(e, g)), Eval(e, g_tr)) < kTol, "GenModalTruncationMat(1, 1): x^3 y z^2 -> (1/5) x y");

    // Mixed orders: lower horizontally but higher vertically is neither a restriction nor a prolongation.
    HexahedralElement mixed;
    mixed.Init(2, 3, false);
    const std::size_t nm = static_cast<std::size_t>(mixed.Np());
    std::vector<double> buf(nm * n);
    CheckThrows([&] { mixed.GenL2ProjMat(e, HostView<double, 2>(buf.data(), nm, n)); }, "GenL2ProjMat with a higher vertical order throws");
    CheckThrows([&] { mixed.GenInterpMat(e, HostView<double, 2>(buf.data(), nm, n)); }, "GenInterpMat with a lower horizontal order throws");
    CheckThrows([&] { e.GenModalTruncationMat(1, 3, HostView<double, 2>(T11.data(), n, n)); }, "GenModalTruncationMat(1, p_v+1) throws");
    CheckThrows([&] { e.GenModalTruncationMat(1, 1, HostView<double, 2>(buf.data(), nm, n)); }, "GenModalTruncationMat with a wrong shape throws");
    std::vector<double> fw(5 * 10);
    CheckThrows([&] { e.GenFaceIntWeight(HostView<double, 2>(fw.data(), 5, 10)); }, "GenFaceIntWeight with a wrong shape throws");
}

void TestGenIntGaussLegendreIntrpMat()
{
    HexahedralElement hex;
    hex.Init(3, 2, false);
    const auto r = hex.GenIntGaussLegendreIntrpMat(4);
    const std::size_t nn = 64, np = static_cast<std::size_t>(hex.Np());
    Check(r.matrix.size() == nn * np && r.weights.size() == nn && r.x.size() == nn && r.y.size() == nn && r.z.size() == nn,
          "GenIntGaussLegendreIntrpMat: sizes");
    auto f = [](double x, double y, double z) { return x * x * x * y * y * z * z - x + 2.0 * z; };
    const auto fi = Apply(r.matrix, nn, Eval(hex, f));
    double d = 0.0, wsum = 0.0;
    for (std::size_t n = 0; n < nn; ++n) {
        d = std::max(d, std::abs(fi[n] - f(r.x[n], r.y[n], r.z[n])));
        wsum += r.weights[n];
    }
    Check(d < kTol, "GenIntGaussLegendreIntrpMat interpolates x^3 y^2 z^2 - x + 2 z exactly");
    Check(std::abs(wsum - 8.0) < kExactEps, "GenIntGaussLegendreIntrpMat: weights sum to 8");
    CheckThrows([&] { hex.GenIntGaussLegendreIntrpMat(0); }, "GenIntGaussLegendreIntrpMat(0) throws");
}

void TestDeviceData()
{
    HexahedralElement hex;
    hex.Init(3, 2, false);
    const auto e = hex.DeviceData();
    Check(e.Np == 48 && e.Nnode_h1D == 4 && e.Nnode_v == 3 && e.Nfp_h == 12 && e.Nfp_v == 16 && e.NfpTot == 80 &&
              e.Nfaces == 6 && e.Nfaces_h == 4 && e.Nfaces_v == 2 && e.PolyOrder_h == 3 && e.PolyOrder_v == 2 && e.Nv == 8,
          "DeviceData: sizes match the element");

    const std::size_t np = e.Np;
    constexpr std::size_t kNe = 2000;
    DualArray<double> q(np * kNe), d1(np * kNe), d2(np * kNe), d3(np * kNe), aux(kNe);
    const auto qh = q.HostView<2>(np, kNe);
    const auto x = hex.x1();
    const auto y = hex.x2();
    const auto z = hex.x3();
    for (std::size_t ke = 0; ke < kNe; ++ke) {
        const double scale = 1.0 + 1.0e-3 * static_cast<double>(ke);
        for (std::size_t i = 0; i < np; ++i) qh(i, ke) = scale * std::pow(x(i), 3) * y(i) * y(i) * z(i) * z(i);
    }
    q.UpdateDevice();

    const auto qd = q.DeviceView<2>(np, kNe);
    const auto d1d = d1.DeviceView<2>(np, kNe);
    const auto d2d = d2.DeviceView<2>(np, kNe);
    const auto d3d = d3.DeviceView<2>(np, kNe);
    const auto auxd = aux.DeviceView<1>(kNe);
    FElib::utility::ParallelForGangVector(np, kNe, [=](std::size_t i, std::size_t ke) {
        double s1 = 0.0, s2 = 0.0, s3 = 0.0;
        for (std::size_t j = 0; j < e.Np; ++j) {
            s1 += e.Dx1(i, j) * qd(j, ke);
            s2 += e.Dx2(i, j) * qd(j, ke);
            s3 += e.Dx3(i, j) * qd(j, ke);
        }
        d1d(i, ke) = s1;
        d2d(i, ke) = s2;
        d3d(i, ke) = s3;
        if (i == 0) {
            const auto n = static_cast<std::size_t>(e.Colmask(2, 5));
            auxd(ke) = e.x3(n) + e.IndexH2Dto3D_bnd(70) + e.Lift(static_cast<std::size_t>(e.Fmask_v(3, 1)), 4 * e.Nfp_h + e.Nfp_v + 3) +
                       e.Hslice(7, 1) + e.IndexZ1Dto3D(40) + e.Fmask_h(5, 2);
        }
    });
    Fence();
    d1.UpdateHost();
    d2.UpdateHost();
    d3.UpdateHost();
    aux.UpdateHost();

    const auto d1h = d1.HostView<2>(np, kNe);
    const auto d2h = d2.HostView<2>(np, kNe);
    const auto d3h = d3.HostView<2>(np, kNe);
    double err = 0.0;
    for (std::size_t ke = 0; ke < kNe; ++ke) {
        const double s = 1.0 + 1.0e-3 * static_cast<double>(ke);
        for (std::size_t i = 0; i < np; ++i) {
            const double xx = x(i), yy = y(i), zz = z(i);
            err = std::max(err, std::abs(d1h(i, ke) - s * 3.0 * xx * xx * yy * yy * zz * zz));
            err = std::max(err, std::abs(d2h(i, ke) - s * 2.0 * xx * xx * xx * yy * zz * zz));
            err = std::max(err, std::abs(d3h(i, ke) - s * 2.0 * xx * xx * xx * yy * yy * zz));
        }
    }
    Check(err < kTol, "DeviceData: Dx1, Dx2, Dx3 in a kernel differentiate x^3 y^2 z^2 on every element");

    const auto n = static_cast<std::size_t>(hex.Colmask()(2, 5));
    const double ref = hex.x3()(n) + hex.IndexH2Dto3D_bnd()(70) +
                       hex.Lift()(static_cast<std::size_t>(hex.Fmask_v()(3, 1)), 4 * 12 + 16 + 3) + hex.Hslice()(7, 1) +
                       hex.IndexZ1Dto3D()(40) + hex.Fmask_h()(5, 2);
    const auto auxh = aux.HostView<1>(kNe);
    bool ok = true;
    for (std::size_t ke = 0; ke < kNe; ++ke) ok = ok && auxh(ke) == ref;
    Check(ok, "DeviceData: the index arrays, x3 and Lift read in a kernel match the host values");

    HexahedralElement moved(std::move(hex));
    Check(moved.Np() == 48 && moved.DeviceData().Dx3.data() == e.Dx3.data(), "a moved HexahedralElement keeps its arrays");
}

}  // namespace

int main()
{
    return RunTestMain("test_element_hex_cpp", [] {
        const int orders[][2] = {{1, 1}, {2, 1}, {1, 3}, {3, 2}};
        for (const auto& o : orders) {
            TestTensorProductOfLines(o[0], o[1], false);
            TestTensorProductOfLines(o[0], o[1], true);
            TestIndexArrays(o[0], o[1]);
        }
        TestPolynomialExactness();
        TestTransferMatrices();
        TestGenIntGaussLegendreIntrpMat();
        TestDeviceData();
    });
}
