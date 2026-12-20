// Unit test of ElementBase2D / QuadrilateralElement.
//
// As for LineElement, there is no narrow Fortran unit test of the element
// matrices, so the reference values are derived independently:
//  - The quadrilateral element is the tensor product of the line element
//    (already checked against closed forms by element_line_cpp). With
//    K(A, B)(i + j*Nfp, p + q*Nfp) = A(j, q) * B(i, p):
//      x1(i + j*Nfp) = x(i), x2 = x(j), w = w(i) w(j),
//      Dx1 = K(I, D), Dx2 = K(D, I), M = K(M1, M1), Sx1 = K(I, S1), Sx2 = K(S1, I),
//      V = K(V1, V1), invV = K(invV1, invV1),
//    and, since the face mass matrix is the 1D mass matrix,
//      Lift(i + j*Nfp, f*Nfp + m) = delta(i, m) * Lift1D(j, 0)       (face 0, x2 = -1)
//                                 = delta(j, m) * Lift1D(i, 1)       (face 1, x1 = +1)
//                                 = delta(i, m) * Lift1D(j, 1)       (face 2, x2 = +1)
//                                 = delta(j, m) * Lift1D(i, 0)       (face 3, x1 = -1)
//    for both the exact and the lumped mass matrices.
//  - Polynomial exactness: differentiation and integration of x^a y^b.
//  - Transfer matrices: L2Proj * Interp = I, reproduction of polynomials,
//    modal truncation of x^3 = (3/5) P1 + (2/5) P3.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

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

//! max |C - K(A, B)| over all entries, relative to max |K(A, B)|.
double KronDiff(Mat C, Mat A, Mat B)
{
    const std::size_t n = A.extent(0);
    double d = 0.0, s = 0.0;
    for (std::size_t q = 0; q < n; ++q)
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t i = 0; i < n; ++i) {
                    const double k = A(j, q) * B(i, p);
                    d = std::max(d, std::abs(C(i + j * n, p + q * n) - k));
                    s = std::max(s, std::abs(k));
                }
    return d / std::max(s, 1.0e-300);
}

std::vector<double> Identity(std::size_t n)
{
    std::vector<double> I(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) I[i + i * n] = 1.0;
    return I;
}

std::string Tag(int order, bool lumped) { return " (p=" + std::to_string(order) + (lumped ? ", lumped)" : ")"); }

void TestTensorProductOfLine(int order, bool lumped)
{
    LineElement line;
    line.Init(order, lumped);
    QuadrilateralElement quad;
    quad.Init(order, lumped);
    const std::string tag = Tag(order, lumped);
    const std::size_t nf = static_cast<std::size_t>(order) + 1;
    const std::size_t np = nf * nf;

    Check(quad.Np() == static_cast<int>(np) && quad.Nfp() == static_cast<int>(nf) && quad.Nfaces() == 4 &&
              quad.NfpTot() == static_cast<int>(4 * nf) && quad.Nv() == 4 && quad.PolyOrder() == order &&
              quad.IsLumpedMatrix() == lumped,
          "sizes" + tag);

    bool coords = true, weights = true;
    for (std::size_t j = 0; j < nf; ++j)
        for (std::size_t i = 0; i < nf; ++i) {
            coords = coords && quad.x1()(i + j * nf) == line.x1()(i) && quad.x2()(i + j * nf) == line.x1()(j);
            weights = weights && quad.IntWeightLgl()(i + j * nf) == line.IntWeightLgl()(i) * line.IntWeightLgl()(j);
        }
    Check(coords, "x1, x2 are the tensor product of the line nodes" + tag);
    Check(weights, "IntWeightLgl = w(i) w(j)" + tag);

    const auto I = Identity(nf);
    const Mat Id(I.data(), nf, nf);
    Check(KronDiff(quad.Dx1(), Id, line.Dx1()) < kExactEps, "Dx1 = K(I, D)" + tag);
    Check(KronDiff(quad.Dx2(), line.Dx1(), Id) < kExactEps, "Dx2 = K(D, I)" + tag);
    Check(KronDiff(quad.V(), line.V(), line.V()) < kExactEps, "V = K(V1, V1)" + tag);
    Check(KronDiff(quad.InvV(), line.InvV(), line.InvV()) < kTol, "invV = K(invV1, invV1)" + tag);
    Check(KronDiff(quad.M(), line.M(), line.M()) < kTol, "M = K(M1, M1)" + tag);
    Check(KronDiff(quad.InvM(), line.InvM(), line.InvM()) < kTol, "invM = K(invM1, invM1)" + tag);
    Check(KronDiff(quad.Sx1(), Id, line.Sx1()) < kTol, "Sx1 = K(I, S1)" + tag);
    Check(KronDiff(quad.Sx2(), line.Sx1(), Id) < kTol, "Sx2 = K(S1, I)" + tag);

    // Lift (see the comment at the top)
    const auto L = quad.Lift();
    const auto L1 = line.Lift();
    double d = 0.0, s = 0.0;
    for (std::size_t m = 0; m < nf; ++m)
        for (std::size_t j = 0; j < nf; ++j)
            for (std::size_t i = 0; i < nf; ++i) {
                const std::size_t n = i + j * nf;
                const double ref[4] = {Delta(i, m) * L1(j, 0), Delta(j, m) * L1(i, 1), Delta(i, m) * L1(j, 1),
                                       Delta(j, m) * L1(i, 0)};
                for (std::size_t f = 0; f < 4; ++f) {
                    d = std::max(d, std::abs(L(n, f * nf + m) - ref[f]));
                    s = std::max(s, std::abs(ref[f]));
                }
            }
    Check(d / s < kTol, "Lift from the 1D Lift on every face" + tag);
}

void TestNodesAndPolynomialExactness()
{
    constexpr int kOrder = 3;
    QuadrilateralElement quad;
    quad.Init(kOrder, false);
    const std::size_t nf = 4, np = 16;
    const auto x = quad.x1();
    const auto y = quad.x2();
    const auto fm = quad.Fmask();

    // Faces: 0: y = -1, 1: x = +1, 2: y = +1, 3: x = -1, nodes in increasing x (0, 2) or y (1, 3).
    bool on_face = true, ordered = true;
    for (std::size_t k = 0; k < nf; ++k) {
        const auto n0 = static_cast<std::size_t>(fm(k, 0)), n1 = static_cast<std::size_t>(fm(k, 1));
        const auto n2 = static_cast<std::size_t>(fm(k, 2)), n3 = static_cast<std::size_t>(fm(k, 3));
        on_face = on_face && y(n0) == -1.0 && x(n1) == 1.0 && y(n2) == 1.0 && x(n3) == -1.0;
        if (k > 0) {
            ordered = ordered && x(n0) > x(static_cast<std::size_t>(fm(k - 1, 0))) &&
                      y(n1) > y(static_cast<std::size_t>(fm(k - 1, 1))) &&
                      x(n2) > x(static_cast<std::size_t>(fm(k - 1, 2))) &&
                      y(n3) > y(static_cast<std::size_t>(fm(k - 1, 3)));
        }
    }
    Check(on_face, "Fmask: the nodes of each face lie on it");
    Check(ordered, "Fmask: the nodes of each face are in increasing coordinate order");

    double wsum = 0.0;
    for (std::size_t n = 0; n < np; ++n) wsum += quad.IntWeightLgl()(n);
    Check(std::abs(wsum - 4.0) < kExactEps, "IntWeightLgl sums to the area 4");

    // d/dx and d/dy of x^a y^b (a, b <= p), and the integral of x^a y^b over [-1,1]^2.
    double err_d = 0.0, err_int = 0.0;
    auto integ1 = [](int a) { return (a % 2 == 0) ? 2.0 / (a + 1) : 0.0; };
    for (int b = 0; b <= kOrder; ++b)
        for (int a = 0; a <= kOrder; ++a) {
            std::vector<double> f(np);
            for (std::size_t n = 0; n < np; ++n) f[n] = std::pow(x(n), a) * std::pow(y(n), b);
            double integ = 0.0;
            for (std::size_t n = 0; n < np; ++n) {
                double d1 = 0.0, d2 = 0.0;
                for (std::size_t l = 0; l < np; ++l) {
                    d1 += quad.Dx1()(n, l) * f[l];
                    d2 += quad.Dx2()(n, l) * f[l];
                }
                const double e1 = a > 0 ? a * std::pow(x(n), a - 1) * std::pow(y(n), b) : 0.0;
                const double e2 = b > 0 ? b * std::pow(x(n), a) * std::pow(y(n), b - 1) : 0.0;
                err_d = std::max({err_d, std::abs(d1 - e1), std::abs(d2 - e2)});
                integ += quad.IntWeightLgl()(n) * f[n];
            }
            err_int = std::max(err_int, std::abs(integ - integ1(a) * integ1(b)));
        }
    Check(err_d < kTol, "Dx1, Dx2 differentiate x^a y^b (a, b <= 3) exactly");
    Check(err_int < kExactEps, "IntWeightLgl integrates x^a y^b (a, b <= 3) exactly");

    CheckThrows([] { QuadrilateralElement q; q.Init(0, false); }, "Init(0) throws");
}

//! out = A * f (A: column-major m x n, f: n)
std::vector<double> Apply(const std::vector<double>& A, std::size_t m, const std::vector<double>& f)
{
    const std::size_t n = f.size();
    std::vector<double> out(m, 0.0);
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < m; ++i) out[i] += A[i + j * m] * f[j];
    return out;
}

std::vector<double> Eval(const QuadrilateralElement& e, double (*f)(double, double))
{
    std::vector<double> v(static_cast<std::size_t>(e.Np()));
    for (std::size_t n = 0; n < v.size(); ++n) v[n] = f(e.x1()(n), e.x2()(n));
    return v;
}

double MaxDiff(const std::vector<double>& a, const std::vector<double>& b)
{
    double d = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
    return d;
}

void TestTransferMatrices()
{
    QuadrilateralElement q2, q4;
    q2.Init(2, false);
    q4.Init(4, false);
    const std::size_t n2 = 9, n4 = 25;

    std::vector<double> interp(n4 * n2), proj(n2 * n4);
    q4.GenInterpMat(q2, HostView<double, 2>(interp.data(), n4, n2));
    q2.GenL2ProjMat(q4, HostView<double, 2>(proj.data(), n2, n4));

    // proj * interp = I
    double d = 0.0;
    for (std::size_t j = 0; j < n2; ++j)
        for (std::size_t i = 0; i < n2; ++i) {
            double s = 0.0;
            for (std::size_t k = 0; k < n4; ++k) s += proj[i + k * n2] * interp[k + j * n4];
            d = std::max(d, std::abs(s - Delta(i, j)));
        }
    Check(d < kTol, "GenL2ProjMat(q2 <- q4) * GenInterpMat(q4 <- q2) = I");

    auto f = [](double x, double y) { return 1.0 + x * y - 2.0 * x * x * y + 0.5 * y * y; };  // degree <= 2 in each
    Check(MaxDiff(Apply(interp, n4, Eval(q2, f)), Eval(q4, f)) < kTol, "GenInterpMat reproduces x^a y^b (a, b <= 2)");
    Check(MaxDiff(Apply(proj, n2, Eval(q4, f)), Eval(q2, f)) < kTol, "GenL2ProjMat keeps x^a y^b (a, b <= 2)");

    // Modal truncation on a p=3 element
    QuadrilateralElement q3;
    q3.Init(3, false);
    const std::size_t n3 = 16;
    std::vector<double> T3(n3 * n3), T1(n3 * n3);
    q3.GenModalTruncationMat(3, HostView<double, 2>(T3.data(), n3, n3));
    q3.GenModalTruncationMat(1, HostView<double, 2>(T1.data(), n3, n3));
    Check(MaxDiff(T3, Identity(n3)) < kTol, "GenModalTruncationMat(p) = I");
    std::vector<double> T1T1(n3 * n3, 0.0);
    for (std::size_t j = 0; j < n3; ++j)
        for (std::size_t i = 0; i < n3; ++i)
            for (std::size_t k = 0; k < n3; ++k) T1T1[i + j * n3] += T1[i + k * n3] * T1[k + j * n3];
    Check(MaxDiff(T1T1, T1) < kTol, "GenModalTruncationMat(1) is idempotent");
    auto xy = [](double x, double y) { return x * y + y; };
    Check(MaxDiff(Apply(T1, n3, Eval(q3, xy)), Eval(q3, xy)) < kTol, "GenModalTruncationMat(1) keeps x y + y");
    auto x3y = [](double x, double y) { return x * x * x * y; };
    auto x3y_tr = [](double x, double y) { return 0.6 * x * y; };  // x^3 = (3/5) P1 + (2/5) P3
    Check(MaxDiff(Apply(T1, n3, Eval(q3, x3y)), Eval(q3, x3y_tr)) < kTol, "GenModalTruncationMat(1): x^3 y -> (3/5) x y");

    std::vector<double> bad(n2 * n2);
    CheckThrows([&] { q2.GenInterpMat(q4, HostView<double, 2>(proj.data(), n2, n4)); }, "GenInterpMat to a lower order throws");
    CheckThrows([&] { q4.GenL2ProjMat(q2, HostView<double, 2>(interp.data(), n4, n2)); }, "GenL2ProjMat to a higher order throws");
    CheckThrows([&] { q4.GenInterpMat(q2, HostView<double, 2>(bad.data(), n2, n2)); }, "GenInterpMat with a wrong shape throws");
    CheckThrows([&] { q3.GenModalTruncationMat(4, HostView<double, 2>(T1.data(), n3, n3)); }, "GenModalTruncationMat(p+1) throws");
    CheckThrows([&] { q3.GenModalTruncationMat(-1, HostView<double, 2>(T1.data(), n3, n3)); }, "GenModalTruncationMat(-1) throws");
}

void TestGenIntGaussLegendreIntrpMat()
{
    QuadrilateralElement quad;
    quad.Init(3, false);
    const auto r = quad.GenIntGaussLegendreIntrpMat(4);
    const std::size_t nn = 16, np = 16;
    Check(r.matrix.size() == nn * np && r.weights.size() == nn && r.x.size() == nn && r.y.size() == nn,
          "GenIntGaussLegendreIntrpMat: sizes");

    auto f = [](double x, double y) { return x * x * x * y * y - x + 2.0; };
    const auto fi = Apply(r.matrix, nn, Eval(quad, f));
    double d = 0.0, wsum = 0.0, integ = 0.0;
    for (std::size_t n = 0; n < nn; ++n) {
        d = std::max(d, std::abs(fi[n] - f(r.x[n], r.y[n])));
        wsum += r.weights[n];
        integ += r.weights[n] * fi[n] * fi[n];
    }
    Check(d < kTol, "GenIntGaussLegendreIntrpMat interpolates x^3 y^2 - x + 2 exactly");
    Check(std::abs(wsum - 4.0) < kExactEps, "GenIntGaussLegendreIntrpMat: weights sum to 4");
    // integral of (x^3 y^2 - x + 2)^2 over [-1,1]^2 = 2/7 * 2/5 + 4/3 * 2 + 16 - 2 * (2/5 * 2/3) = ...
    const double exact = (2.0 / 7.0) * (2.0 / 5.0) + (2.0 / 3.0) * 2.0 + 16.0 - 2.0 * (2.0 / 5.0) * (2.0 / 3.0);
    Check(std::abs(integ - exact) < kTol, "GenIntGaussLegendreIntrpMat: Gauss quadrature of the square (degree 6)");
    CheckThrows([&] { quad.GenIntGaussLegendreIntrpMat(0); }, "GenIntGaussLegendreIntrpMat(0) throws");
}

void TestDeviceData()
{
    constexpr int kOrder = 3;
    QuadrilateralElement quad;
    quad.Init(kOrder, false);

    const auto e = quad.DeviceData();
    Check(e.Np == 16 && e.Nfp == 4 && e.Nfaces == 4 && e.NfpTot == 16 && e.PolyOrder == 3 && e.Nv == 4,
          "DeviceData: sizes match the element");

    const std::size_t np = e.Np;
    constexpr std::size_t kNe = 3000;
    DualArray<double> q(np * kNe), d1(np * kNe), d2(np * kNe), fl(kNe);
    const auto qh = q.HostView<2>(np, kNe);
    const auto x = quad.x1();
    const auto y = quad.x2();
    for (std::size_t ke = 0; ke < kNe; ++ke) {
        const double scale = 1.0 + 1.0e-3 * static_cast<double>(ke);
        for (std::size_t i = 0; i < np; ++i) qh(i, ke) = scale * std::pow(x(i), 3) * y(i) * y(i);
    }
    q.UpdateDevice();

    const auto qd = q.DeviceView<2>(np, kNe);
    const auto d1d = d1.DeviceView<2>(np, kNe);
    const auto d2d = d2.DeviceView<2>(np, kNe);
    const auto fld = fl.DeviceView<1>(kNe);
    FElib::utility::ParallelForGangVector(np, kNe, [=](std::size_t i, std::size_t ke) {
        double s1 = 0.0, s2 = 0.0;
        for (std::size_t j = 0; j < e.Np; ++j) {
            s1 += e.Dx1(i, j) * qd(j, ke);
            s2 += e.Dx2(i, j) * qd(j, ke);
        }
        d1d(i, ke) = s1;
        d2d(i, ke) = s2;
        if (i == 0) fld(ke) = e.Lift(static_cast<std::size_t>(e.Fmask(1, 2)), 2 * e.Nfp + 1) * e.IntWeightLgl(5) + e.x2(7);
    });
    Fence();
    d1.UpdateHost();
    d2.UpdateHost();
    fl.UpdateHost();

    const auto d1h = d1.HostView<2>(np, kNe);
    const auto d2h = d2.HostView<2>(np, kNe);
    double err = 0.0;
    for (std::size_t ke = 0; ke < kNe; ++ke) {
        const double scale = 1.0 + 1.0e-3 * static_cast<double>(ke);
        for (std::size_t i = 0; i < np; ++i) {
            err = std::max(err, std::abs(d1h(i, ke) - scale * 3.0 * x(i) * x(i) * y(i) * y(i)));
            err = std::max(err, std::abs(d2h(i, ke) - scale * 2.0 * std::pow(x(i), 3) * y(i)));
        }
    }
    Check(err < kTol, "DeviceData: Dx1, Dx2 in a kernel differentiate x^3 y^2 on every element");

    const double fl_ref = quad.Lift()(static_cast<std::size_t>(quad.Fmask()(1, 2)), 2 * 4 + 1) * quad.IntWeightLgl()(5) + y(7);
    const auto flh = fl.HostView<1>(kNe);
    bool ok = true;
    for (std::size_t ke = 0; ke < kNe; ++ke) ok = ok && flh(ke) == fl_ref;
    Check(ok, "DeviceData: Lift, Fmask, IntWeightLgl and x2 read in a kernel match the host values");

    QuadrilateralElement moved(std::move(quad));
    Check(moved.Np() == 16 && moved.DeviceData().Dx2.data() == e.Dx2.data(), "a moved QuadrilateralElement keeps its arrays");
}

}  // namespace

int main()
{
    return RunTestMain("test_element_quad_cpp", [] {
        for (int p = 1; p <= 4; ++p) {
            TestTensorProductOfLine(p, false);
            TestTensorProductOfLine(p, true);
        }
        TestNodesAndPolynomialExactness();
        TestTransferMatrices();
        TestGenIntGaussLegendreIntrpMat();
        TestDeviceData();
    });
}
