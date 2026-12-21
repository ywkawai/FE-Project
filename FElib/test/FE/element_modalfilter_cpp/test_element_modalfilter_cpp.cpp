// Unit test of ModalFilter (scale_element_modalfilter).
//
// References are derived independently of the implementation:
//  - The 1D filter function sigma(p) is compared with values computed by hand.
//  - FilterMat = V diag(sigma) invV is checked through its action on the
//    modes: FilterMat * V(:, l) = sigma_l V(:, l) for every mode l (the
//    columns of V are the nodal values of the normalized Legendre modes),
//    with sigma_l the product of the 1D values of the mode's degrees.
//  - The hexahedral filter equals K3(Fv, Fh, Fh) of the line filters.
//  - The filter does not depend on the mass-matrix flag; the device copy matches.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_modalfilter.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using FElib::element::HexahedralElement;
using FElib::element::LineElement;
using FElib::element::ModalFilter;
using FElib::element::ModalFilterParams;
using FElib::element::QuadrilateralElement;
using FElib::utility::DualArray;
using FElib::utility::Fence;
using FElib::utility::HostView;
namespace detail = FElib::element::detail;
using namespace FElib::test;

namespace {

constexpr double kTol = 1.0e-12;

using Mat = HostView<const double, 2>;

std::string Flag(bool tend) { return tend ? " (tend_flag)" : ""; }

//! max_l |F V(:,l) - sigma_l V(:,l)| / (max(max |V|, 1) * max(max |sigma|, 1))
//! (with tend_flag, |sigma| reaches alpha_h^2 alpha_v, and the rounding error scales with it)
double ModeError(Mat F, Mat V, const std::vector<double>& sigma)
{
    const std::size_t n = V.extent(0);
    double d = 0.0, s = 1.0;
    for (double v : sigma) s = std::max(s, std::abs(v));
    const double smax = s;
    s = 1.0;
    for (std::size_t l = 0; l < n; ++l)
        for (std::size_t i = 0; i < n; ++i) {
            double fv = 0.0;
            for (std::size_t m = 0; m < n; ++m) fv += F(i, m) * V(m, l);
            d = std::max(d, std::abs(fv - sigma[l] * V(i, l)));
            s = std::max(s, std::abs(V(i, l)));
        }
    return d / (s * smax);
}

double MaxDiff(Mat a, Mat b)
{
    double d = 0.0;
    for (std::size_t j = 0; j < a.extent(1); ++j)
        for (std::size_t i = 0; i < a.extent(0); ++i) d = std::max(d, std::abs(a(i, j) - b(i, j)));
    return d;
}

void TestExpFilter1D()
{
    const ModalFilterParams prm{0.5, 36.0, 4};
    // P = 4: eta = 0, 0.25, 0.5 are not filtered; eta = 0.75 -> -36 * 0.5^4 = -2.25; eta = 1 -> -36.
    const std::vector<double> ref = {1.0, 1.0, 1.0, std::exp(-2.25), std::exp(-36.0)};
    const std::vector<double> ref_t = {0.0, 0.0, 0.0, -2.25, -36.0};
    Check(MaxAbsDiff(detail::ExpFilter1D(prm, 4, false), ref) < 1.0e-15, "ExpFilter1D (etac=0.5, alpha=36, order=4, P=4)");
    Check(MaxAbsDiff(detail::ExpFilter1D(prm, 4, true), ref_t) < 1.0e-13, "ExpFilter1D with tend_flag gives the exponents");

    // The mode p = 0 is never filtered, even with etac < 0 (Fortran: p /= 1).
    const auto s = detail::ExpFilter1D({-0.5, 1.0, 2}, 2, false);
    // P = 2: eta = 0.5 -> -((1)/(1.5))^2, eta = 1 -> -((1.5)/(1.5))^2 = -1
    Check(s[0] == 1.0 && std::abs(s[1] - std::exp(-4.0 / 9.0)) < 1.0e-15 && std::abs(s[2] - std::exp(-1.0)) < 1.0e-15,
          "ExpFilter1D: p = 0 is not filtered even with etac < 0");
    const auto none = detail::ExpFilter1D({1.0, 36.0, 16}, 5, false);
    Check(std::all_of(none.begin(), none.end(), [](double v) { return v == 1.0; }), "ExpFilter1D with etac = 1 filters nothing");
}

void TestLine()
{
    const ModalFilterParams prm{2.0 / 3.0, 36.0, 16};
    for (int p = 1; p <= 6; ++p) {
        for (bool tend : {false, true}) {
            const LineElement e(p, false);
            const ModalFilter f(e, prm, tend);
            const auto sigma = detail::ExpFilter1D(prm, p, tend);
            Check(f.Np() == static_cast<std::size_t>(p + 1) && ModeError(f.FilterMat(), e.V(), sigma) < kTol,
                  "Line p=" + std::to_string(p) + ": FilterMat V(:,l) = sigma_l V(:,l)" + Flag(tend));
        }
    }
    const LineElement e(4, false), el(4, true);
    Check(MaxDiff(ModalFilter(e, prm).FilterMat(), ModalFilter(el, prm).FilterMat()) == 0.0,
          "Line: the filter does not depend on the mass-matrix flag");
}

void TestQuad()
{
    const ModalFilterParams prm{0.5, 10.0, 2};
    for (int p = 1; p <= 4; ++p) {
        for (bool tend : {false, true}) {
            const QuadrilateralElement e(p, false);
            const ModalFilter f(e, prm, tend);
            const auto s1 = detail::ExpFilter1D(prm, p, tend);
            const std::size_t n = s1.size();
            std::vector<double> sigma(n * n);
            for (std::size_t p2 = 0; p2 < n; ++p2)
                for (std::size_t p1 = 0; p1 < n; ++p1) sigma[p1 + p2 * n] = s1[p1] * s1[p2];
            Check(ModeError(f.FilterMat(), e.V(), sigma) < kTol,
                  "Quad p=" + std::to_string(p) + ": FilterMat V(:,l) = sigma(p1) sigma(p2) V(:,l)" + Flag(tend));
        }
    }
}

void TestHex(int ph, int pv, bool tend)
{
    const std::string tag = " (p_h=" + std::to_string(ph) + ", p_v=" + std::to_string(pv) + ")" + Flag(tend);
    const ModalFilterParams prm_h{0.5, 20.0, 4}, prm_v{0.25, 5.0, 2};
    const HexahedralElement e(ph, pv, false);
    const ModalFilter f(e, prm_h, prm_v, tend);

    const auto sh = detail::ExpFilter1D(prm_h, ph, tend);
    const auto sv = detail::ExpFilter1D(prm_v, pv, tend);
    const std::size_t nh = sh.size(), nv = sv.size();
    std::vector<double> sigma(nh * nh * nv);
    for (std::size_t p3 = 0; p3 < nv; ++p3)
        for (std::size_t p2 = 0; p2 < nh; ++p2)
            for (std::size_t p1 = 0; p1 < nh; ++p1) sigma[p1 + p2 * nh + p3 * nh * nh] = sh[p1] * sh[p2] * sv[p3];
    Check(ModeError(f.FilterMat(), e.V(), sigma) < kTol, "Hex: FilterMat V(:,l) = sigma_h(p1) sigma_h(p2) sigma_v(p3) V(:,l)" + tag);

    // K3(Fv, Fh, Fh) of the line filters
    const ModalFilter fh(LineElement(ph, false), prm_h, tend), fv(LineElement(pv, false), prm_v, tend);
    const auto Fh = fh.FilterMat(), Fv = fv.FilterMat(), F = f.FilterMat();
    double d = 0.0;
    for (std::size_t r = 0; r < nv; ++r)
        for (std::size_t q = 0; q < nh; ++q)
            for (std::size_t p = 0; p < nh; ++p)
                for (std::size_t k = 0; k < nv; ++k)
                    for (std::size_t j = 0; j < nh; ++j)
                        for (std::size_t i = 0; i < nh; ++i)
                            d = std::max(d, std::abs(F(i + j * nh + k * nh * nh, p + q * nh + r * nh * nh) -
                                                     Fv(k, r) * Fh(j, q) * Fh(i, p)));
    Check(d < kTol, "Hex: FilterMat = K3(Fv, Fh, Fh) of the line filters" + tag);
}

void TestDevice()
{
    const HexahedralElement e(3, 2, false);
    ModalFilter f(e, {0.5, 36.0, 16}, {0.5, 36.0, 16});
    const std::size_t np = f.Np();
    DualArray<double> out(np * np);
    const auto fd = f.FilterMatDevice();
    const auto od = out.DeviceView<2>(np, np);
    FElib::utility::ParallelFor(np, np, [=](std::size_t i, std::size_t j) { od(i, j) = fd(i, j); });
    Fence();
    out.UpdateHost();
    Check(MaxDiff(out.HostView<2>(np, np), f.FilterMat()) == 0.0, "FilterMatDevice read in a kernel matches FilterMat");

    ModalFilter moved(std::move(f));
    Check(moved.Np() == np && moved.FilterMatDevice().data() == fd.data(), "a moved ModalFilter keeps its matrix");
}

}  // namespace

int main()
{
    return RunTestMain("test_element_modalfilter_cpp", [] {
        TestExpFilter1D();
        TestLine();
        TestQuad();
        const int orders[][2] = {{1, 1}, {3, 3}, {3, 2}, {2, 4}};
        for (const auto& o : orders) {
            TestHex(o[0], o[1], false);
            TestHex(o[0], o[1], true);
        }
        TestDevice();
    });
}
