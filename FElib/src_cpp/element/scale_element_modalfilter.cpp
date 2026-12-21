/*
 * @par Description
 * Modal filters of the 1D/2D/3D elements. See scale_element_modalfilter.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "scale_element_modalfilter.hpp"

#include <cmath>

#include "scale_linalgebra.hpp"

namespace FElib {
namespace element {

namespace detail {

std::vector<Real> ExpFilter1D(const ModalFilterParams& params, int poly_order, bool tend_flag)
{
    std::vector<Real> sigma(static_cast<std::size_t>(poly_order) + 1, tend_flag ? 0.0 : 1.0);
    for (int p = 1; p <= poly_order; ++p) {
        const Real eta = static_cast<Real>(p) / static_cast<Real>(poly_order);
        if (eta > params.etac) {
            const Real s = -params.alpha * std::pow((eta - params.etac) / (1.0 - params.etac), params.order);
            sigma[static_cast<std::size_t>(p)] = tend_flag ? s : std::exp(s);
        }
    }
    return sigma;
}

}  // namespace detail

ModalFilter::ModalFilter(const ElementBase1D& elem, const ModalFilterParams& params, bool tend_flag)
    : np_(static_cast<std::size_t>(elem.Np())), FilterMat_(np_ * np_)
{
    Build(elem.V(), elem.InvV(), detail::ExpFilter1D(params, elem.PolyOrder(), tend_flag));
}

ModalFilter::ModalFilter(const ElementBase2D& elem, const ModalFilterParams& params, bool tend_flag)
    : np_(static_cast<std::size_t>(elem.Np())), FilterMat_(np_ * np_)
{
    const auto s1 = detail::ExpFilter1D(params, elem.PolyOrder(), tend_flag);
    const std::size_t n = s1.size();
    std::vector<Real> sigma(np_);
    for (std::size_t p2 = 0; p2 < n; ++p2)
        for (std::size_t p1 = 0; p1 < n; ++p1) sigma[p1 + p2 * n] = s1[p1] * s1[p2];
    Build(elem.V(), elem.InvV(), sigma);
}

ModalFilter::ModalFilter(const ElementBase3D& elem, const ModalFilterParams& params_h,
                         const ModalFilterParams& params_v, bool tend_flag)
    : np_(static_cast<std::size_t>(elem.Np())), FilterMat_(np_ * np_)
{
    const auto sh = detail::ExpFilter1D(params_h, elem.PolyOrder_h(), tend_flag);
    const auto sv = detail::ExpFilter1D(params_v, elem.PolyOrder_v(), tend_flag);
    const std::size_t nh = sh.size(), nv = sv.size();
    std::vector<Real> sigma(np_);
    for (std::size_t p3 = 0; p3 < nv; ++p3)
        for (std::size_t p2 = 0; p2 < nh; ++p2)
            for (std::size_t p1 = 0; p1 < nh; ++p1) sigma[p1 + p2 * nh + p3 * nh * nh] = sh[p1] * sh[p2] * sv[p3];
    Build(elem.V(), elem.InvV(), sigma);
}

void ModalFilter::Build(HostView<const Real, 2> V, HostView<const Real, 2> invV, const std::vector<Real>& sigma)
{
    // diag(sigma) invV, then V * that (Fortran: two matmuls).
    std::vector<Real> sinv(np_ * np_);
    for (std::size_t j = 0; j < np_; ++j)
        for (std::size_t i = 0; i < np_; ++i) sinv[i + j * np_] = sigma[i] * invV(i, j);
    common::linalgebra::MatMul(V, HostView<const Real, 2>(sinv.data(), np_, np_), FilterMat_.HostView<2>(np_, np_));
    FilterMat_.UpdateDevice();
}

}  // namespace element
}  // namespace FElib
