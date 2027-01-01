#include "scale_element_lgl1d.hpp"

#include <stdexcept>

#include "scale_polynomial.hpp"

namespace FElib {
namespace element {
namespace detail {

Lgl1D::Lgl1D(int order) : order_(order), n_(0)
{
    using namespace common::polynomial;

    if (order < 1) {
        throw std::invalid_argument("Lgl1D: order must be >= 1");
    }
    n_ = order + 1;

    pts_ = GenGaussLobattoPt(order);
    w_ = GenGaussLobattoPtIntWeight(order);
    P_ = GenLegendrePoly(order, Pts());
    // Fortran also computes polynomial_genDLegendrePoly here (DP1D_ori), but
    // never reads it; that dead computation is not reproduced.
    DLagr_ = GenDLagrangePoly_lglpt(order, Pts());

    V_.resize(n_ * n_);
    HostView<Real, 2> V(V_.data(), n_, n_);
    const auto P = this->P();
    for (int p = 0; p <= order; ++p) {
        for (int i = 0; i <= order; ++i) V(i, p) = P(i, p) * LegendreNormFac(p);
    }
}

}  // namespace detail
}  // namespace element
}  // namespace FElib
