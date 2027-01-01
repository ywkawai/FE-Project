/*
 * @par Description
 * Modal filters of the 1D/2D/3D elements: the matrix
 *     FilterMat = V diag(sigma) invV       (Np, Np)
 * damping the higher Legendre modes of the nodal values in an element.
 * Ported from FElib/src/element/scale_element_modalfilter.F90.
 *
 * The filter function of a 1D mode p (polynomial order P, eta = p / P) is
 *     sigma(p) = 1                                                if p = 0 or eta <= etac,
 *     sigma(p) = exp(-alpha * ((eta - etac) / (1 - etac))^order)  otherwise;
 * with tend_flag = true, the exponent itself is returned and the unfiltered
 * modes get 0 (the filter as a tendency):
 *     sigma(p) = 0                                                if p = 0 or eta <= etac,
 *     sigma(p) = -alpha * ((eta - etac) / (1 - etac))^order       otherwise.
 * A 2D/3D mode (p1, p2[, p3]) gets the product of the 1D values; the hexahedral
 * element has separate parameters for the horizontal (p1, p2) and vertical (p3)
 * directions.
 *
 * The matrix is kept on the host and the device (like the element arrays).
 * The 3D filter operators for the batched application (tensor-product and
 * general) are in scale_element_operation.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "scale_element_base.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace element {

//! Parameters of the exponential filter function (Fortran: MF_ETAC, MF_ALPHA, MF_ORDER).
//! There are no defaults here; those of the dynamics driver (2/3, 36, 16) belong to its namelist.
struct ModalFilterParams {
    Real etac;   //!< cutoff: the modes with p / P <= etac are not filtered
    Real alpha;  //!< strength
    int order;   //!< order of the filter function
};

class ModalFilter {
public:
    //! Line element (any ElementBase1D).
    ModalFilter(const ElementBase1D& elem, const ModalFilterParams& params, bool tend_flag = false);
    //! Quadrilateral element (any ElementBase2D): the same parameters in both directions.
    ModalFilter(const ElementBase2D& elem, const ModalFilterParams& params, bool tend_flag = false);
    //! Hexahedral element (any ElementBase3D): horizontal and vertical parameters.
    ModalFilter(const ElementBase3D& elem, const ModalFilterParams& params_h, const ModalFilterParams& params_v,
                bool tend_flag = false);

    std::size_t Np() const noexcept { return np_; }
    //! (Np, Np)
    HostView<const Real, 2> FilterMat() const { return FilterMat_.HostView<2>(np_, np_); }
    DeviceView<const Real, 2> FilterMatDevice() const { return FilterMat_.DeviceView<2>(np_, np_); }

private:
    //! FilterMat = V diag(sigma) invV, then copies it to the device.
    void Build(HostView<const Real, 2> V, HostView<const Real, 2> invV, const std::vector<Real>& sigma);

    std::size_t np_ = 0;
    utility::DualArray<Real> FilterMat_;
};

namespace detail {
//! sigma(p), p = 0..poly_order, of the 1D filter function above (Fortran: get_exp_filter).
std::vector<Real> ExpFilter1D(const ModalFilterParams& params, int poly_order, bool tend_flag);
}  // namespace detail

}  // namespace element
}  // namespace FElib
