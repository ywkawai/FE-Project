/*
 * @par Description
 * A quadrilateral finite element: the tensor product of the 1D LGL nodes in
 * two directions. Ported from FElib/src/element/scale_element_quadrilateral.F90.
 *
 * Node n = i + j*Nfp (i, j in [0, Nfp)) is at (x1, x2) = (pts(i), pts(j)).
 * Faces (counter-clockwise from the bottom): 0: x2 = -1, 1: x1 = +1,
 * 2: x2 = +1, 3: x1 = -1; on each face the nodes are ordered by increasing
 * i (faces 0, 2) or j (faces 1, 3).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "scale_element_base.hpp"

namespace FElib {
namespace element {

namespace detail {
class Lgl1D;
}

class QuadrilateralElement : public ElementBase2D {
public:
    //! @param elem_order polynomial order in each direction (Np = (elem_order + 1)^2).
    //! @param lumped_mass_mat_flag if true, use the diagonal (LGL-quadrature) mass matrix.
    //! @throws std::invalid_argument if elem_order < 1.
    QuadrilateralElement(int elem_order, bool lumped_mass_mat_flag);

    //! Result of GenIntGaussLegendreIntrpMat: a matrix interpolating nodal
    //! values onto the interp_poly_order^2 Gauss-Legendre points, plus those
    //! points and their integration weights (always returned; optional in
    //! Fortran). Point n_ = p1_ + p2_*interp_poly_order.
    struct IntrpResult {
        std::vector<Real> matrix;   //!< (interp_poly_order^2, Np), column-major
        std::vector<Real> weights;  //!< (interp_poly_order^2)
        std::vector<Real> x;        //!< (interp_poly_order^2)
        std::vector<Real> y;        //!< (interp_poly_order^2)
    };

    //! @throws std::invalid_argument if interp_poly_order < 1.
    IntrpResult GenIntGaussLegendreIntrpMat(int interp_poly_order) const;

private:
    void ConstructElement();
    //! Steps of ConstructElement (Fortran: construct_Element)
    void SetFmask();
    //! x1, x2, V, invV, Dx1, Dx2 and IntWeightLgl
    void SetCoordAndMatrices(const detail::Lgl1D& lgl);
    void SetLiftMat(const detail::Lgl1D& lgl);
};

}  // namespace element
}  // namespace FElib
