/*
 * @par Description
 * A hexahedral finite element: the tensor product of the 1D LGL nodes of
 * order PolyOrder_h in the two horizontal directions and PolyOrder_v in the
 * vertical one. Ported from FElib/src/element/scale_element_hexahedral.F90.
 *
 * Node n = i + j*Nnode_h1D + k*Nnode_h1D^2 is at (pts_h(i), pts_h(j), pts_v(k)).
 * Horizontal (lateral) faces, as the edges of QuadrilateralElement:
 *   0: x2 = -1, 1: x1 = +1, 2: x2 = +1, 3: x1 = -1; the nodes of a face are
 *   ordered with the horizontal index (i or j) fastest, then k.
 * Vertical faces: 4: x3 = -1 (bottom), 5: x3 = +1 (top); the nodes are
 *   ordered i fastest, then j.
 * The face nodes are numbered in this face order, from 0 to NfpTot - 1.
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

class HexahedralElement : public ElementBase3D {
public:
    //! @param elem_order_h polynomial order in the horizontal directions.
    //! @param elem_order_v polynomial order in the vertical direction.
    //! @param lumped_mass_mat_flag if true, use the diagonal (LGL-quadrature) mass matrix.
    //! @throws std::invalid_argument if elem_order_h < 1 or elem_order_v < 1.
    HexahedralElement(int elem_order_h, int elem_order_v, bool lumped_mass_mat_flag);

    //! Result of GenIntGaussLegendreIntrpMat: a matrix interpolating nodal
    //! values onto the interp_poly_order^3 Gauss-Legendre points, plus those
    //! points and their integration weights (always returned; optional in
    //! Fortran). Point n_ = p1_ + p2_*m + p3_*m^2 (m = interp_poly_order).
    struct IntrpResult {
        std::vector<Real> matrix;   //!< (interp_poly_order^3, Np), column-major
        std::vector<Real> weights;  //!< (interp_poly_order^3)
        std::vector<Real> x;        //!< (interp_poly_order^3)
        std::vector<Real> y;        //!< (interp_poly_order^3)
        std::vector<Real> z;        //!< (interp_poly_order^3)
    };

    //! @throws std::invalid_argument if interp_poly_order < 1.
    IntrpResult GenIntGaussLegendreIntrpMat(int interp_poly_order) const;

private:
    void ConstructElement();
    //! Steps of ConstructElement (Fortran: construct_Element)
    void SetNodeIndices();  //!< Fmask_h, Fmask_v, Colmask, Hslice, IndexH2Dto3D, IndexH2Dto3D_bnd, IndexZ1Dto3D
    //! x1, x2, x3, V, invV, Dx1, Dx2, Dx3 and IntWeightLgl
    void SetCoordAndMatrices(const detail::Lgl1D& lgl_h, const detail::Lgl1D& lgl_v);
    void SetLiftMat(const detail::Lgl1D& lgl_h, const detail::Lgl1D& lgl_v);
};

}  // namespace element
}  // namespace FElib
