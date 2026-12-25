/*
 * @par Description
 * Helpers shared by the 1D/2D/3D mesh utilities (meshutil_1d/2d/3d).
 *
 * GenConnectivityFromFaces replaces the face matching of the Fortran
 * MeshUtil*D_genConnectivity. The Fortran version packs the sorted vertex IDs
 * of a face into one integer key (in 3D: n1*Nnodes**3 + n2*Nnodes**2 + ...,
 * evaluated in default 32-bit integers, which overflows once a local mesh has
 * more than ~1290 vertices; a 64-bit key would still overflow beyond ~55000).
 * Here the sorted vertex IDs are compared as a tuple, so there is no overflow,
 * and the matching is otherwise the same (faces with equal vertex sets are
 * neighbors; the other faces keep EToE = ke, EToF = f).
 *
 * FaceNodeMatcher finds the node of the neighboring face at the position of a face
 * node (the minloc of the Fortran MeshUtil*D_BuildInteriorMap). The nodes of two
 * facing faces are usually in the same order, so the node of the same index is
 * tried first, and all the nodes are searched only if it is not at the position;
 * the result is the same as that of the full search.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "utility/view.hpp"

namespace FElib {
namespace mesh {
namespace meshutil {

//! Fills EToE/EToF (Ne, Nfaces) from the vertices of every face.
//! @param face_vertices row-major (Ne*Nfaces, nvf): the nvf vertex IDs of face
//!        f of element ke are at row ke + f*Ne (in any order; sorted here).
//! @throws std::invalid_argument on a size mismatch.
void GenConnectivityFromFaces(std::vector<int> face_vertices, int nvf, utility::HostView<int, 2> EToE,
                              utility::HostView<int, 2> EToF);

//! Finds the nodes of a neighboring face at the positions of the nodes of a face (see above).
class FaceNodeMatcher {
public:
    using Real = double;

    //! @param nfp number of the nodes of the face.
    //! @param spacing2 spacing2(i): squared distance between nodes 0 and i of the
    //!        neighboring face. Node 0 is a corner, where the nodes are the closest together.
    template <typename Spacing2>
    FaceNodeMatcher(std::size_t nfp, Spacing2&& spacing2) : nfp_(nfp)
    {
        for (std::size_t i = 1; i < nfp; ++i) {
            const Real d = spacing2(i);
            if (i == 1 || d < tol2_) tol2_ = d;
        }
        tol2_ *= 1.0E-6;  // far below half the spacing: no other node can be closer
    }

    //! The node nearest to face node i (the first one if several are).
    //! @param dist2 dist2(j): squared distance from it to node j of the neighboring face.
    template <typename Dist2>
    std::size_t Find(std::size_t i, Dist2&& dist2) const
    {
        if (dist2(i) < tol2_) return i;
        std::size_t jmin = 0;
        Real dmin = dist2(std::size_t(0));
        for (std::size_t j = 1; j < nfp_; ++j) {
            const Real d = dist2(j);
            if (d < dmin) {
                dmin = d;
                jmin = j;
            }
        }
        return jmin;
    }

private:
    std::size_t nfp_ = 0;
    Real tol2_ = 0.0;
};

}  // namespace meshutil
}  // namespace mesh
}  // namespace FElib
