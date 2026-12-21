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
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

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

}  // namespace meshutil
}  // namespace mesh
}  // namespace FElib
