/*
 * @par Description
 * Helpers shared by the 1D/2D/3D mesh utilities (meshutil_1d/2d/3d).
 *
 * GenConnectivityFromFaces replaces the face matching of the Fortran
 * MeshUtil*D_genConnectivity. The Fortran version packs the sorted vertex IDs
 * of a face into one 64-bit integer key (in 3D, with the rank of the first two
 * vertices in place of them, so that the key does not overflow).
 * Here the sorted vertex IDs are compared as a tuple,
 * and the matching is otherwise the same (faces with equal vertex sets are
 * neighbors; the other faces keep EToE = ke, EToF = f).
 *
 * FaceNodeMatcher finds the node of the neighboring face at the position of a face
 * node (the minloc of the Fortran MeshUtil*D_BuildInteriorMap). The nodes of two
 * facing faces are usually in the same order, so the node of the same index is
 * tried first, and all the nodes are searched only if it is not at the position;
 * the result is the same as that of the full search.
 *
 * BoundaryFaces, EvalDomainBoundary and AppendPatchBoundary are the steps of the
 * Fortran MeshUtil*D_genPatchBoundaryMap, WidenPatchBoundary is the lateral part of
 * MeshUtil*D_genPatchBoundaryMap_wide, and SetTileMaps the last step (before the
 * periodic boundaries) of MeshUtil*D_buildGlobalMap.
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

using Real = double;
using utility::HostView;

//! @throws std::invalid_argument with the message "who: what" unless cond is true.
void Require(bool cond, const char* who, const char* what);

//! Whether the shape of v is (n0, n1, ...).
template <typename T, int Rank, typename... N>
bool HasShape(const HostView<T, Rank>& v, N... n)
{
    static_assert(sizeof...(N) == Rank, "HasShape: wrong number of extents");
    const std::size_t shape[Rank] = {static_cast<std::size_t>(n)...};
    for (int d = 0; d < Rank; ++d) {
        if (v.extent(d) != shape[d]) return false;
    }
    return true;
}

//! Fills EToE/EToF (Ne, Nfaces) from the vertices of every face.
//! @param face_vertices row-major (Ne*Nfaces, Nfv): the Nfv vertex IDs of face
//!        f of element ke are at row ke + f*Ne (in any order; sorted here).
//! @throws std::invalid_argument on a size mismatch.
void GenConnectivityFromFaces(std::vector<int> face_vertices, int Nfv, HostView<int, 2> EToE, HostView<int, 2> EToF);

//! Finds the nodes of a neighboring face at the positions of the nodes of a face (see above).
class FaceNodeMatcher {
public:
    //! @param Nfp number of the nodes of the face.
    //! @param spacing2 spacing2(i): squared distance between nodes 0 and i of the
    //!        neighboring face. Node 0 is a corner, where the nodes are the closest together.
    template <typename Spacing2>
    FaceNodeMatcher(int Nfp, Spacing2&& spacing2) : Nfp_(Nfp)
    {
        for (int i = 1; i < Nfp; ++i) {
            const Real d = spacing2(i);
            if (i == 1 || d < tol2_) tol2_ = d;
        }
        tol2_ *= 1.0E-6;  // far below half the spacing: no other node can be closer
    }

    //! The node nearest to face node idM (the first one if several are).
    //! @param dist2 dist2(i): squared distance from it to node i of the neighboring face.
    template <typename Dist2>
    int Find(int idM, Dist2&& dist2) const
    {
        if (dist2(idM) < tol2_) return idM;
        int idP = 0;
        Real dmin = dist2(0);
        for (int i = 1; i < Nfp_; ++i) {
            const Real d = dist2(i);
            if (d < dmin) {
                dmin = d;
                idP = i;
            }
        }
        return idP;
    }

private:
    int Nfp_ = 0;
    Real tol2_ = 0.0;
};

//! The element faces on one boundary of a local mesh, in element order.
struct BoundaryFaces {
    std::vector<int> elemIDs, faceIDs;
};

//! Adds face f of element ke to faces if its mean position r is on the boundary at rbc.
//! @param normalized_fac 1 / (length of the domain in this direction).
void EvalDomainBoundary(BoundaryFaces& faces, Real r, Real rbc, int ke, int f, Real normalized_fac);

//! Appends the nodes of the faces to VMapB, and points VMapP (NfpTot, Ne) of these
//! face nodes to their halo nodes Np*Ne + b (b: index in VMapB).
//! @param Fmask (Nfp, number of the faces) volume node of each face node.
//! @param fp_start index of the first node of Fmask in the NfpTot face nodes.
void AppendPatchBoundary(std::vector<int>& VMapB, HostView<int, 2> VMapP, const BoundaryFaces& faces,
                         HostView<const int, 2> Fmask, int fp_start, int Np);

//! VMapB of the lateral boundaries (south, east, north, west) widened to halo_size rows
//! of nodes: each row of Nfp nodes is followed by the next rows toward the inside.
//! @param Nface number of the element faces on each boundary.
//! @param Nnode_h1D number of the nodes of an element along x.
std::vector<int> WidenPatchBoundary(HostView<const int, 1> VMapB, const int (&Nface)[4], int Nfp, int Nnode_h1D,
                                    int halo_size);

//! Sets the tile maps (Nside, Ntile) from the connectivity (Ntile, Nside) of the tiles.
void SetTileMaps(HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                 HostView<const int, 2> EToE, HostView<const int, 2> EToF, HostView<const int, 1> panelID_table);

}  // namespace meshutil
}  // namespace mesh
}  // namespace FElib
