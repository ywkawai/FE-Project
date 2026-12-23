/*
 * @par Description
 * Utilities to generate a 1D mesh. Ported from FElib/src/mesh/scale_meshutil_1d.F90.
 *
 * All index values are 0-based (see scale_localmesh_base.hpp). Arrays keep
 * the Fortran shapes, except that the face-node arrays (VMapM, ...) are
 * (NfpTot, Ne) as in LocalMeshBase (the Fortran routine sees them as
 * (Nfp, Nfaces, Ne), the same memory).
 *
 * Not ported: MeshUtil1D_genPeriodicBoundaryMap (not called anywhere in
 * FElib or the models; periodicity is handled through the halo by the
 * communication layer).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace mesh {
namespace meshutil1d {

using element::Real;
using utility::HostView;

//! Vertices and elements of a line [xmin, xmax] with Ne = EToV.extent(0) elements.
//! @param pos_v (Ne+1, 1) vertex coordinates (out).
//! @param EToV (Ne, 2) vertex IDs of each element (out): (ke, ke+1).
//! @param Fx (Ne+1) coordinates of the element boundaries, or empty for a uniform mesh.
//! @throws std::invalid_argument on a size mismatch.
void GenLineDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, Real xmin, Real xmax,
                   HostView<const Real, 1> Fx = {});

//! Element-to-element and element-to-face connectivity (Ne, 2) from EToV (Ne, 2).
//! A face on no other element keeps EToE = ke, EToF = f.
//! @throws std::invalid_argument on a size mismatch.
void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV);

//! Maps of the face nodes (NfpTot, Ne) to the volume nodes (VMapM, VMapP) and
//! to the face nodes (MapM, MapP) of their own and neighbor sides. Face nodes
//! are matched by position (squared distance / squared element length < 1e-14);
//! a face node without a match keeps VMapP = -1 (MapP = MapM). Faces on the
//! boundary of the local mesh are their own neighbors (VMapP = VMapM) until
//! GenPatchBoundaryMap points them to the halo.
//! @param pos_en (Np, Ne, 1) node coordinates; pos_ev (Nv, 1) vertex coordinates.
//! @param Fmask (Nfp, Nfaces) of the reference element.
//! @throws std::invalid_argument on a size mismatch.
void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const Real, 2> pos_ev, HostView<const int, 2> EToE,
                      HostView<const int, 2> EToF, HostView<const int, 2> EToV, HostView<const int, 2> Fmask);

//! Points the face nodes on the boundary of the local mesh [xmin, xmax] to the
//! halo: VMapP = Np*Ne + b, and returns VMapB (VMapB(b) = the volume node of
//! that face node). The nodes at xmin come first, then those at xmax, each in
//! element order.
//! @throws std::invalid_argument on a size mismatch or if xmax == xmin.
std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     HostView<const int, 2> Fmask);

//! VMapB widened to halo_size nodes inward from each end (the Fortran
//! MeshUtil1D_genPatchBoundaryMap_wide; for the communication layer):
//! out(ph) = VMapB(0) + ph, out(halo_size + ph) = VMapB(1) - ph.
//! @throws std::invalid_argument unless VMapB.size() == 2 and 1 <= halo_size <= Np.
std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size, int Np);

//! Placement of the Ntile tiles (local meshes) of the global 1D domain.
//! The two ends of the global domain share one vertex ID, so the last tile is
//! the neighbor of the first (the global map is always periodic, as in Fortran).
//! @param panelID_table (Ntile) panel of each tile (always 0).
//! @param pi_table (Ntile) position of each tile in the x direction (0-based).
//! @param tileID_map, tileFaceID_map, tilePanelID_map (2, Ntile): neighbor tile,
//!        its face and its panel across each face of each tile.
//! @throws std::invalid_argument on a size mismatch.
void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 2> tileID_map,
                    HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map);

}  // namespace meshutil1d
}  // namespace mesh
}  // namespace FElib
