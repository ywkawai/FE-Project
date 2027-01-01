/*
 * @par Description
 * Utilities to generate a 2D mesh of quadrilaterals. Ported from
 * FElib/src/mesh/scale_meshutil_2d.F90.
 *
 * All index values are 0-based (see scale_localmesh_base.hpp). The vertices
 * of an element are numbered 0: (i, j), 1: (i+1, j), 2: (i, j+1),
 * 3: (i+1, j+1), and its faces 0: south (v0, v1), 1: east (v1, v3),
 * 2: north (v3, v2), 3: west (v2, v0), as in Fortran.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace mesh {
namespace meshutil2d {

using element::Real;
using utility::HostView;

//! Vertices and elements of the rectangle [xmin, xmax] x [ymin, ymax] with
//! Ke_x x Ke_y elements; vertex n = i + j*(Ke_x+1), element ke = i + j*Ke_x.
//! @param pos_v ((Ke_x+1)*(Ke_y+1), 2) vertex coordinates (out).
//! @param EToV (Ke_x*Ke_y, 4) vertex IDs of each element (out).
//! @throws std::invalid_argument on a size mismatch.
void GenRectDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, int Ke_x, Real xmin, Real xmax, int Ke_y,
                   Real ymin, Real ymax);

//! Element-to-element and element-to-face connectivity (Ne, 4) from EToV (Ne, 4).
//! A face on no other element keeps EToE = ke, EToF = f.
//! @throws std::invalid_argument on a size mismatch.
void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV);

//! Maps of the face nodes (NfpTot, Ne) to the volume nodes (VMapM, VMapP) and
//! to the face nodes (MapM, MapP) of their own and neighbor sides. Each face
//! node is matched with the nearest node of the neighbor face (the first one
//! if several are equally near, as Fortran's minloc). Faces on the boundary of
//! the local mesh are their own neighbors until GenPatchBoundaryMap points
//! them to the halo.
//! @param pos_en (Np, Ne, 2) node coordinates. @param Fmask (Nfp, 4) of the reference element.
//! @throws std::invalid_argument on a size mismatch.
void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const int, 2> EToE, HostView<const int, 2> EToF,
                      HostView<const int, 2> Fmask);

//! Points the face nodes on the boundary of the local mesh [xmin, xmax] x
//! [ymin, ymax] to the halo (VMapP = Np*Ne + b) and returns VMapB. The
//! boundaries come in the order south (y = ymin), east (x = xmax), north
//! (y = ymax), west (x = xmin), each in element order.
//! @throws std::invalid_argument on a size mismatch or an empty extent.
std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     Real ymin, Real ymax, HostView<const int, 2> Fmask);

//! VMapB of a NeX x NeY local mesh widened to halo_size rows of nodes inward
//! (the Fortran MeshUtil2D_genPatchBoundaryMap_wide; for the communication layer).
//! For each boundary face node, the halo_size nodes toward the inside follow
//! one another: south +ph*Nfp, east -ph, north -ph*Nfp, west +ph.
//! @throws std::invalid_argument unless VMapB.size() == 2*(NeX+NeY)*Nfp and 1 <= halo_size <= Nfp.
std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size, int NeX, int NeY, int Nfp);

//! Placement of the Ne_x x Ne_y tiles (tile t = i + j*Ne_x) of the global
//! rectangular domain.
//! @param panelID_table (Ntile) panel of each tile (always 0).
//! @param pi_table, pj_table (Ntile) position of each tile (0-based).
//! @param tileID_map, tileFaceID_map, tilePanelID_map (4, Ntile): neighbor
//!        tile, its face and its panel across each face of each tile; a tile
//!        on the boundary of a non-periodic direction faces itself.
//! @throws std::invalid_argument on a size mismatch (Ntile must be Ne_x*Ne_y).
void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                    bool isPeriodicX, bool isPeriodicY, int Ne_x, int Ne_y);

}  // namespace meshutil2d
}  // namespace mesh
}  // namespace FElib
