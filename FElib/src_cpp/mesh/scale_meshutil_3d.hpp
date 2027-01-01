/*
 * @par Description
 * Utilities to generate a 3D mesh of hexahedra. Ported from
 * FElib/src/mesh/scale_meshutil_3d.F90.
 *
 * All index values are 0-based (see scale_localmesh_base.hpp). The vertices
 * of an element are numbered 0: (i, j, k), 1: (i+1, j, k), 2: (i, j+1, k),
 * 3: (i+1, j+1, k), and 4-7 likewise at k+1; its faces are the four lateral
 * ("horizontal") faces 0: south (y = ymin side), 1: east, 2: north, 3: west,
 * then the two "vertical" faces 4: bottom, 5: top, as in Fortran. The face
 * nodes of an element are the Nfp_h nodes of each lateral face, then the Nfp_v
 * nodes of the bottom and top faces (NfpTot = 4*Nfp_h + 2*Nfp_v).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace mesh {
namespace meshutil3d {

using element::Real;
using utility::HostView;

//! Vertices and elements of the box [xmin, xmax] x [ymin, ymax] x [zmin, zmax]
//! with Ke_x x Ke_y x Ke_z elements; vertex n = i + j*NvX + k*NvX*NvY,
//! element ke = i + j*Ke_x + k*Ke_x*Ke_y.
//! @param pos_v ((Ke_x+1)*(Ke_y+1)*(Ke_z+1), 3) vertex coordinates (out).
//! @param EToV (Ke_x*Ke_y*Ke_z, 8) vertex IDs of each element (out).
//! @param Fz (Ke_z+1) z of the vertex levels; empty: uniform in [zmin, zmax].
//! @throws std::invalid_argument on a size mismatch.
void GenCubeDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, int Ke_x, Real xmin, Real xmax, int Ke_y,
                   Real ymin, Real ymax, int Ke_z, Real zmin, Real zmax, HostView<const Real, 1> Fz = {});

//! Element-to-element and element-to-face connectivity (Ne, 6) from EToV (Ne, 8).
//! A face on no other element keeps EToE = ke, EToF = f.
//! @throws std::invalid_argument on a size mismatch.
void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV);

//! Maps of the face nodes (NfpTot, Ne) to the volume nodes (VMapM, VMapP) and
//! to the face nodes (MapM, MapP) of their own and neighbor sides. Each face
//! node is matched with the nearest node of the neighbor face (the first one
//! if several are equally near, as Fortran's minloc). Faces on the boundary of
//! the local mesh are their own neighbors until GenPatchBoundaryMap points
//! them to the halo.
//! @param pos_en (Np, Ne, 3) node coordinates.
//! @param Fmask_h (Nfp_h, 4), Fmask_v (Nfp_v, 2) of the reference element.
//! @throws std::invalid_argument on a size mismatch.
void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const int, 2> EToE, HostView<const int, 2> EToF,
                      HostView<const int, 2> Fmask_h, HostView<const int, 2> Fmask_v);

//! Points the face nodes on the boundary of the local mesh to the halo
//! (VMapP = Np*Ne + b) and returns VMapB. The boundaries come in the order
//! south (y = ymin), east (x = xmax), north (y = ymax), west (x = xmin),
//! bottom (z = zmin), top (z = zmax), each in element order (so the lateral
//! ones go i (or j) fastest, then k; the bottom and top ones i, then j).
//! @throws std::invalid_argument on a size mismatch or an empty extent.
std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     Real ymin, Real ymax, Real zmin, Real zmax, HostView<const int, 2> Fmask_h,
                                     HostView<const int, 2> Fmask_v);

//! VMapB of a NeX x NeY x NeZ local mesh widened to halo_size_h rows of nodes
//! inward across the lateral boundaries (the Fortran
//! MeshUtil3D_genPatchBoundaryMap_wide; for the communication layer). For each
//! lateral boundary face node, the halo_size_h nodes toward the inside follow
//! one another: south +ph*Nnode_h1D, east -ph, north -ph*Nnode_h1D, west +ph.
//! The bottom and top parts are copied (halo_size_v must be 1).
//! @throws std::invalid_argument unless VMapB has 2*(NeX+NeY)*NeZ*Nfp_h + 2*NeX*NeY*Nfp_v
//!         entries, 1 <= halo_size_h <= Nnode_h1D and halo_size_v == 1.
std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size_h, int halo_size_v, int NeX,
                                         int NeY, int NeZ, int Nfp_h, int Nfp_v, int Nnode_h1D);

//! Placement of the Ne_x x Ne_y x Ne_z tiles (tile t = i + j*Ne_x + k*Ne_x*Ne_y)
//! of the global box domain.
//! @param panelID_table (Ntile) panel of each tile (always 0).
//! @param pi_table, pj_table, pk_table (Ntile) position of each tile (0-based).
//! @param tileID_map, tileFaceID_map, tilePanelID_map (6, Ntile): neighbor
//!        tile, its face and its panel across each face of each tile; a tile
//!        on the boundary of a non-periodic direction faces itself.
//! @throws std::invalid_argument on a size mismatch (Ntile must be Ne_x*Ne_y*Ne_z).
void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 1> pk_table, HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map,
                    HostView<int, 2> tilePanelID_map, bool isPeriodicX, bool isPeriodicY, bool isPeriodicZ, int Ne_x,
                    int Ne_y, int Ne_z);

}  // namespace meshutil3d
}  // namespace mesh
}  // namespace FElib
