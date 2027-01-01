/*
 * @par Description
 * Placement of the tiles of a cubed-sphere mesh. Ported from
 * MeshUtilCubedSphere{2D,3D}_buildGlobalMap in
 * FElib/src/mesh/scale_meshutil_cubedsphere{2d,3d}.F90; the generation of a local
 * mesh is the same as for a rectangle or a box (meshutil2d, meshutil3d).
 *
 * All IDs are 0-based. Panels 0-3 are around the equator (eastward), 4 is at the
 * north pole and 5 at the south pole (common/scale_cubedsphere_coord_cnv.hpp).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "utility/view.hpp"

namespace FElib {
namespace mesh {
namespace meshutil_cubedsphere {

using utility::HostView;

constexpr int kPanelNum = 6;

//! The panel edge beyond lateral face f (0: south, 1: east, 2: north, 3: west) of a panel.
struct PanelEdge {
    int panelID;   //!< neighbor panel
    int faceID;    //!< its face
    bool reversed; //!< whether the coordinates along the edge run in opposite directions on the two panels
};

//! @throws std::out_of_range unless panelID is in [0, 6) and faceID in [0, 4).
PanelEdge GetPanelEdge(int panelID, int faceID);

//! Number of tiles along a side of a panel for ntile tiles in total.
//! @throws std::invalid_argument unless ntile = 6 * n^2.
int TileNumPerSide(int ntile);

//! Placement of the tiles, n x n on each panel (tile t = i + j*n + panel*n^2).
//! @param panelID_table, pi_table, pj_table (Ntile = 6 n^2) panel and position on it of each tile (out).
//! @param tileID_map, tileFaceID_map, tilePanelID_map, tileFaceReversed_map
//!        (Nside, Ntile) neighbor tile, its face, its panel, and 1 if the
//!        coordinates along the face run in opposite directions, else 0 (Fortran:
//!        a negative face ID) (out). Nside is 4 (2D) or 6 (3D, with one layer of
//!        tiles: the bottom and top faces 4, 5 face themselves).
//! @throws std::invalid_argument on a size mismatch.
void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                    HostView<int, 2> tileFaceReversed_map, int n);

}  // namespace meshutil_cubedsphere
}  // namespace mesh
}  // namespace FElib
