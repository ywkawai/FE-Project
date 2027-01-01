#include "scale_meshutil_cubedsphere.hpp"

#include <stdexcept>
#include <string>

#include "scale_meshutil_common.hpp"

namespace FElib {
namespace mesh {
namespace meshutil_cubedsphere {

namespace {
// Fortran MeshUtilCubedSphere2D_getPanelConnectivity (faces: south, east, north, west)
constexpr PanelEdge kPanelEdge[kPanelNum][4] = {
    {{5, 2, false}, {1, 3, false}, {4, 0, false}, {3, 1, false}},
    {{5, 1, true}, {2, 3, false}, {4, 1, false}, {0, 1, false}},
    {{5, 0, true}, {3, 3, false}, {4, 2, true}, {1, 1, false}},
    {{5, 3, false}, {0, 3, false}, {4, 3, true}, {2, 1, false}},
    {{0, 2, false}, {1, 2, false}, {2, 2, true}, {3, 2, true}},
    {{2, 0, true}, {1, 0, true}, {0, 0, false}, {3, 0, false}},
};
}  // namespace

PanelEdge GetPanelEdge(int panelID, int faceID)
{
    if (panelID < 0 || panelID >= kPanelNum || faceID < 0 || faceID >= 4) {
        throw std::out_of_range("meshutil_cubedsphere::GetPanelEdge: panelID must be 0-5 and faceID 0-3");
    }
    return kPanelEdge[panelID][faceID];
}

int TileNumPerSide(int ntile)
{
    int n = 1;
    while (kPanelNum * n * n < ntile) ++n;
    if (kPanelNum * n * n != ntile) {
        throw std::invalid_argument("cubed sphere: the number of tiles (nprocs * NLocalMeshPerPrc) must be 6 * n^2: " +
                                    std::to_string(ntile));
    }
    return n;
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                    HostView<int, 2> tileFaceReversed_map, int n)
{
    const char* who = "meshutil_cubedsphere::BuildGlobalMap";
    meshutil::Require(n >= 1, who, "n must be >= 1");
    const int Ntile = kPanelNum * n * n, Nside = tileID_map.extent(0);
    for (auto table : {panelID_table, pi_table, pj_table}) {
        meshutil::Require(meshutil::HasShape(table, Ntile), who, "the tables must have 6 n^2 entries");
    }
    meshutil::Require(Nside == 4 || Nside == 6, who, "a tile must have 4 or 6 faces");
    for (auto map : {tileID_map, tileFaceID_map, tilePanelID_map, tileFaceReversed_map}) {
        meshutil::Require(meshutil::HasShape(map, Nside, Ntile), who, "the tile maps must be (Nside, 6 n^2)");
    }

    const auto tile = [n](int i, int j, int panel) { return i + j * n + panel * n * n; };
    // Sets the neighbor of face f of a tile.
    const auto connect = [&](int tileID, int f, int tileID_R, const PanelEdge& e) {
        tileID_map(f, tileID) = tileID_R;
        tileFaceID_map(f, tileID) = e.faceID;
        tilePanelID_map(f, tileID) = e.panelID;
        tileFaceReversed_map(f, tileID) = e.reversed ? 1 : 0;
    };
    for (int tileID = 0; tileID < Ntile; ++tileID) {
        const int i = tileID % n, j = tileID / n % n, panel = tileID / (n * n);
        panelID_table(tileID) = panel;
        pi_table(tileID) = i;
        pj_table(tileID) = j;

        const int inb[4] = {i, i + 1, i, i - 1}, jnb[4] = {j - 1, j, j + 1, j};
        for (int f = 0; f < 4; ++f) {
            if (inb[f] >= 0 && inb[f] < n && jnb[f] >= 0 && jnb[f] < n) {  // on the same panel
                connect(tileID, f, tile(inb[f], jnb[f], panel), {panel, (f + 2) % 4, false});
                continue;
            }
            const PanelEdge e = kPanelEdge[panel][f];
            int s = (f % 2 == 0) ? i : j;  // position along the edge
            if (e.reversed) s = n - 1 - s;
            const int ie[4] = {s, n - 1, s, 0}, je[4] = {0, s, n - 1, s};  // tile s along each face
            connect(tileID, f, tile(ie[e.faceID], je[e.faceID], e.panelID), e);
        }
        for (int f = 4; f < Nside; ++f) connect(tileID, f, tileID, {panel, f, false});  // bottom and top
    }
}

}  // namespace meshutil_cubedsphere
}  // namespace mesh
}  // namespace FElib
