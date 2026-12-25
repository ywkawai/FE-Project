#include "scale_meshutil_cubedsphere.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>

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
    const std::string who = "meshutil_cubedsphere::BuildGlobalMap: ";
    if (n < 1) throw std::invalid_argument(who + "n must be >= 1");
    const std::size_t ntile = static_cast<std::size_t>(kPanelNum * n * n), nside = tileID_map.extent(0);
    if (panelID_table.extent(0) != ntile || pi_table.extent(0) != ntile || pj_table.extent(0) != ntile) {
        throw std::invalid_argument(who + "the tables must have 6 n^2 entries");
    }
    if (nside != 4 && nside != 6) throw std::invalid_argument(who + "a tile must have 4 or 6 faces");
    for (auto v : {tileID_map, tileFaceID_map, tilePanelID_map, tileFaceReversed_map}) {
        if (v.extent(0) != nside || v.extent(1) != ntile) {
            throw std::invalid_argument(who + "the tile maps must be (Nside, 6 n^2)");
        }
    }

    const auto tile = [n](int i, int j, int panel) { return i + j * n + panel * n * n; };
    for (int panel = 0; panel < kPanelNum; ++panel) {
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) {
                const std::size_t t = static_cast<std::size_t>(tile(i, j, panel));
                panelID_table(t) = panel;
                pi_table(t) = i;
                pj_table(t) = j;
                const int inb[4] = {i, i + 1, i, i - 1}, jnb[4] = {j - 1, j, j + 1, j};
                for (int f = 0; f < 4; ++f) {
                    const std::size_t fs = static_cast<std::size_t>(f);
                    if (inb[f] >= 0 && inb[f] < n && jnb[f] >= 0 && jnb[f] < n) {
                        tileID_map(fs, t) = tile(inb[f], jnb[f], panel);
                        tileFaceID_map(fs, t) = (f + 2) % 4;
                        tilePanelID_map(fs, t) = panel;
                        tileFaceReversed_map(fs, t) = 0;
                        continue;
                    }
                    const PanelEdge e = kPanelEdge[panel][f];
                    int s = (f % 2 == 0) ? i : j;  // position along the edge
                    if (e.reversed) s = n - 1 - s;
                    const int ie[4] = {s, n - 1, s, 0}, je[4] = {0, s, n - 1, s};  // tile s along each face
                    tileID_map(fs, t) = tile(ie[e.faceID], je[e.faceID], e.panelID);
                    tileFaceID_map(fs, t) = e.faceID;
                    tilePanelID_map(fs, t) = e.panelID;
                    tileFaceReversed_map(fs, t) = e.reversed ? 1 : 0;
                }
                for (std::size_t f = 4; f < nside; ++f) {
                    tileID_map(f, t) = static_cast<int>(t);
                    tileFaceID_map(f, t) = static_cast<int>(f);
                    tilePanelID_map(f, t) = panel;
                    tileFaceReversed_map(f, t) = 0;
                }
            }
        }
    }
}

}  // namespace meshutil_cubedsphere
}  // namespace mesh
}  // namespace FElib
