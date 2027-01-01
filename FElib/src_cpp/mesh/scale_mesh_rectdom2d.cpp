#include "scale_mesh_rectdom2d.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "scale_meshutil_2d.hpp"

namespace FElib {
namespace mesh {

MeshRectDom2D::MeshRectDom2D(int NeGX, int NeGY, Real dom_xmin, Real dom_xmax, Real dom_ymin, Real dom_ymax,
                             bool isPeriodicX, bool isPeriodicY, const element::ElementBase2D& refElem,
                             int NLocalMeshPerPrc, int NprcX, int NprcY, int nprocs, int myrank)
    : MeshBase2D(refElem, NLocalMeshPerPrc, nprocs, myrank), NeGX_(NeGX), NeGY_(NeGY), NprcX_(NprcX), NprcY_(NprcY),
      xmin_gl_(dom_xmin), xmax_gl_(dom_xmax), ymin_gl_(dom_ymin), ymax_gl_(dom_ymax), isPeriodicX_(isPeriodicX),
      isPeriodicY_(isPeriodicY)
{
    if (NprcX < 1 || NprcY < 1 || NprcX * NprcY != LocalMeshNumGlobal()) {
        throw std::invalid_argument("MeshRectDom2D: NprcX * NprcY must equal nprocs * NLocalMeshPerPrc");
    }
    if (NeGX < 1 || NeGY < 1 || NeGX % NprcX != 0 || NeGY % NprcY != 0) {
        throw std::invalid_argument("MeshRectDom2D: NeGX, NeGY must be positive and divisible by NprcX, NprcY");
    }
    if (!(dom_xmin < dom_xmax) || !(dom_ymin < dom_ymax)) {
        throw std::invalid_argument("MeshRectDom2D: the domain must satisfy xmin < xmax and ymin < ymax");
    }
    dom_vol_ = (xmax_gl_ - xmin_gl_) * (ymax_gl_ - ymin_gl_);

    // Tile placement (Fortran MeshRectDom2D_assignDomID).
    const int Ntile = LocalMeshNumGlobal();
    std::vector<int> panelID_table(Ntile), pi_table(Ntile), pj_table(Ntile);
    meshutil2d::BuildGlobalMap(TileListMutable(panelID_table), TileListMutable(pi_table), TileListMutable(pj_table),
                               TileMapMutable(tileID_globalMap_), TileMapMutable(tileFaceID_globalMap_),
                               TileMapMutable(tilePanelID_globalMap_), isPeriodicX_, isPeriodicY_, NprcX_, NprcY_);
    SetRankMaps();

    // Local meshes of this process (Fortran MeshRectDom2D_generate / setupLocalDom).
    const Real delx = (dom_xmax - dom_xmin) / NprcX;
    const Real dely = (dom_ymax - dom_ymin) / NprcY;
    lcmesh_list_.reserve(local_mesh_num_);
    for (int n = 0; n < local_mesh_num_; ++n) {
        const int tileID = TileIDOfLocalMesh(n);
        const int i = pi_table[tileID], j = pj_table[tileID];
        RectLocalDomain2D dom;
        dom.tileID = tileID;
        dom.panelID = panelID_table[tileID];
        dom.NeX = NeGX / NprcX;
        dom.NeY = NeGY / NprcY;
        dom.xmin = dom_xmin + i * delx;
        dom.xmax = dom_xmin + (i + 1) * delx;
        dom.ymin = dom_ymin + j * dely;
        dom.ymax = dom_ymin + (j + 1) * dely;
        lcmesh_list_.emplace_back(n, refElem, prc_myrank_, dom);
    }
}

}  // namespace mesh
}  // namespace FElib
