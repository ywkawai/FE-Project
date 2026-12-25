#include "scale_mesh_cubedom3d.hpp"

#include <cstddef>
#include <vector>

#include "scale_meshutil_3d.hpp"

namespace FElib {
namespace mesh {

MeshCubeDom3D::MeshCubeDom3D(int NeGX, int NeGY, int NeGZ, Real dom_xmin, Real dom_xmax, Real dom_ymin,
                             Real dom_ymax, Real dom_zmin, Real dom_zmax, bool isPeriodicX, bool isPeriodicY,
                             bool isPeriodicZ, const element::ElementBase3D& refElem, int NLocalMeshPerPrc, int NprcX,
                             int NprcY, int nprocs, int myrank, const std::vector<Real>& FZ)
    : MeshBase3D(refElem, NLocalMeshPerPrc, nprocs, myrank), NeGX_(NeGX), NeGY_(NeGY), NeGZ_(NeGZ), NprcX_(NprcX),
      NprcY_(NprcY), xmin_gl_(dom_xmin), xmax_gl_(dom_xmax), ymin_gl_(dom_ymin), ymax_gl_(dom_ymax),
      zmin_gl_(dom_zmin), zmax_gl_(dom_zmax), isPeriodicX_(isPeriodicX), isPeriodicY_(isPeriodicY),
      isPeriodicZ_(isPeriodicZ),
      FZ_(MakeFZ(NeGZ, dom_zmin, dom_zmax, FZ)), refElem2D_(refElem.PolyOrder_h(), refElem.IsLumpedMatrix()),
      // Checks NprcX, NprcY, NeGX, NeGY and the horizontal extent.
      mesh2D_(NeGX, NeGY, dom_xmin, dom_xmax, dom_ymin, dom_ymax, isPeriodicX, isPeriodicY, refElem2D_,
              NLocalMeshPerPrc, NprcX, NprcY, nprocs, myrank)
{
    dom_vol_ = (xmax_gl_ - xmin_gl_) * (ymax_gl_ - ymin_gl_) * (zmax_gl_ - zmin_gl_);

    // Tile placement (Fortran MesshCubeDom3D_assignDomID); NprcZ = 1.
    const int ntile = LocalMeshNumGlobal();
    const std::size_t nt = static_cast<std::size_t>(ntile);
    std::vector<int> panelID_table(nt), pi_table(nt), pj_table(nt), pk_table(nt);
    meshutil3d::BuildGlobalMap(HostView<int, 1>(panelID_table.data(), ntile), HostView<int, 1>(pi_table.data(), ntile),
                               HostView<int, 1>(pj_table.data(), ntile), HostView<int, 1>(pk_table.data(), ntile),
                               TileMapMutable(tileID_globalMap_), TileMapMutable(tileFaceID_globalMap_),
                               TileMapMutable(tilePanelID_globalMap_), isPeriodicX_, isPeriodicY_, isPeriodicZ_,
                               NprcX_, NprcY_, 1);
    SetRankMaps();

    // Local meshes of this process (Fortran MeshCubeDom3D_generate / setupLocalDom).
    const Real delx = (dom_xmax - dom_xmin) / static_cast<Real>(NprcX);
    const Real dely = (dom_ymax - dom_ymin) / static_cast<Real>(NprcY);
    lcmesh_list_.reserve(static_cast<std::size_t>(local_mesh_num_));
    for (int n = 0; n < local_mesh_num_; ++n) {
        const int tileID = n + prc_myrank_ * local_mesh_num_;
        const std::size_t t = static_cast<std::size_t>(tileID);
        CubeLocalDomain3D dom;
        dom.tileID = tileID;
        dom.panelID = panelID_table[t];
        dom.NeX = NeGX / NprcX;
        dom.NeY = NeGY / NprcY;
        dom.xmin = dom_xmin + pi_table[t] * delx;
        dom.xmax = dom_xmin + (pi_table[t] + 1) * delx;
        dom.ymin = dom_ymin + pj_table[t] * dely;
        dom.ymax = dom_ymin + (pj_table[t] + 1) * dely;
        dom.FZ = FZ_;  // pk = 0 and NeZ = NeGZ (NprcZ = 1)
        // The 2D mesh has the same tiles, so its local mesh n is on tile tileID too.
        lcmesh_list_.emplace_back(n, refElem, prc_myrank_, dom, &mesh2D_.LocalMesh(n));
    }
}

}  // namespace mesh
}  // namespace FElib
