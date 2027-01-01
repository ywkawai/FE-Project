#include "scale_mesh_cubedspheredom3d.hpp"

#include <cstddef>
#include <vector>

#include "scale_meshutil_cubedsphere.hpp"

namespace FElib {
namespace mesh {

MeshCubedSphereDom3D::MeshCubedSphereDom3D(int NeGX, int NeGY, int NeGZ, Real RPlanet, Real dom_zmin, Real dom_zmax,
                                           const element::ElementBase3D& refElem, int NLocalMeshPerPrc, int nprocs,
                                           int myrank, const std::vector<Real>& FZ)
    : MeshBase3D(refElem, NLocalMeshPerPrc, nprocs, myrank), zmin_gl_(dom_zmin), zmax_gl_(dom_zmax),
      FZ_(MakeFZ(NeGZ, dom_zmin, dom_zmax, FZ)), refElem2D_(refElem.PolyOrder_h(), refElem.IsLumpedMatrix()),
      // Checks NeGX, NeGY, RPlanet and the number of tiles.
      mesh2D_(NeGX, NeGY, RPlanet, refElem2D_, NLocalMeshPerPrc, nprocs, myrank)
{
    dom_vol_ = mesh2D_.DomVol() * (dom_zmax - dom_zmin);

    SetDimInfo(kDimTypeID_X, "x", "1", "X-coordinate");
    SetDimInfo(kDimTypeID_Y, "y", "1", "Y-coordinate");
    SetDimInfo(kDimTypeID_Z, "z", "m", "Z-coordinate");
    SetDimInfo(kDimTypeID_XYZ, "xyz", "1", "XYZ-coordinate");
    SetDimInfo(kDimTypeID_ZT, "zt", "1", "XYZ-coordinate");
    SetDimInfo(kDimTypeID_XYZT, "xyzt", "1", "XYZ-coordinate");

    // Tile placement (Fortran MeshCubedSphereDom3D_assignDomID); NprcZ = 1.
    const int Ntile = LocalMeshNumGlobal();
    std::vector<int> panelID_table(Ntile), pi_table(Ntile), pj_table(Ntile);
    meshutil_cubedsphere::BuildGlobalMap(
        TileListMutable(panelID_table), TileListMutable(pi_table), TileListMutable(pj_table),
        TileMapMutable(tileID_globalMap_), TileMapMutable(tileFaceID_globalMap_),
        TileMapMutable(tilePanelID_globalMap_), TileMapMutable(tileFaceReversed_globalMap_), mesh2D_.NprcX());
    SetRankMaps();

    // Local meshes of this process, on the tiles of the 2D local meshes.
    lcmesh_list_.reserve(local_mesh_num_);
    for (int n = 0; n < local_mesh_num_; ++n) {
        const LocalMesh2D& lc2D = mesh2D_.LocalMesh(n);
        CubeLocalDomain3D dom;
        dom.tileID = lc2D.TileID();
        dom.panelID = lc2D.PanelID();
        dom.NeX = lc2D.NeX();
        dom.NeY = lc2D.NeY();
        dom.xmin = lc2D.xmin();
        dom.xmax = lc2D.xmax();
        dom.ymin = lc2D.ymin();
        dom.ymax = lc2D.ymax();
        dom.FZ = FZ_;
        lcmesh_list_.emplace_back(n, refElem, prc_myrank_, dom, &lc2D);
        lcmesh_list_.back().SetHorizontalMetrics();
    }
}

}  // namespace mesh
}  // namespace FElib
