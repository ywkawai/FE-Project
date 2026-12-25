#include "scale_mesh_cubedspheredom2d.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "common/scale_const.hpp"
#include "scale_meshutil_cubedsphere.hpp"

namespace FElib {
namespace mesh {

MeshCubedSphereDom2D::MeshCubedSphereDom2D(int NeGX, int NeGY, Real RPlanet, const element::ElementBase2D& refElem,
                                           int NLocalMeshPerPrc, int nprocs, int myrank)
    : MeshBase2D(refElem, NLocalMeshPerPrc, nprocs, myrank), NeGX_(NeGX), NeGY_(NeGY),
      Nprc1D_(meshutil_cubedsphere::TileNumPerSide(LocalMeshNumGlobal())), RPlanet_(RPlanet),
      xmin_gl_(-0.25 * common::Const().PI), xmax_gl_(0.25 * common::Const().PI)
{
    if (NeGX < 1 || NeGX != NeGY || NeGX % Nprc1D_ != 0) {
        throw std::invalid_argument(
            "MeshCubedSphereDom2D: NeGX and NeGY must be equal, positive and divisible by the number of tiles along a "
            "side of a panel");
    }
    if (!(RPlanet > 0.0)) throw std::invalid_argument("MeshCubedSphereDom2D: RPlanet must be positive");
    dom_vol_ = 4.0 * common::Const().PI * (RPlanet * RPlanet);

    SetDimInfo(kDimTypeID_X, "x", "1", "X-coordinate");
    SetDimInfo(kDimTypeID_Y, "y", "1", "Y-coordinate");
    SetDimInfo(kDimTypeID_XY, "xy", "1", "XY-coordinate");
    SetDimInfo(kDimTypeID_XYT, "xyt", "1", "XY-coordinate");

    // Tile placement (Fortran MeshCubedSphereDom2D_assignDomID).
    const std::size_t nt = static_cast<std::size_t>(LocalMeshNumGlobal());
    std::vector<int> panelID_table(nt), pi_table(nt), pj_table(nt);
    meshutil_cubedsphere::BuildGlobalMap(
        HostView<int, 1>(panelID_table.data(), nt), HostView<int, 1>(pi_table.data(), nt),
        HostView<int, 1>(pj_table.data(), nt), TileMapMutable(tileID_globalMap_), TileMapMutable(tileFaceID_globalMap_),
        TileMapMutable(tilePanelID_globalMap_), TileMapMutable(tileFaceReversed_globalMap_), Nprc1D_);
    SetRankMaps();

    // Local meshes of this process (Fortran MeshCubedSphereDom2D_generate / setupLocalDom).
    const Real del = (xmax_gl_ - xmin_gl_) / static_cast<Real>(Nprc1D_);
    lcmesh_list_.reserve(static_cast<std::size_t>(local_mesh_num_));
    for (int n = 0; n < local_mesh_num_; ++n) {
        const int tileID = n + prc_myrank_ * local_mesh_num_;
        const std::size_t t = static_cast<std::size_t>(tileID);
        RectLocalDomain2D dom;
        dom.tileID = tileID;
        dom.panelID = panelID_table[t];
        dom.NeX = NeGX / Nprc1D_;
        dom.NeY = NeGY / Nprc1D_;
        dom.xmin = xmin_gl_ + pi_table[t] * del;
        dom.xmax = xmin_gl_ + (pi_table[t] + 1) * del;
        dom.ymin = xmin_gl_ + pj_table[t] * del;
        dom.ymax = xmin_gl_ + (pj_table[t] + 1) * del;
        lcmesh_list_.emplace_back(n, refElem, prc_myrank_, dom);
        lcmesh_list_.back().SetCubedSphereMetrics(RPlanet_);
    }
}

}  // namespace mesh
}  // namespace FElib
