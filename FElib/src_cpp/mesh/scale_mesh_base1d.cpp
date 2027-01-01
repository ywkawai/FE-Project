#include "scale_mesh_base1d.hpp"

#include <cstddef>
#include <stdexcept>

#include "scale_meshutil_1d.hpp"

namespace FElib {
namespace mesh {

MeshBase1D::MeshBase1D(int NeG, Real dom_xmin, Real dom_xmax, const element::ElementBase1D& refElem,
                       int NLocalMeshPerPrc, int nprocs, int myrank, const std::vector<Real>& FX)
    : MeshBase(kDimTypeNum, refElem, NLocalMeshPerPrc, 2, nprocs, myrank), refElem1D_(&refElem), NeG_(NeG),
      Nprc_(nprocs), xmin_gl_(dom_xmin), xmax_gl_(dom_xmax)
{
    if (NeG < 1) throw std::invalid_argument("MeshBase1D: NeG must be >= 1");
    if (NeG % LocalMeshNumGlobal() != 0) {
        throw std::invalid_argument("MeshBase1D: NeG must be divisible by nprocs * NLocalMeshPerPrc");
    }

    const std::size_t FX_size = NeG + 1;
    if (FX.empty()) {
        // Accumulated as in Fortran, so that the coordinates match bit for bit.
        FX_.assign(FX_size, 0.0);
        FX_[0] = dom_xmin;
        FX_[NeG] = dom_xmax;
        const Real dx = (dom_xmax - dom_xmin) / NeG;
        for (int i = 1; i < NeG; ++i) FX_[i] = FX_[i - 1] + dx;
    } else {
        if (FX.size() != FX_size) throw std::invalid_argument("MeshBase1D: FX must have NeG + 1 entries");
        FX_ = FX;
    }

    SetDimInfo(kDimTypeID_X, "x", "m", "X-coordinate");
    SetDimInfo(kDimTypeID_XT, "xt", "m", "X-coordinate");
}

void MeshBase1D::GenerateLocalMeshes()
{
    const int Ntile = LocalMeshNumGlobal();
    std::vector<int> panelID_table(Ntile), pi_table(Ntile);
    meshutil1d::BuildGlobalMap(TileListMutable(panelID_table), TileListMutable(pi_table),
                               TileMapMutable(tileID_globalMap_), TileMapMutable(tileFaceID_globalMap_),
                               TileMapMutable(tilePanelID_globalMap_));
    SetRankMaps();

    const int Ne = NeG_ / Ntile;
    lcmesh_list_.clear();
    lcmesh_list_.reserve(local_mesh_num_);
    for (int n = 0; n < local_mesh_num_; ++n) {
        const int tileID = TileIDOfLocalMesh(n);
        const auto FX_start = FX_.begin() + pi_table[tileID] * Ne;
        const std::vector<Real> FX_lc(FX_start, FX_start + Ne + 1);
        lcmesh_list_.emplace_back(n, *refElem1D_, prc_myrank_, tileID, panelID_table[tileID], FX_lc);
    }
}

}  // namespace mesh
}  // namespace FElib
