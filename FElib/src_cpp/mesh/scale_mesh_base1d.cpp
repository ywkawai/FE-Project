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

    const std::size_t neg = static_cast<std::size_t>(NeG);
    if (FX.empty()) {
        // Accumulated as in Fortran, so that the coordinates match bit for bit.
        FX_.assign(neg + 1, 0.0);
        FX_[0] = dom_xmin;
        FX_[neg] = dom_xmax;
        const Real dx = (dom_xmax - dom_xmin) / static_cast<Real>(NeG);
        for (std::size_t k = 1; k < neg; ++k) FX_[k] = FX_[k - 1] + dx;
    } else {
        if (FX.size() != neg + 1) throw std::invalid_argument("MeshBase1D: FX must have NeG + 1 entries");
        FX_ = FX;
    }

    SetDimInfo(kDimTypeID_X, "x", "m", "X-coordinate");
    SetDimInfo(kDimTypeID_XT, "xt", "m", "X-coordinate");
}

void MeshBase1D::GenerateLocalMeshes()
{
    const int ntile = LocalMeshNumGlobal();
    std::vector<int> panelID_table(static_cast<std::size_t>(ntile)), pi_table(static_cast<std::size_t>(ntile));
    meshutil1d::BuildGlobalMap(HostView<int, 1>(panelID_table.data(), ntile), HostView<int, 1>(pi_table.data(), ntile),
                               TileMapMutable(tileID_globalMap_), TileMapMutable(tileFaceID_globalMap_),
                               TileMapMutable(tilePanelID_globalMap_));

    // Tile t = n + p * LocalMeshNum() is local mesh n of process p.
    for (int p = 0; p < prc_num_; ++p) {
        for (int n = 0; n < local_mesh_num_; ++n) {
            const std::size_t t = static_cast<std::size_t>(n + p * local_mesh_num_);
            tileID_global2localMap_[t] = n;
            PRCrank_globalMap_[t] = p;
        }
    }

    const std::size_t ne_lc = static_cast<std::size_t>(NeG_ / ntile);
    lcmesh_list_.clear();
    lcmesh_list_.reserve(static_cast<std::size_t>(local_mesh_num_));
    for (int n = 0; n < local_mesh_num_; ++n) {
        const int tileID = n + prc_myrank_ * local_mesh_num_;
        const std::size_t i = static_cast<std::size_t>(pi_table[static_cast<std::size_t>(tileID)]);
        const std::vector<Real> FX_lc(FX_.begin() + static_cast<std::ptrdiff_t>(i * ne_lc),
                                      FX_.begin() + static_cast<std::ptrdiff_t>((i + 1) * ne_lc + 1));
        lcmesh_list_.emplace_back(n, *refElem1D_, prc_myrank_, tileID,
                                  panelID_table[static_cast<std::size_t>(tileID)], FX_lc);
    }
}

}  // namespace mesh
}  // namespace FElib
