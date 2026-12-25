#include "scale_mesh_base.hpp"

#include <stdexcept>

namespace FElib {
namespace mesh {

MeshBase::MeshBase(int ndimtype, const element::ElementBase& refElem, int NLocalMeshPerPrc, int NsideTile,
                   int nprocs, int myrank)
    : local_mesh_num_(NLocalMeshPerPrc), prc_num_(nprocs), prc_myrank_(myrank), nside_tile_(NsideTile),
      refElem_(&refElem)
{
    if (NLocalMeshPerPrc < 1) throw std::invalid_argument("MeshBase: NLocalMeshPerPrc must be >= 1");
    if (nprocs < 1) throw std::invalid_argument("MeshBase: nprocs must be >= 1");
    if (myrank < 0 || myrank >= nprocs) throw std::invalid_argument("MeshBase: myrank must be in [0, nprocs)");
    if (NsideTile < 1 || ndimtype < 1) throw std::invalid_argument("MeshBase: NsideTile and ndimtype must be >= 1");

    const std::size_t ntile = static_cast<std::size_t>(LocalMeshNumGlobal());
    const std::size_t nside = static_cast<std::size_t>(NsideTile);
    tileID_globalMap_.assign(nside * ntile, 0);
    tileFaceID_globalMap_.assign(nside * ntile, 0);
    tilePanelID_globalMap_.assign(nside * ntile, 0);
    tileFaceReversed_globalMap_.assign(nside * ntile, 0);
    tileID_global2localMap_.assign(ntile, 0);
    PRCrank_globalMap_.assign(ntile, 0);
    dimInfo_.resize(static_cast<std::size_t>(ndimtype));
}

void MeshBase::SetRankMaps()
{
    for (int t = 0; t < LocalMeshNumGlobal(); ++t) {
        tileID_global2localMap_[static_cast<std::size_t>(t)] = t % local_mesh_num_;
        PRCrank_globalMap_[static_cast<std::size_t>(t)] = t / local_mesh_num_;
    }
}

void MeshBase::SetDimInfo(int dimID, const std::string& name, const std::string& unit, const std::string& desc,
                          bool positive_down)
{
    MeshDimInfo& d = dimInfo_.at(static_cast<std::size_t>(dimID));
    d.name = name;
    d.unit = unit;
    d.desc = desc;
    d.positive_down = positive_down;
}

}  // namespace mesh
}  // namespace FElib
