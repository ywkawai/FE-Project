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

    const int Ntile = LocalMeshNumGlobal();
    tileID_globalMap_.assign(NsideTile * Ntile, 0);
    tileFaceID_globalMap_.assign(NsideTile * Ntile, 0);
    tilePanelID_globalMap_.assign(NsideTile * Ntile, 0);
    tileFaceReversed_globalMap_.assign(NsideTile * Ntile, 0);
    tileID_global2localMap_.assign(Ntile, 0);
    PRCrank_globalMap_.assign(Ntile, 0);
    dimInfo_.resize(ndimtype);
}

void MeshBase::SetRankMaps()
{
    for (int tileID = 0; tileID < LocalMeshNumGlobal(); ++tileID) {
        tileID_global2localMap_[tileID] = tileID % local_mesh_num_;
        PRCrank_globalMap_[tileID] = tileID / local_mesh_num_;
    }
}

void MeshBase::SetDimInfo(int dimID, const std::string& name, const std::string& unit, const std::string& desc,
                          bool positive_down)
{
    MeshDimInfo& d = dimInfo_.at(dimID);
    d.name = name;
    d.unit = unit;
    d.desc = desc;
    d.positive_down = positive_down;
}

}  // namespace mesh
}  // namespace FElib
