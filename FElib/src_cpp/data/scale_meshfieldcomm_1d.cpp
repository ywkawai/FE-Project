#include "scale_meshfieldcomm_1d.hpp"

#include <stdexcept>
#include <vector>

#include "mesh/scale_meshutil_1d.hpp"

namespace FElib {
namespace data {

namespace {
std::vector<const mesh::LocalMeshBase*> LocalMeshes(const mesh::MeshBase1D& m)
{
    std::vector<const mesh::LocalMeshBase*> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) v.push_back(&m.LocalMesh(n));
    return v;
}

int CheckHalo(int halo)
{
    if (halo < 1) throw std::invalid_argument("MeshFieldComm1D: haloSize_1D must be >= 1");
    return halo;
}

std::vector<int> WideVMapB(const mesh::MeshBase1D& m, int halo)
{
    if (CheckHalo(halo) == 1) return {};
    const auto& lc = m.LocalMesh(0);
    return mesh::meshutil1d::GenPatchBoundaryMapWide(lc.VMapB(), halo, lc.RefElem().Np());
}
}  // namespace

// Each end sends haloSize_1D nodes (the face of a 1D element has one node).
MeshFieldComm1D::MeshFieldComm1D(MPI_Comm comm, int sfield_num, int hvfield_num, const mesh::MeshBase1D& mesh1d,
                                 int haloSize_1D)
    : MeshFieldCommBase(comm, sfield_num, hvfield_num, 0, 2 * mesh1d.RefElem1D().Nfp() * CheckHalo(haloSize_1D),
                        kCommFaceNum, std::vector<int>(kCommFaceNum * mesh1d.LocalMeshNum(), haloSize_1D), mesh1d,
                        LocalMeshes(mesh1d), WideVMapB(mesh1d, haloSize_1D)),
      mesh1d_(&mesh1d), haloSize_1D_(haloSize_1D)
{
}

}  // namespace data
}  // namespace FElib
