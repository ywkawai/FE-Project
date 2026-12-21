#include "scale_meshfieldcomm_rectdom2d.hpp"

#include <stdexcept>
#include <vector>

#include "mesh/scale_meshutil_2d.hpp"

namespace FElib {
namespace data {

namespace {
std::vector<const mesh::LocalMeshBase*> LocalMeshes(const mesh::MeshRectDom2D& m)
{
    std::vector<const mesh::LocalMeshBase*> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) v.push_back(&m.LocalMesh(n));
    return v;
}

int CheckHalo(int halo)
{
    if (halo < 1) throw std::invalid_argument("MeshFieldCommRectDom2D: haloSize_1D must be >= 1");
    return halo;
}

int BufSize(const mesh::MeshRectDom2D& m, int halo)
{
    const auto& lc = m.LocalMesh(0);
    return 2 * (lc.NeX() + lc.NeY()) * m.RefElem2D().Nfp() * CheckHalo(halo);
}

std::vector<int> Nnode(const mesh::MeshRectDom2D& m, int halo)
{
    std::vector<int> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) {
        const auto& lc = m.LocalMesh(n);
        const int nfp = lc.RefElem2D().Nfp() * halo;
        for (int ne : {lc.NeX(), lc.NeY(), lc.NeX(), lc.NeY()}) v.push_back(ne * nfp);
    }
    return v;
}

std::vector<int> WideVMapB(const mesh::MeshRectDom2D& m, int halo)
{
    if (CheckHalo(halo) == 1) return {};
    const auto& lc = m.LocalMesh(0);
    return mesh::meshutil2d::GenPatchBoundaryMapWide(lc.VMapB(), halo, lc.NeX(), lc.NeY(), lc.RefElem2D().Nfp());
}
}  // namespace

MeshFieldCommRectDom2D::MeshFieldCommRectDom2D(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num,
                                               const mesh::MeshRectDom2D& mesh2d, int haloSize_1D)
    : MeshFieldCommBase(comm, sfield_num, hvfield_num, htensorfield_num, BufSize(mesh2d, haloSize_1D), kCommFaceNum,
                        Nnode(mesh2d, haloSize_1D), mesh2d, LocalMeshes(mesh2d), WideVMapB(mesh2d, haloSize_1D)),
      mesh2d_(&mesh2d), haloSize_1D_(haloSize_1D)
{
}

}  // namespace data
}  // namespace FElib
