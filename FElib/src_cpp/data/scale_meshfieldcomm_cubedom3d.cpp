#include "scale_meshfieldcomm_cubedom3d.hpp"

#include <stdexcept>
#include <vector>

#include "mesh/scale_meshutil_3d.hpp"

namespace FElib {
namespace data {

namespace {
std::vector<const mesh::LocalMeshBase*> LocalMeshes(const mesh::MeshCubeDom3D& m)
{
    std::vector<const mesh::LocalMeshBase*> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) v.push_back(&m.LocalMesh(n));
    return v;
}

void CheckHalo(int halo_h, int halo_v)
{
    if (halo_h < 1) throw std::invalid_argument("MeshFieldCommCubeDom3D: haloSize_h1D must be >= 1");
    if (halo_v != 1) throw std::invalid_argument("MeshFieldCommCubeDom3D: haloSize_v must be 1");
}

int BufSize(const mesh::MeshCubeDom3D& m, int halo_h, int halo_v)
{
    CheckHalo(halo_h, halo_v);
    const auto& lc = m.LocalMesh(0);
    const auto& e = m.RefElem3D();
    return 2 * (lc.NeX() + lc.NeY()) * lc.NeZ() * e.Nfp_h() * halo_h + 2 * lc.NeX() * lc.NeY() * e.Nfp_v() * halo_v;
}

std::vector<int> Nnode(const mesh::MeshCubeDom3D& m, int halo_h, int halo_v)
{
    std::vector<int> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) {
        const auto& lc = m.LocalMesh(n);
        const auto& e = lc.RefElem3D();
        const int lat = lc.NeZ() * e.Nfp_h() * halo_h, vert = lc.NeX() * lc.NeY() * e.Nfp_v() * halo_v;
        for (int ne : {lc.NeX(), lc.NeY(), lc.NeX(), lc.NeY()}) v.push_back(ne * lat);
        v.push_back(vert);
        v.push_back(vert);
    }
    return v;
}

std::vector<int> WideVMapB(const mesh::MeshCubeDom3D& m, int halo_h, int halo_v)
{
    CheckHalo(halo_h, halo_v);
    if (halo_h == 1 && halo_v == 1) return {};
    const auto& lc = m.LocalMesh(0);
    const auto& e = lc.RefElem3D();
    return mesh::meshutil3d::GenPatchBoundaryMapWide(lc.VMapB(), halo_h, halo_v, lc.NeX(), lc.NeY(), lc.NeZ(),
                                                     e.Nfp_h(), e.Nfp_v(), e.Nnode_h1D());
}
}  // namespace

MeshFieldCommCubeDom3D::MeshFieldCommCubeDom3D(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num,
                                               const mesh::MeshCubeDom3D& mesh3d, int haloSize_h1D, int haloSize_v)
    : MeshFieldCommBase(comm, sfield_num, hvfield_num, htensorfield_num, BufSize(mesh3d, haloSize_h1D, haloSize_v),
                        kCommFaceNum, Nnode(mesh3d, haloSize_h1D, haloSize_v), mesh3d, LocalMeshes(mesh3d),
                        WideVMapB(mesh3d, haloSize_h1D, haloSize_v)),
      mesh3d_(&mesh3d), haloSize_h1D_(haloSize_h1D), haloSize_v_(haloSize_v)
{
}

}  // namespace data
}  // namespace FElib
