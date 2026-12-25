#include "scale_meshfieldcomm_cubedspheredom2d.hpp"

#include <stdexcept>
#include <vector>

#include "mesh/scale_meshutil_2d.hpp"

namespace FElib {
namespace data {

namespace {
template <typename T>
std::vector<const T*> LocalMeshes(const mesh::MeshCubedSphereDom2D& m)
{
    std::vector<const T*> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) v.push_back(&m.LocalMesh(n));
    return v;
}
}  // namespace

MeshFieldCommCubedSphereBase::Layout MeshFieldCommCubedSphereDom2D::MakeLayout(const mesh::MeshCubedSphereDom2D& mesh2d,
                                                                              int halo)
{
    if (halo < 1) throw std::invalid_argument("MeshFieldCommCubedSphereDom2D: haloSize_1D must be >= 1");
    const auto& lc = mesh2d.LocalMesh(0);
    const int nfp = lc.RefElem2D().Nfp(), ne = lc.NeX();  // NeX = NeY
    Layout l;
    l.nfaces = kCommFaceNum;
    l.Nnode.assign(kCommFaceNum, ne * nfp * halo);
    const auto vmapB = lc.VMapB();
    l.node2D.assign(vmapB.data(), vmapB.data() + vmapB.extent(0));
    if (halo > 1) l.VMapB2 = mesh::meshutil2d::GenPatchBoundaryMapWide(vmapB, halo, ne, ne, nfp);
    // the nodes (p, row, element) of each face
    for (int f = 0; f < kCommFaceNum; ++f) {
        for (int e = 0; e < ne; ++e) {
            for (int h = 0; h < halo; ++h) {
                for (int p = 0; p < nfp; ++p) {
                    l.reversed_nodes.push_back((nfp - 1 - p) + nfp * (h + halo * ((ne - 1 - e) + ne * f)));
                }
            }
        }
    }
    return l;
}

MeshFieldCommCubedSphereDom2D::MeshFieldCommCubedSphereDom2D(MPI_Comm comm, int sfield_num, int hvfield_num,
                                                             int htensorfield_num,
                                                             const mesh::MeshCubedSphereDom2D& mesh2d, int haloSize_1D)
    : MeshFieldCommCubedSphereBase(comm, sfield_num, hvfield_num, htensorfield_num, mesh2d,
                                   LocalMeshes<mesh::LocalMeshBase>(mesh2d), LocalMeshes<mesh::LocalMesh2D>(mesh2d),
                                   MakeLayout(mesh2d, haloSize_1D), haloSize_1D),
      mesh2d_(&mesh2d), haloSize_1D_(haloSize_1D)
{
}

}  // namespace data
}  // namespace FElib
