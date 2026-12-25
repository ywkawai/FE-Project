#include "scale_meshfieldcomm_cubedspheredom3d.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "mesh/scale_meshutil_3d.hpp"

namespace FElib {
namespace data {

namespace {
std::vector<const mesh::LocalMeshBase*> LocalMeshes(const mesh::MeshCubedSphereDom3D& m)
{
    std::vector<const mesh::LocalMeshBase*> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) v.push_back(&m.LocalMesh(n));
    return v;
}

std::vector<const mesh::LocalMesh2D*> LocalMeshes2D(const mesh::MeshCubedSphereDom3D& m)
{
    std::vector<const mesh::LocalMesh2D*> v;
    for (int n = 0; n < m.LocalMeshNum(); ++n) v.push_back(m.LocalMesh(n).LcMesh2D());
    return v;
}
}  // namespace

MeshFieldCommCubedSphereBase::Layout MeshFieldCommCubedSphereDom3D::MakeLayout(const mesh::MeshCubedSphereDom3D& mesh3d,
                                                                              int halo_h, int halo_v)
{
    if (halo_h < 1) throw std::invalid_argument("MeshFieldCommCubedSphereDom3D: haloSize_h1D must be >= 1");
    if (halo_v != 1) throw std::invalid_argument("MeshFieldCommCubedSphereDom3D: haloSize_v must be 1");
    const auto& lc = mesh3d.LocalMesh(0);
    const auto& elem = lc.RefElem3D();
    const int nh = elem.Nnode_h1D(), nv = elem.Nnode_v(), ne = lc.NeX(), nez = lc.NeZ();  // NeX = NeY
    const int nlat = nh * nv * halo_h * ne * nez, nvert = elem.Nfp_v() * ne * ne;
    Layout l;
    l.nfaces = kCommFaceNum;
    l.Nnode = {nlat, nlat, nlat, nlat, nvert, nvert};

    const auto vmapB = lc.VMapB();
    const auto h2d = elem.IndexH2Dto3D();
    const auto emap = lc.EMap3Dto2D();
    const std::size_t np = static_cast<std::size_t>(elem.Np());
    for (std::size_t b = 0; b < vmapB.extent(0); ++b) {
        const std::size_t node = static_cast<std::size_t>(vmapB(b));
        l.node2D.push_back(h2d(node % np) + emap(node / np) * elem.Nfp_v());
    }
    if (halo_h > 1) {
        l.VMapB2 = mesh::meshutil3d::GenPatchBoundaryMapWide(vmapB, halo_h, halo_v, ne, ne, nez, elem.Nfp_h(),
                                                             elem.Nfp_v(), nh);
    }
    // the nodes (p, pz, row, element, layer) of each lateral face; only the lateral faces are reversed
    for (int f = 0; f < 4; ++f) {
        for (int k = 0; k < nez; ++k) {
            for (int e = 0; e < ne; ++e) {
                for (int h = 0; h < halo_h; ++h) {
                    for (int pz = 0; pz < nv; ++pz) {
                        for (int p = 0; p < nh; ++p) {
                            l.reversed_nodes.push_back((nh - 1 - p) +
                                                       nh * (pz + nv * (h + halo_h * ((ne - 1 - e) + ne * (k + nez * f)))));
                        }
                    }
                }
            }
        }
    }
    for (int i = 0; i < 2 * nvert; ++i) l.reversed_nodes.push_back(4 * nlat + i);
    return l;
}

MeshFieldCommCubedSphereDom3D::MeshFieldCommCubedSphereDom3D(MPI_Comm comm, int sfield_num, int hvfield_num,
                                                             int htensorfield_num,
                                                             const mesh::MeshCubedSphereDom3D& mesh3d, int haloSize_h1D,
                                                             int haloSize_v)
    : MeshFieldCommCubedSphereBase(comm, sfield_num, hvfield_num, htensorfield_num, mesh3d, LocalMeshes(mesh3d),
                                   LocalMeshes2D(mesh3d), MakeLayout(mesh3d, haloSize_h1D, haloSize_v), haloSize_h1D),
      mesh3d_(&mesh3d), haloSize_h1D_(haloSize_h1D), haloSize_v_(haloSize_v)
{
}

}  // namespace data
}  // namespace FElib
