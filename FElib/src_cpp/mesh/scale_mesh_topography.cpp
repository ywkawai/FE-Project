/*
 * @par Description
 * See scale_mesh_topography.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "mesh/scale_mesh_topography.hpp"

#include <cstddef>
#include <stdexcept>

#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {

using data::MeshField3D;
using std::size_t;

void MeshTopography::SetVCoordinate(MeshBase3D& mesh3D, int vcoord_id, Real zTop, data::MeshFieldCommBase& comm3D,
                                    data::MeshFieldCommBase& comm2D)
{
    const MeshBase2D& mesh2D = mesh3D.Mesh2D();
    if (&topo_.Mesh() != &mesh2D) {
        throw std::invalid_argument("MeshTopography::SetVCoordinate: the topography is not on the 2D mesh of mesh3D");
    }
    for (int n = 0; n < mesh2D.LocalMeshNum(); ++n) {
        const auto h = topo_.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(mesh2D.LocalMesh(n).Ne()); ++ke) {
            for (size_t p = 0; p < h.extent(0); ++p) {
                if (!(h(p, ke) < zTop)) {
                    throw std::invalid_argument("MeshTopography::SetVCoordinate: the topography must be below zTop");
                }
            }
        }
    }

    // the halo of the topography
    topo_.UpdateDevice();
    comm2D.Put({&topo_}, 0);
    comm2D.Exchange();
    comm2D.Get({&topo_}, 0);
    topo_.UpdateHost();

    // the metrics on the interior
    MeshField3D zlev("zlev", "m", mesh3D), GsqrtV("GsqrtV", "1", mesh3D);
    MeshField3D G13("G13", "1", mesh3D), G23("G23", "1", mesh3D);
    for (int n = 0; n < mesh3D.LocalMeshNum(); ++n) {
        const auto& lc = mesh3D.LocalMesh(n);
        const auto g13 = G13.Local(n).val(), g23 = G23.Local(n).val();
        meshutil_vcoord::GetMetric(g13, g23, zlev.Local(n).val(), GsqrtV.Local(n).val(), topo_.Local(n).val(), zTop,
                                   vcoord_id, lc, mesh2D.LocalMesh(n));
        // the contravariant components with the horizontal metric (the identity for a box)
        const auto GIJ = lc.GIJ();
        const auto h2d = mesh3D.RefElem3D().IndexH2Dto3D();
        const auto emap = lc.EMap3Dto2D();
        const size_t ne = static_cast<size_t>(lc.Ne());
        FELIB_OMP(omp parallel for)
        for (size_t ke = 0; ke < ne; ++ke) {
            const size_t ke2 = static_cast<size_t>(emap(ke));
            for (size_t p = 0; p < g13.extent(0); ++p) {
                const size_t h = static_cast<size_t>(h2d(p));
                const Real a = g13(p, ke), b = g23(p, ke);
                g13(p, ke) = GIJ(h, ke2, 0, 0) * a + GIJ(h, ke2, 0, 1) * b;
                g23(p, ke) = GIJ(h, ke2, 1, 0) * a + GIJ(h, ke2, 1, 1) * b;
            }
        }
    }

    // the halo of the metrics
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateDevice();
    comm3D.Put({&zlev, &GsqrtV, &G13, &G23}, 0);
    comm3D.Exchange();
    comm3D.Get({&zlev, &GsqrtV, &G13, &G23}, 0);
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateHost();

    for (int n = 0; n < mesh3D.LocalMeshNum(); ++n) {
        mesh3D.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), G13.Local(n).val(),
                                      G23.Local(n).val());
    }
}

}  // namespace mesh
}  // namespace FElib
