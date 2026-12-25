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

    // the metrics on the interior; G13 and G23 are the covariant components of a horizontal vector
    MeshField3D zlev("zlev", "m", mesh3D), GsqrtV("GsqrtV", "1", mesh3D);
    MeshField3D G13("G13", "1", mesh3D), G23("G23", "1", mesh3D);
    for (int n = 0; n < mesh3D.LocalMeshNum(); ++n) {
        meshutil_vcoord::GetMetric(G13.Local(n).val(), G23.Local(n).val(), zlev.Local(n).val(), GsqrtV.Local(n).val(),
                                   topo_.Local(n).val(), zTop, vcoord_id, mesh3D.LocalMesh(n), mesh2D.LocalMesh(n));
    }

    // the halo of the metrics
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateDevice();
    comm3D.ExchangeWithCovariantVec({&zlev, &GsqrtV}, G13, G23);
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateHost();

    for (int n = 0; n < mesh3D.LocalMeshNum(); ++n) {
        mesh3D.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), G13.Local(n).val(),
                                      G23.Local(n).val());
    }
}

}  // namespace mesh
}  // namespace FElib
