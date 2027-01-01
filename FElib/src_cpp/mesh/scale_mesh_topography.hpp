/*
 * @par Description
 * The topography of a 3D mesh and the metrics of its vertical general coordinate.
 * Ported from FElib/src/mesh/scale_mesh_topography.F90 (MeshTopography).
 *
 *   MeshTopography topography("topo", mesh.Mesh2D());  // zero
 *   ... set topography.Topo() on the host (interior) ...
 *   topography.SetVCoordinate(mesh, kTerrainFollowingID, zTop, comm3D, comm2D);
 *
 * SetVCoordinate may be called again after the topography is changed. The metrics are
 * computed on the host (it is called at the setup only).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace mesh {

class MeshTopography {
public:
    //! The topography (zero) on the horizontal plane of a 3D mesh.
    //! @param mesh2D Mesh2D() of the 3D mesh; must outlive the object.
    MeshTopography(const std::string& varname, const MeshBase2D& mesh2D) : topo_(varname, "m", mesh2D) {}

    //! The height of the surface [m]. SetVCoordinate reads the host values of the interior.
    data::MeshField2D& Topo() noexcept { return topo_; }
    const data::MeshField2D& Topo() const noexcept { return topo_; }

    //! Fills the halo of the topography, and sets zlev, Gsqrt and GI3 of the local meshes of
    //! mesh3D, with their halo (Fortran SetVCoordinate).
    //! @param vcoord_id ID of the vertical coordinate (meshutil_vcoord::VCoordTypeID).
    //! @param zTop height of the top of the domain [m].
    //! @param comm3D communication of at least 2 scalar and 1 horizontal vector fields on mesh3D
    //!        (ExchangeWithCovariantVec; on a box, 4 scalar fields are also fine).
    //! @param comm2D communication of at least 1 scalar field on the 2D mesh of mesh3D.
    //! @throws std::invalid_argument if the topography is not on the 2D mesh of mesh3D, if it
    //!         reaches zTop, or as meshutil_vcoord::GetMetric.
    void SetVCoordinate(MeshBase3D& mesh3D, int vcoord_id, Real zTop, data::MeshFieldCommBase& comm3D,
                        data::MeshFieldCommBase& comm2D);

private:
    data::MeshField2D topo_;
};

}  // namespace mesh
}  // namespace FElib
