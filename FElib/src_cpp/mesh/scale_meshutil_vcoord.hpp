/*
 * @par Description
 * Metrics of the vertical general coordinate of a 3D mesh (terrain-following
 * coordinate). Ported from FElib/src/mesh/scale_meshutil_vcoord.F90.
 *
 * Terrain-following coordinate (Gal-Chen and Somerville), zeta = pos_en(:, :, 2)
 * in [0, zTop], topography zs(x, y):
 *   z = zeta + (1 - zeta / zTop) * zs,  GsqrtV = dz/dzeta = 1 - zs / zTop,
 *   G13 = -(1 - zeta / zTop) / GsqrtV * dzs/dx,  G23 likewise with dzs/dy,
 * where the gradient of zs is the DG derivative with the central flux
 * (Escale * D zs + Lift (Fscale * (zs+ - zs-) / 2 * n)).
 *
 * Called once at setup: computed on the host. The results are given to
 * MeshBase3D::SetGeometricWithVCoord (or LocalMesh3D::SetVCoordMetrics).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "mesh/scale_localmesh_2d.hpp"
#include "mesh/scale_localmesh_3d.hpp"

namespace FElib {
namespace mesh {
namespace meshutil_vcoord {

using Real = double;
using utility::HostView;

inline const std::string kTerrainFollowingName = "TERRAIN_FOLLOWING";
constexpr int kTerrainFollowingID = 1;

//! ID of a vertical coordinate from its name (Fortran MeshUtil_get_VCoord_TypeID).
//! @throws std::invalid_argument for an unknown name.
int VCoordTypeID(const std::string& name);

//! Metrics of the vertical coordinate over the interior elements of lcmesh
//! (Fortran MeshUtil_VCoord_GetMetric); the halo elements are not changed.
//! @param G13, G23, zlev, GsqrtV (Np, NeA) of lcmesh (out).
//! @param topo topography (Np of the 2D element, NeA of lcmesh2D), with the
//!        halo filled (it is read through VMapP).
//! @param zTop top of the domain (zeta = zTop at the top).
//! @param lcmesh2D the 2D local mesh of lcmesh (same NeX, NeY).
//! @throws std::invalid_argument for an unknown vcoord_id or a size mismatch.
void GetMetric(HostView<Real, 2> G13, HostView<Real, 2> G23, HostView<Real, 2> zlev, HostView<Real, 2> GsqrtV,
               HostView<const Real, 2> topo, Real zTop, int vcoord_id, const LocalMesh3D& lcmesh,
               const LocalMesh2D& lcmesh2D);

}  // namespace meshutil_vcoord
}  // namespace mesh
}  // namespace FElib
