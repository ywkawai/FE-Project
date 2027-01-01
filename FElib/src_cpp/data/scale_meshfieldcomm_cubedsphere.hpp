/*
 * @par Description
 * The part of the halo exchange common to the 2D and 3D cubed-sphere domains
 * (MeshFieldCommCubedSphereDom2D, MeshFieldCommCubedSphereDom3D); see
 * scale_meshfieldcomm_base.hpp for the usage.
 *
 * The horizontal vectors and tensors are given by their contravariant components in
 * the coordinates (alpha, beta) of the panel of each local mesh. Those received from
 * another panel are converted to the components of the own panel in Get.
 *
 * Differences from Fortran (see data/PORTING_STATUS.md):
 *  - Fortran converts the components to those in (lon, lat) before the sends and to
 *    those of the panel after the receives, computing the coefficients every time.
 *    Here, the product of both conversions is computed once for each halo node, and
 *    applied in Get. The results are the same within the rounding error.
 *  - The covariant components (Fortran SetCovariantVec, before the exchange) are
 *    computed from the halo of the contravariant ones by SetCovariantHalo, after Get.
 *    ExchangeWithCovariantVec does all the steps for a vector given by its covariant components.
 *  - Vectors and tensors with a halo of several rows of nodes are not supported:
 *    Fortran converts the received components at the positions of the own nodes,
 *    which are those of the received ones only in the first row.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <vector>

#include "mesh/scale_localmesh_2d.hpp"
#include "mesh/scale_mesh_base.hpp"
#include "scale_meshfieldcomm_base.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace data {

class MeshFieldCommCubedSphereBase : public MeshFieldCommBase {
public:
    //! Sets the halos of the covariant components u1, u2 (u_a = G_ab v^b) from those of the
    //! contravariant components v1, v2 of a horizontal vector, on the device (after Get).
    //! @throws std::invalid_argument for a field not on the local meshes of this object or
    //!         not of type kNodesVal; std::logic_error if the object has no vector field.
    void SetCovariantHalo(const MeshFieldBase& v1, const MeshFieldBase& v2, MeshFieldBase& u1, MeshFieldBase& u2) const;

    //! See MeshFieldCommBase. The contravariant components v^a = G^ab u_b of the nodes to be sent
    //! are exchanged as the first vector of this object, and the halos of u1, u2 are set from those.
    //! @throws std::invalid_argument for more scalars than SFieldNum() (see also MeshFieldCommBase);
    //!         std::logic_error if the object has no vector field.
    void ExchangeWithCovariantVec(const std::vector<MeshFieldBase*>& scalars, MeshFieldBase& u1,
                                  MeshFieldBase& u2) override;

protected:
    //! The nodes of the faces.
    struct Layout {
        int nfaces = 0;                   //!< number of faces of a local mesh
        std::vector<int> Nnode;           //!< nodes of each face (the same for all the local meshes)
        std::vector<int> VMapB2;          //!< widened VMapB, or empty
        std::vector<int> reversed_nodes;  //!< see MeshFieldCommBase
        std::vector<int> node2D;          //!< 2D node (index into (Np, Ne)) of each node of the faces, for halo = 1
    };

    //! @param lcmeshes, lcmeshes2D the local meshes, and those of the 2D mesh (the same in 2D).
    //! @param halo number of rows of nodes across the lateral faces.
    //! @throws std::invalid_argument for vector or tensor fields with halo > 1 (see also
    //!         MeshFieldCommBase).
    MeshFieldCommCubedSphereBase(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num,
                                 const mesh::MeshBase& mesh, std::vector<const mesh::LocalMeshBase*> lcmeshes,
                                 const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D, const Layout& layout,
                                 int halo);

private:
    //! Sets metric_, metric_inv_ and bnd_node_.
    void SetMetric(const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D, const Layout& layout);
    //! Gives the base class the rotation of the vectors received from another panel.
    void SetRotation(const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D, const Layout& layout);

    std::vector<const mesh::LocalMeshBase*> lcmeshes_;
    // For each halo node j, or for the boundary node of the own side, VMapB(j), at the same position
    // (empty without vector fields):
    utility::DualArray<Real> metric_;      //!< (3, halo nodes): G_11, G_12, G_22
    utility::DualArray<Real> metric_inv_;  //!< (4, halo nodes): G^11, G^21, G^12, G^22
    utility::DualArray<int> bnd_node_;     //!< (halo nodes): VMapB
};

}  // namespace data
}  // namespace FElib
