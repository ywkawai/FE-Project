/*
 * @par Description
 * Halo exchange of mesh fields on a 3D cubed-sphere domain. Ported from
 * FElib/src/data/scale_meshfieldcomm_cubedspheredom3d.F90. See
 * scale_meshfieldcomm_base.hpp for the usage and scale_meshfieldcomm_cubedsphere.hpp
 * for the vector and tensor fields.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "scale_meshfieldcomm_cubedsphere.hpp"

namespace FElib {
namespace data {

class MeshFieldCommCubedSphereDom3D final : public MeshFieldCommCubedSphereBase {
public:
    static constexpr int kCommFaceNum = 6;

    //! @param comm communicator of the processes of mesh3d (duplicated; collective).
    //! @param sfield_num, hvfield_num, htensorfield_num numbers of scalar,
    //!        horizontal vector (2 slots each) and tensor (4 slots each) fields.
    //! @param mesh3d mesh; must outlive this object.
    //! @param haloSize_h1D rows of nodes sent across the lateral faces (1 <= haloSize_h1D <=
    //!        Nnode_h1D; 1 with vector or tensor fields).
    //! @param haloSize_v rows of nodes sent across the bottom and top faces (must be 1).
    //! @throws std::invalid_argument on an invalid argument (see MeshFieldCommBase).
    MeshFieldCommCubedSphereDom3D(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num,
                                  const mesh::MeshCubedSphereDom3D& mesh3d, int haloSize_h1D = 1, int haloSize_v = 1);

    const mesh::MeshCubedSphereDom3D& Mesh3D() const noexcept { return *mesh3d_; }
    int HaloSizeH1D() const noexcept { return haloSize_h1D_; }
    int HaloSizeV() const noexcept { return haloSize_v_; }

private:
    static Layout MakeLayout(const mesh::MeshCubedSphereDom3D& mesh3d, int halo_h, int halo_v);

    const mesh::MeshCubedSphereDom3D* mesh3d_ = nullptr;
    int haloSize_h1D_ = 1;
    int haloSize_v_ = 1;
};

}  // namespace data
}  // namespace FElib
