/*
 * @par Description
 * Halo exchange of mesh fields on a 2D cubed-sphere domain. Ported from
 * FElib/src/data/scale_meshfieldcomm_cubedspheredom2d.F90. See
 * scale_meshfieldcomm_base.hpp for the usage and scale_meshfieldcomm_cubedsphere.hpp
 * for the vector and tensor fields.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include "mesh/scale_mesh_cubedspheredom2d.hpp"
#include "scale_meshfieldcomm_cubedsphere.hpp"

namespace FElib {
namespace data {

class MeshFieldCommCubedSphereDom2D final : public MeshFieldCommCubedSphereBase {
public:
    static constexpr int kCommFaceNum = 4;

    //! @param comm communicator of the processes of mesh2d (duplicated; collective).
    //! @param sfield_num, hvfield_num, htensorfield_num numbers of scalar,
    //!        horizontal vector (2 slots each) and tensor (4 slots each) fields.
    //! @param mesh2d mesh; must outlive this object.
    //! @param haloSize_1D rows of nodes sent across each face (1 <= haloSize_1D <= Nfp; 1 with
    //!        vector or tensor fields).
    //! @throws std::invalid_argument on an invalid argument (see MeshFieldCommBase).
    MeshFieldCommCubedSphereDom2D(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num,
                                  const mesh::MeshCubedSphereDom2D& mesh2d, int haloSize_1D = 1);

    const mesh::MeshCubedSphereDom2D& Mesh2D() const noexcept { return *mesh2d_; }
    int HaloSize1D() const noexcept { return haloSize_1D_; }

private:
    static Layout MakeLayout(const mesh::MeshCubedSphereDom2D& mesh2d, int halo);

    const mesh::MeshCubedSphereDom2D* mesh2d_ = nullptr;
    int haloSize_1D_ = 1;
};

}  // namespace data
}  // namespace FElib
