/*
 * @par Description
 * Halo exchange of 1D mesh fields. Ported from FElib/src/data/scale_meshfieldcomm_1d.F90.
 * See scale_meshfieldcomm_base.hpp for the usage.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include "mesh/scale_mesh_base1d.hpp"
#include "scale_meshfieldcomm_base.hpp"

namespace FElib {
namespace data {

class MeshFieldComm1D final : public MeshFieldCommBase {
public:
    static constexpr int kCommFaceNum = 2;

    //! @param comm communicator of the processes of mesh1d (duplicated; collective).
    //! @param sfield_num, hvfield_num numbers of scalar and vector (2 slots each) fields.
    //! @param mesh1d mesh; must outlive this object.
    //! @param haloSize_1D number of nodes sent across each end (1 <= haloSize_1D <= Np).
    //! @throws std::invalid_argument on an invalid argument (see MeshFieldCommBase).
    MeshFieldComm1D(MPI_Comm comm, int sfield_num, int hvfield_num, const mesh::MeshBase1D& mesh1d,
                    int haloSize_1D = 1);

    const mesh::MeshBase1D& Mesh1D() const noexcept { return *mesh1d_; }
    int HaloSize1D() const noexcept { return haloSize_1D_; }

private:
    const mesh::MeshBase1D* mesh1d_ = nullptr;
    int haloSize_1D_ = 1;
};

}  // namespace data
}  // namespace FElib
