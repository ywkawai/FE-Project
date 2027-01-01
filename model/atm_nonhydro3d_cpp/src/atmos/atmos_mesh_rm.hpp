/*
 * @par Description
 * The mesh of the atmosphere in the regional mode (mod_atmos_mesh_rm of
 * model/atm_nonhydro3d): the box mesh of PARAM_ATMOS_MESH. See atmos_mesh.hpp for the rest.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <string>

#include "atmos/atmos_mesh.hpp"

namespace ScaleDG {

class AtmosMeshRM final : public AtmosMesh {
public:
    //! Reads PARAM_ATMOS_MESH and makes the mesh.
    //! @throws std::invalid_argument for an unsupported setting, or if NprcX * NprcY is not the number of processes.
    AtmosMeshRM(const FElib::common::ProcContext& proc, const std::string& conf);

    const FElib::mesh::MeshCubeDom3D& Mesh() const noexcept override { return mesh_; }
    const MeshParamsRM& Params() const noexcept override { return prm_; }
    void SetupVCoordinate() override;
    std::unique_ptr<FElib::data::MeshFieldCommBase> MakeComm(int sfield_num, int hvfield_num,
                                                             int htensorfield_num) const override;
    void CalcUVmet(const FElib::data::MeshField3D& U, const FElib::data::MeshField3D& V, MetComponent comp,
                   FElib::data::MeshField3D& out) const override;

private:
    AtmosMeshRM(const FElib::common::ProcContext& proc, const MeshParamsRM& prm);

    MeshParamsRM prm_;
    FElib::mesh::MeshCubeDom3D mesh_;
};

}  // namespace ScaleDG
