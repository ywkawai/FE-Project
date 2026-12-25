/*
 * @par Description
 * The mesh of the atmosphere in the global mode (mod_atmos_mesh_gm of
 * model/atm_nonhydro3d): the cubed-sphere mesh of PARAM_ATMOS_MESH, with the planetary
 * radius of PARAM_CONST. See atmos_mesh.hpp for the rest.
 *
 * Not supported (std::invalid_argument):
 *  - the deep atmosphere (SHALLOW_ATM_APPROX_FLAG = .false.)
 *  - isPeriodicZ = .true. (Fortran ignores it)
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <string>

#include "atmos/atmos_mesh.hpp"

namespace ScaleDG {

//! PARAM_ATMOS_MESH of the global mode (mod_atmos_mesh_gm; the defaults are those of Fortran).
struct MeshParamsGM : MeshParams {
    bool SHALLOW_ATM_APPROX_FLAG = true;
    int NeGX = 2, NeGY = 2;    //!< number of elements of each panel
    int NLocalMeshPerPrc = 6;  //!< number of tiles of each process
    int Nprc = 1;
};

class AtmosMeshGM final : public AtmosMesh {
public:
    //! Reads PARAM_ATMOS_MESH and makes the mesh.
    //! @throws std::invalid_argument for an unsupported setting, or if Nprc is not the number of processes.
    AtmosMeshGM(const FElib::common::ProcContext& proc, const std::string& conf);

    const FElib::mesh::MeshCubedSphereDom3D& Mesh() const noexcept override { return mesh_; }
    const MeshParamsGM& Params() const noexcept override { return prm_; }
    void SetupVCoordinate() override;
    std::unique_ptr<FElib::data::MeshFieldCommBase> MakeComm(int sfield_num, int hvfield_num,
                                                             int htensorfield_num) const override;
    void CalcUVmet(const FElib::data::MeshField3D& U, const FElib::data::MeshField3D& V, MetComponent comp,
                   FElib::data::MeshField3D& out) const override;

private:
    AtmosMeshGM(const FElib::common::ProcContext& proc, const MeshParamsGM& prm);
    static MeshParamsGM ReadParams(const std::string& conf, int nprocs);

    MeshParamsGM prm_;
    FElib::mesh::MeshCubedSphereDom3D mesh_;
};

}  // namespace ScaleDG
