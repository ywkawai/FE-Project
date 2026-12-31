/*
 * @par Description
 * The mesh of the ocean (mod_ocean_mesh, mod_ocean_mesh_rm and mod_ocean_mesh_gm of model/atm_nonhydro3d):
 * the settings of PARAM_OCEAN_MESH, the element and the mesh of the regional or global mode.
 *
 * Differences from the Fortran version:
 *  - The topography is not supported (std::invalid_argument with TOPO_IN_BASENAME). Fortran reads it, but does
 *    not use it.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <string>

#include "admin/mesh_params.hpp"
#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"

namespace ScaleDG {

class OceanMesh {
public:
    //! Reads PARAM_OCEAN_MESH and makes the mesh.
    //! @param type OCEAN_MESH_TYPE: REGIONAL or GLOBAL.
    //! @throws std::invalid_argument for an unsupported setting.
    OceanMesh(const FElib::common::ProcContext& proc, const std::string& conf, const std::string& type);
    OceanMesh(const OceanMesh&) = delete;
    OceanMesh& operator=(const OceanMesh&) = delete;

    const FElib::mesh::MeshBase3D& Mesh() const noexcept { return *mesh_; }
    const FElib::element::HexahedralElement& Elem() const noexcept { return *elem_; }

private:
    std::unique_ptr<FElib::element::HexahedralElement> elem_;
    std::unique_ptr<FElib::mesh::MeshBase3D> mesh_;
};

}  // namespace ScaleDG
