/*
 * @par Description
 * See ocean_mesh.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "ocean/ocean_mesh.hpp"

#include <stdexcept>

namespace ScaleDG {

using namespace FElib;

OceanMesh::OceanMesh(const common::ProcContext& proc, const std::string& conf, const std::string& type)
{
    const MeshNamelist nml{"PARAM_OCEAN_MESH", "SHALLOW_OCN_APPROX_FLAG", "OCEAN_MESH_setup"};
    const auto make_elem = [&](const MeshParams& p) {
        if (!p.TOPO_IN_BASENAME.empty()) {
            throw std::invalid_argument("PARAM_OCEAN_MESH: the topography (TOPO_IN_BASENAME) is not supported");
        }
        elem_ = std::make_unique<element::HexahedralElement>(p.PolyOrder_h, p.PolyOrder_v, p.LumpedMassMatFlag);
    };
    // The meshes cannot be moved: they are made in place from the return value.
    if (type == "REGIONAL") {
        const MeshParamsRM p = ReadMeshParamsRM(conf, nml, proc.nprocs);
        make_elem(p);
        mesh_.reset(new mesh::MeshCubeDom3D(MakeMesh(p, *elem_, proc)));
    } else if (type == "GLOBAL") {
        const MeshParamsGM p = ReadMeshParamsGM(conf, nml, proc.nprocs);
        make_elem(p);
        mesh_.reset(new mesh::MeshCubedSphereDom3D(MakeMesh(p, *elem_, proc)));
    } else {
        throw std::invalid_argument("PARAM_OCEAN: OCEAN_MESH_TYPE must be REGIONAL or GLOBAL: " + type);
    }
}

}  // namespace ScaleDG
