/*
 * @par Description
 * See atmos_mesh_rm.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_mesh_rm.hpp"

#include "felib/meshfield_comm.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField3D;

AtmosMeshRM::AtmosMeshRM(const common::ProcContext& proc, const std::string& conf)
    : AtmosMeshRM(proc, ReadMeshParamsRM(conf, {"PARAM_ATMOS_MESH", "", "AtmosMeshRM_mesh_setup"}, proc.nprocs))
{
}

AtmosMeshRM::AtmosMeshRM(const common::ProcContext& proc, const MeshParamsRM& prm)
    : AtmosMesh(proc, prm),
      prm_(prm),
      mesh_(MakeMesh(prm_, Elem(), proc))
{
    SetupTopography();
}

void AtmosMeshRM::SetupVCoordinate()
{
    data::MeshFieldCommRectDom2D comm2D(Proc().comm, 1, 0, 0, mesh_.MeshRect2D());
    data::MeshFieldCommCubeDom3D comm3D(Proc().comm, 4, 0, 0, mesh_);
    Topography().SetVCoordinate(mesh_, mesh::meshutil_vcoord::VCoordTypeID(prm_.VERTICAL_COORD_NAME),
                                mesh_.zmax_gl(), comm3D, comm2D);
}

std::unique_ptr<data::MeshFieldCommBase> AtmosMeshRM::MakeComm(int sfield_num, int hvfield_num,
                                                               int htensorfield_num) const
{
    return std::make_unique<data::MeshFieldCommCubeDom3D>(Proc().comm, sfield_num, hvfield_num, htensorfield_num,
                                                                 mesh_);
}

void AtmosMeshRM::CalcUVmet(const MeshField3D& U, const MeshField3D& V, MetComponent comp, MeshField3D& out) const
{
    const MeshField3D& in = (comp == MetComponent::kEastward) ? U : V;
    for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
        const auto src = in.Local(n).DeviceData().val;
        const auto dst = out.Local(n).DeviceData().val;
        utility::ParallelFor(dst.extent(0), static_cast<std::size_t>(mesh_.LocalMesh(n).Ne()),
                             [=](std::size_t p, std::size_t ke) { dst(p, ke) = src(p, ke); });
    }
    utility::Fence();
}

}  // namespace ScaleDG
