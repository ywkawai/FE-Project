/*
 * @par Description
 * See atmos_mesh_gm.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_mesh_gm.hpp"

#include "felib/meshfield_comm.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField3D;

AtmosMeshGM::AtmosMeshGM(const common::ProcContext& proc, const std::string& conf)
    : AtmosMeshGM(proc, ReadMeshParamsGM(conf, {"PARAM_ATMOS_MESH", "SHALLOW_ATM_APPROX_FLAG", "ATMOS_MESH_setup"},
                                         proc.nprocs))
{
}

AtmosMeshGM::AtmosMeshGM(const common::ProcContext& proc, const MeshParamsGM& prm)
    : AtmosMesh(proc, prm),
      prm_(prm),
      mesh_(MakeMesh(prm_, Elem(), proc))
{
    SetupTopography();
}

void AtmosMeshGM::SetupVCoordinate()
{
    data::MeshFieldCommCubedSphereDom2D comm2D(Proc().comm, 1, 0, 0, mesh_.MeshCubedSphere2D());
    data::MeshFieldCommCubedSphereDom3D comm3D(Proc().comm, 2, 1, 0, mesh_);
    Topography().SetVCoordinate(mesh_, mesh::meshutil_vcoord::VCoordTypeID(prm_.VERTICAL_COORD_NAME),
                                mesh_.zmax_gl(), comm3D, comm2D);
}

std::unique_ptr<data::MeshFieldCommBase> AtmosMeshGM::MakeComm(int sfield_num, int hvfield_num,
                                                               int htensorfield_num) const
{
    return std::make_unique<data::MeshFieldCommCubedSphereDom3D>(Proc().comm, sfield_num, hvfield_num, htensorfield_num,
                                                                 mesh_);
}

void AtmosMeshGM::CalcUVmet(const MeshField3D& U, const MeshField3D& V, MetComponent comp, MeshField3D& out) const
{
    const bool eastward = (comp == MetComponent::kEastward);
    for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
        const auto m = mesh_.LocalMesh(n).DeviceData();
        const common::CubedSphereCoordCnv cnv(mesh_.LocalMesh(n).PanelID());
        const auto u = U.Local(n).DeviceData().val;
        const auto v = V.Local(n).DeviceData().val;
        const auto dst = out.Local(n).DeviceData().val;
        utility::ParallelFor(dst.extent(0), m.Ne, [=](std::size_t p, std::size_t ke) {
            const common::Vec2 met = cnv.CS2LonLatVec(m.pos_en(p, ke, 0), m.pos_en(p, ke, 1), m.gam(p, ke),
                                                      {u(p, ke), v(p, ke)});
            dst(p, ke) = eastward ? met.v1 : met.v2;
        });
    }
    utility::Fence();
}

}  // namespace ScaleDG
