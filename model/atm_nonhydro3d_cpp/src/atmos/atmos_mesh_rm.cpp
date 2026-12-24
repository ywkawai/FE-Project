/*
 * @par Description
 * See atmos_mesh_rm.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_mesh_rm.hpp"

#include <stdexcept>

#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

namespace ScaleDG {

using namespace FElib;
namespace fd = FElib::fluid_dyn_solver;
using data::MeshField2D;
using data::MeshField3D;

namespace {

MeshParams ReadMeshParams(const std::string& conf, int nprocs)
{
    MeshParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_ATMOS_MESH",
                         {NML(dom_xmin), NML(dom_xmax), NML(dom_ymin), NML(dom_ymax), NML(dom_zmin), NML(dom_zmax),
                          NML(FZ), NML(isPeriodicX), NML(isPeriodicY), NML(isPeriodicZ), NML(NeX), NML(NeY), NML(NeZ),
                          NML(PolyOrder_h), NML(PolyOrder_v), NML(LumpedMassMatFlag), NML(Element_operation_type),
                          NML(SpMV_storage_format), NML(NprcX), NML(NprcY), NML(TOPO_IN_BASENAME),
                          NML(TOPO_IN_VARNAME), NML(VERTICAL_COORD_NAME), NML(COMM_USE_MPI_PC),
                          NML(COMM_USE_MPI_PC_FUJITSU_EXT)},
                         "AtmosMeshRM_mesh_setup");
#undef NML
    if (!p.FZ.empty()) throw std::invalid_argument("PARAM_ATMOS_MESH: FZ is not supported");
    if (!p.TOPO_IN_BASENAME.empty()) throw std::invalid_argument("PARAM_ATMOS_MESH: TOPO_IN_BASENAME is not supported");
    if (p.VERTICAL_COORD_NAME != "TERRAIN_FOLLOWING") {
        throw std::invalid_argument("PARAM_ATMOS_MESH: VERTICAL_COORD_NAME must be TERRAIN_FOLLOWING");
    }
    if (p.Element_operation_type != "TensorProd3D" && p.Element_operation_type != "General") {
        throw std::invalid_argument("PARAM_ATMOS_MESH: unknown Element_operation_type " + p.Element_operation_type);
    }
    if (p.NprcX * p.NprcY != nprocs) {
        throw std::invalid_argument("PARAM_ATMOS_MESH: NprcX * NprcY must be the number of processes");
    }
    return p;
}

}  // namespace

AtmosMeshRM::AtmosMeshRM(const common::ProcContext& proc, const std::string& conf)
    : prm_(ReadMeshParams(conf, proc.nprocs)),
      elem_(prm_.PolyOrder_h, prm_.PolyOrder_v, prm_.LumpedMassMatFlag),
      mesh_(prm_.NprcX * prm_.NeX, prm_.NprcY * prm_.NeY, prm_.NeZ, prm_.dom_xmin, prm_.dom_xmax, prm_.dom_ymin,
            prm_.dom_ymax, prm_.dom_zmin, prm_.dom_zmax, prm_.isPeriodicX, prm_.isPeriodicY, prm_.isPeriodicZ, elem_, 1,
            prm_.NprcX, prm_.NprcY, proc.nprocs, proc.myrank)
{
    if (prm_.Element_operation_type == "TensorProd3D") {
        op_tp_ = std::make_unique<element::ElementOperationTensorProd3D>(elem_);
    } else {
        op_gen_ = std::make_unique<element::ElementOperationGeneral>(elem_);
    }
    SetupVCoordinate(proc.comm);
}

void AtmosMeshRM::SetupVCoordinate(MPI_Comm comm)
{
    // The vertical coordinate on a flat terrain (topography 0; Fortran Setup_vcoordinate).
    MeshField2D topo("topo", "m", mesh_.MeshRect2D());
    topo.UpdateDevice();
    data::MeshFieldCommRectDom2D comm2D(comm, 1, 0, 0, mesh_.MeshRect2D());
    comm2D.Put({&topo}, 0);
    comm2D.Exchange();
    comm2D.Get({&topo}, 0);
    topo.UpdateHost();
    MeshField3D G13("G13", "1", mesh_), G23("G23", "1", mesh_), zlev("zlev", "m", mesh_), GsqrtV("GsqrtV", "1", mesh_);
    for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
        mesh::meshutil_vcoord::GetMetric(G13.Local(n).val(), G23.Local(n).val(), zlev.Local(n).val(),
                                         GsqrtV.Local(n).val(), topo.Local(n).val(), prm_.dom_zmax,
                                         mesh::meshutil_vcoord::kTerrainFollowingID, mesh_.LocalMesh(n),
                                         mesh_.MeshRect2D().LocalMesh(n));
    }
    // the halos, as in Fortran (MeshTopography_SetVCoordinate)
    data::MeshFieldCommCubeDom3D comm3D(comm, 4, 0, 0, mesh_);
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateDevice();
    comm3D.Put({&zlev, &GsqrtV, &G13, &G23}, 0);
    comm3D.Exchange();
    comm3D.Get({&zlev, &GsqrtV, &G13, &G23}, 0);
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateHost();
    for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
        mesh_.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), G13.Local(n).val(),
                                     G23.Local(n).val());
    }
}

fd::ElemOpRef AtmosMeshRM::Op() const
{
    if (op_tp_) return fd::ElemOpRef{op_tp_.get()};
    return fd::ElemOpRef{op_gen_.get()};
}

}  // namespace ScaleDG
