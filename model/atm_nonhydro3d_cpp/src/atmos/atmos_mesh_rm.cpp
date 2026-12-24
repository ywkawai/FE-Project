/*
 * @par Description
 * See atmos_mesh_rm.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_mesh_rm.hpp"

#include <stdexcept>

#include "felib/file.hpp"
#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

namespace ScaleDG {

using namespace FElib;
namespace fd = FElib::fluid_dyn_solver;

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
    if (!p.FZ.empty()) {
        // Fortran uses the uniform levels, without a message, if the values are not enough.
        if (p.FZ.size() < static_cast<std::size_t>(p.NeZ) + 1) {
            throw std::invalid_argument("PARAM_ATMOS_MESH: FZ must have NeZ+1 values");
        }
        p.FZ.resize(static_cast<std::size_t>(p.NeZ) + 1);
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
    : proc_(proc),
      prm_(ReadMeshParams(conf, proc.nprocs)),
      elem_(prm_.PolyOrder_h, prm_.PolyOrder_v, prm_.LumpedMassMatFlag),
      mesh_(prm_.NprcX * prm_.NeX, prm_.NprcY * prm_.NeY, prm_.NeZ, prm_.dom_xmin, prm_.dom_xmax, prm_.dom_ymin,
            prm_.dom_ymax, prm_.dom_zmin, prm_.dom_zmax, prm_.isPeriodicX, prm_.isPeriodicY, prm_.isPeriodicZ, elem_, 1,
            prm_.NprcX, prm_.NprcY, proc.nprocs, proc.myrank, prm_.FZ),
      topography_("topo", mesh_.MeshRect2D())
{
    if (prm_.Element_operation_type == "TensorProd3D") {
        op_tp_ = std::make_unique<element::ElementOperationTensorProd3D>(elem_);
    } else {
        op_gen_ = std::make_unique<element::ElementOperationGeneral>(elem_);
    }
    if (!prm_.TOPO_IN_BASENAME.empty()) {
        ReadTopography(prm_.TOPO_IN_BASENAME, prm_.TOPO_IN_VARNAME);
    } else {
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto h = topography_.Topo().Local(n).val();
            for (std::size_t i = 0; i < h.size(); ++i) h.data()[i] = prm_.dom_zmin;
        }
    }
    SetupVCoordinate();
}

void AtmosMeshRM::ReadTopography(const std::string& basename, const std::string& varname)
{
    file::FileBaseMeshField file(1, mesh_.MeshRect2D());
    file.Open(basename, proc_.myrank);
    file.ReadVar(mesh::MeshBase2D::kDimTypeID_XY, varname, topography_.Topo());
    file.Close();
}

void AtmosMeshRM::SetupVCoordinate()
{
    data::MeshFieldCommRectDom2D comm2D(proc_.comm, 1, 0, 0, mesh_.MeshRect2D());
    data::MeshFieldCommCubeDom3D comm3D(proc_.comm, 4, 0, 0, mesh_);
    topography_.SetVCoordinate(mesh_, mesh::meshutil_vcoord::VCoordTypeID(prm_.VERTICAL_COORD_NAME), mesh_.zmax_gl(),
                               comm3D, comm2D);
}

fd::ElemOpRef AtmosMeshRM::Op() const
{
    if (op_tp_) return fd::ElemOpRef{op_tp_.get()};
    return fd::ElemOpRef{op_gen_.get()};
}

}  // namespace ScaleDG
