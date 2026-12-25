/*
 * @par Description
 * See atmos_mesh.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_mesh.hpp"

#include <stdexcept>

#include "felib/file.hpp"

namespace ScaleDG {

using namespace FElib;
namespace fd = FElib::fluid_dyn_solver;

AtmosMesh::AtmosMesh(const common::ProcContext& proc, const MeshParams& prm)
    : proc_(proc), elem_(prm.PolyOrder_h, prm.PolyOrder_v, prm.LumpedMassMatFlag)
{
    if (prm.Element_operation_type == "TensorProd3D") {
        op_tp_ = std::make_unique<element::ElementOperationTensorProd3D>(elem_);
    } else {
        op_gen_ = std::make_unique<element::ElementOperationGeneral>(elem_);
    }
}

common::NamelistVars AtmosMesh::NamelistVarsOf(MeshParams& p)
{
#define NML(v) {#v, p.v}
    return {NML(dom_zmin), NML(dom_zmax), NML(FZ), NML(isPeriodicZ), NML(NeZ), NML(PolyOrder_h), NML(PolyOrder_v),
            NML(LumpedMassMatFlag), NML(Element_operation_type), NML(SpMV_storage_format), NML(TOPO_IN_BASENAME),
            NML(TOPO_IN_VARNAME), NML(VERTICAL_COORD_NAME), NML(COMM_USE_MPI_PC), NML(COMM_USE_MPI_PC_FUJITSU_EXT)};
#undef NML
}

void AtmosMesh::CheckParams(MeshParams& p)
{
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
}

void AtmosMesh::SetupTopography()
{
    topography_.emplace("topo", Mesh().Mesh2D());
    const MeshParams& prm = Params();
    if (!prm.TOPO_IN_BASENAME.empty()) {
        ReadTopography(prm.TOPO_IN_BASENAME, prm.TOPO_IN_VARNAME);
    } else {
        for (int n = 0; n < Mesh().LocalMeshNum(); ++n) {
            const auto h = topography_->Topo().Local(n).val();
            for (std::size_t i = 0; i < h.size(); ++i) h.data()[i] = prm.dom_zmin;
        }
    }
    SetupVCoordinate();
}

void AtmosMesh::ReadTopography(const std::string& basename, const std::string& varname)
{
    file::FileBaseMeshField file(1, Mesh().Mesh2D());
    file.Open(basename, proc_.myrank);
    file.ReadVar(mesh::MeshBase2D::kDimTypeID_XY, varname, topography_->Topo());
    file.Close();
}

fd::ElemOpRef AtmosMesh::Op() const
{
    if (op_tp_) return fd::ElemOpRef{op_tp_.get()};
    return fd::ElemOpRef{op_gen_.get()};
}

}  // namespace ScaleDG
