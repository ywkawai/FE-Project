/*
 * @par Description
 * See atmos_mesh.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_mesh.hpp"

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
