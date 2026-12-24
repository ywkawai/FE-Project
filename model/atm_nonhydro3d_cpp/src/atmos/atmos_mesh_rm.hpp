/*
 * @par Description
 * The mesh of the atmosphere in the regional mode (mod_atmos_mesh_rm of
 * model/atm_nonhydro3d): the box mesh of PARAM_ATMOS_MESH, the element operation
 * and the vertical coordinate over the topography.
 *
 * The topography is read from the file TOPO_IN_BASENAME, or is dom_zmin. The preprocess
 * MkTopo changes it, and sets the vertical coordinate again.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "mesh/scale_mesh_topography.hpp"

namespace ScaleDG {

using Real = double;

//! PARAM_ATMOS_MESH (mod_atmos_mesh_rm; the defaults are those of Fortran).
struct MeshParams {
    Real dom_xmin = 0.0, dom_xmax = 100.0e3;
    Real dom_ymin = 0.0, dom_ymax = 100.0e3;
    Real dom_zmin = 0.0, dom_zmax = 10.0e3;
    std::vector<Real> FZ;  //!< z of the element boundaries (the first NeZ+1 values); empty: uniform
    bool isPeriodicX = true, isPeriodicY = true, isPeriodicZ = false;
    int NeX = 2, NeY = 2, NeZ = 2;
    int PolyOrder_h = 2, PolyOrder_v = 2;
    bool LumpedMassMatFlag = false;
    std::string Element_operation_type = "General";
    std::string SpMV_storage_format = "ELL";
    int NprcX = 1, NprcY = 1;
    std::string TOPO_IN_BASENAME = "";
    std::string TOPO_IN_VARNAME = "topo";
    std::string VERTICAL_COORD_NAME = "TERRAIN_FOLLOWING";
    bool COMM_USE_MPI_PC = false;
    bool COMM_USE_MPI_PC_FUJITSU_EXT = false;
};

class AtmosMeshRM {
public:
    //! Reads PARAM_ATMOS_MESH and makes the mesh.
    //! @throws std::invalid_argument for an unsupported setting, or if NprcX * NprcY is not the number of processes.
    AtmosMeshRM(const FElib::common::ProcContext& proc, const std::string& conf);
    AtmosMeshRM(const AtmosMeshRM&) = delete;
    AtmosMeshRM& operator=(const AtmosMeshRM&) = delete;

    const FElib::element::HexahedralElement& Elem() const noexcept { return elem_; }
    const FElib::mesh::MeshCubeDom3D& Mesh() const noexcept { return mesh_; }
    //! The element operation of Element_operation_type (TensorProd3D or General).
    FElib::fluid_dyn_solver::ElemOpRef Op() const;
    const MeshParams& Params() const noexcept { return prm_; }

    //! The topography. SetupVCoordinate must be called after it is changed.
    FElib::mesh::MeshTopography& Topography() noexcept { return topography_; }
    const FElib::mesh::MeshTopography& Topography() const noexcept { return topography_; }
    //! Reads the topography from a file (Fortran Read_topography_file).
    void ReadTopography(const std::string& basename, const std::string& varname);
    //! Sets the metrics of the vertical coordinate over the topography (Fortran Setup_vcoordinate).
    void SetupVCoordinate();

private:
    FElib::common::ProcContext proc_;
    MeshParams prm_;
    FElib::element::HexahedralElement elem_;
    FElib::mesh::MeshCubeDom3D mesh_;
    FElib::mesh::MeshTopography topography_;
    std::unique_ptr<FElib::element::ElementOperationTensorProd3D> op_tp_;
    std::unique_ptr<FElib::element::ElementOperationGeneral> op_gen_;
};

}  // namespace ScaleDG
