/*
 * @par Description
 * The base class of the meshes of the atmosphere (mod_atmos_mesh of
 * model/atm_nonhydro3d): the element, the element operation and the topography, which
 * the regional mode (AtmosMeshRM) and the global mode (AtmosMeshGM) have in common. What
 * depends on the horizontal coordinates belongs to the derived classes.
 *
 * The topography is read from the file TOPO_IN_BASENAME, or is dom_zmin. The preprocess
 * MkTopo changes it, and sets the vertical coordinate again.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "mesh/scale_mesh_topography.hpp"

namespace ScaleDG {

using Real = double;

//! The parameters of PARAM_ATMOS_MESH common to the regional and global modes (the defaults are those of Fortran).
struct MeshParams {
    Real dom_zmin = 0.0, dom_zmax = 10.0e3;
    std::vector<Real> FZ;  //!< z of the element boundaries (the first NeZ+1 values); empty: uniform
    bool isPeriodicZ = false;
    int NeZ = 2;
    int PolyOrder_h = 2, PolyOrder_v = 2;
    bool LumpedMassMatFlag = false;
    std::string Element_operation_type = "General";
    std::string SpMV_storage_format = "ELL";
    std::string TOPO_IN_BASENAME = "";
    std::string TOPO_IN_VARNAME = "topo";
    std::string VERTICAL_COORD_NAME = "TERRAIN_FOLLOWING";
    bool COMM_USE_MPI_PC = false;
    bool COMM_USE_MPI_PC_FUJITSU_EXT = false;
};

class AtmosMesh {
public:
    virtual ~AtmosMesh() = default;
    AtmosMesh(const AtmosMesh&) = delete;
    AtmosMesh& operator=(const AtmosMesh&) = delete;

    virtual const FElib::mesh::MeshBase3D& Mesh() const noexcept = 0;
    virtual const MeshParams& Params() const noexcept = 0;
    const FElib::element::HexahedralElement& Elem() const noexcept { return elem_; }
    //! The element operation of Element_operation_type (TensorProd3D or General).
    FElib::fluid_dyn_solver::ElemOpRef Op() const;

    //! The topography. SetupVCoordinate must be called after it is changed.
    FElib::mesh::MeshTopography& Topography() noexcept { return *topography_; }
    const FElib::mesh::MeshTopography& Topography() const noexcept { return *topography_; }
    //! Reads the topography from a file (Fortran Read_topography_file).
    void ReadTopography(const std::string& basename, const std::string& varname);
    //! Sets the metrics of the vertical coordinate over the topography (Fortran Setup_vcoordinate).
    virtual void SetupVCoordinate() = 0;

    //! The halo exchange of scalar, horizontal vector and horizontal tensor fields on the mesh (Fortran
    //! Create_communicator). Collective.
    virtual std::unique_ptr<FElib::data::MeshFieldCommBase> MakeComm(int sfield_num, int hvfield_num,
                                                                     int htensorfield_num) const = 0;

    //! The components of a horizontal vector in the (lon, lat) coordinates (Fortran Calc_UVmet).
    enum class MetComponent { kEastward, kNorthward };
    //! One of them, from the components U, V in the coordinates of the mesh, over the interior.
    //! For the regional mesh, they are U and V.
    virtual void CalcUVmet(const FElib::data::MeshField3D& U, const FElib::data::MeshField3D& V, MetComponent comp,
                           FElib::data::MeshField3D& out) const = 0;

protected:
    AtmosMesh(const FElib::common::ProcContext& proc, const MeshParams& prm);

    //! The bindings of the common parameters, to which the derived classes add their own.
    static FElib::common::NamelistVars NamelistVarsOf(MeshParams& prm);
    //! Checks the common parameters, and drops the values of FZ after the first NeZ+1.
    //! @throws std::invalid_argument for an unsupported setting.
    static void CheckParams(MeshParams& prm);
    //! Makes the topography of Params() and sets the vertical coordinate. The derived classes
    //! call it at the end of their constructor.
    void SetupTopography();

    const FElib::common::ProcContext& Proc() const noexcept { return proc_; }

private:
    FElib::common::ProcContext proc_;
    FElib::element::HexahedralElement elem_;
    std::unique_ptr<FElib::element::ElementOperationTensorProd3D> op_tp_;
    std::unique_ptr<FElib::element::ElementOperationGeneral> op_gen_;
    std::optional<FElib::mesh::MeshTopography> topography_;  // made by SetupTopography
};

}  // namespace ScaleDG
