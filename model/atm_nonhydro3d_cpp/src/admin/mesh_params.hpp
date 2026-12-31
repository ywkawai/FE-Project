/*
 * @par Description
 * The settings of the 3D meshes of the components, and the meshes made from them. The atmosphere and the ocean have the
 * same parameters in their own namelists (PARAM_ATMOS_MESH and PARAM_OCEAN_MESH; mod_atmos_mesh_{rm,gm} and
 * mod_ocean_mesh_{rm,gm} of model/atm_nonhydro3d).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"

namespace ScaleDG {

using Real = double;

//! The parameters of the mesh common to the regional and global modes (the defaults are those of Fortran).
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

//! The parameters of the regional mode.
struct MeshParamsRM : MeshParams {
    Real dom_xmin = 0.0, dom_xmax = 100.0e3;
    Real dom_ymin = 0.0, dom_ymax = 100.0e3;
    bool isPeriodicX = true, isPeriodicY = true;
    int NeX = 2, NeY = 2;
    int NprcX = 1, NprcY = 1;
};

//! The parameters of the global mode.
struct MeshParamsGM : MeshParams {
    bool shallow_approx = true;  //!< SHALLOW_ATM_APPROX_FLAG or SHALLOW_OCN_APPROX_FLAG
    int NeGX = 2, NeGY = 2;      //!< number of elements of each panel
    int NLocalMeshPerPrc = 6;    //!< number of tiles of each process
    int Nprc = 1;
};

//! The namelist of the mesh of a component.
struct MeshNamelist {
    std::string group;         //!< name of the namelist, such as PARAM_ATMOS_MESH
    std::string shallow_flag;  //!< name of SHALLOW_ATM_APPROX_FLAG in it; only for the global mode
    std::string log_label;     //!< label of the messages in the log file
};

//! Reads the parameters. FZ has NeZ+1 values, or is empty.
//! @throws std::invalid_argument for an unsupported setting, or if the number of processes in it is not nprocs.
MeshParamsRM ReadMeshParamsRM(const std::string& conf, const MeshNamelist& nml, int nprocs);
MeshParamsGM ReadMeshParamsGM(const std::string& conf, const MeshNamelist& nml, int nprocs);

//! Makes the mesh, without topography.
//! @param elem element of the orders in prm; must outlive the mesh.
FElib::mesh::MeshCubeDom3D MakeMesh(const MeshParamsRM& prm, const FElib::element::HexahedralElement& elem,
                                    const FElib::common::ProcContext& proc);
//! The radius of the sphere is that of the planet (PARAM_CONST).
FElib::mesh::MeshCubedSphereDom3D MakeMesh(const MeshParamsGM& prm, const FElib::element::HexahedralElement& elem,
                                           const FElib::common::ProcContext& proc);

}  // namespace ScaleDG
