/*
 * @par Description
 * The parts of a thin C++ version of the regional atmospheric model
 * model/atm_nonhydro3d (scale-dg, scale-dg_init) shared by dg_init and dg_run:
 *   AtmosMesh   the mesh of PARAM_ATMOS_MESH (mod_atmos_mesh_rm), with a flat
 *               terrain, and the element operation;
 *   AtmosVars   the prognostic and auxiliary variables of the dynamical core
 *               (mod_atmos_vars, mod_atmos_vars_container, for the dry RHOT HEVE
 *               scheme), the restart data, the diagnostic variables and the
 *               range check.
 * The names, descriptions and units of the variables and the order of the
 * restart variables are those of the Fortran model, so that the files can be
 * compared.
 *
 * Only what the test case inertia_gravity_wave uses is supported: a dry
 * atmosphere (QA = 0) without physics, a flat terrain, the vertical coordinate
 * TERRAIN_FOLLOWING, the REGIONAL mesh. Other settings throw std::invalid_argument.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"

namespace FElibSample {
namespace atm {

using Real = double;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
namespace fd = FElib::fluid_dyn_solver;

//! PARAM_ATMOS_MESH (mod_atmos_mesh_rm; the defaults are those of Fortran).
struct MeshParams {
    Real dom_xmin = 0.0, dom_xmax = 100.0e3;
    Real dom_ymin = 0.0, dom_ymax = 100.0e3;
    Real dom_zmin = 0.0, dom_zmax = 10.0e3;
    std::vector<Real> FZ;  //!< not supported (the levels are uniform)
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
//! Reads PARAM_ATMOS_MESH. @throws std::invalid_argument for an unsupported setting.
MeshParams ReadMeshParams(const std::string& conf);

//! The mesh of the atmosphere (Fortran AtmosMeshRM with Setup_vcoordinate on a flat terrain).
class AtmosMesh {
public:
    //! The mesh, the element operation (TensorProd3D or General) and the
    //! metrics of the vertical coordinate (zero topography).
    AtmosMesh(const FElib::common::ProcContext& proc, const MeshParams& prm);
    AtmosMesh(const AtmosMesh&) = delete;
    AtmosMesh& operator=(const AtmosMesh&) = delete;

    const FElib::element::HexahedralElement& Elem() const noexcept { return elem_; }
    const FElib::mesh::MeshCubeDom3D& Mesh() const noexcept { return mesh_; }
    fd::ElemOpRef Op() const;
    const MeshParams& Params() const noexcept { return prm_; }

private:
    MeshParams prm_;
    FElib::element::HexahedralElement elem_;
    FElib::mesh::MeshCubeDom3D mesh_;
    std::unique_ptr<FElib::element::ElementOperationTensorProd3D> op_tp_;
    std::unique_ptr<FElib::element::ElementOperationGeneral> op_gen_;
};

//! Description of a variable (Fortran VariableInfo: name, description, unit).
struct VarInfo {
    const char* name;
    const char* desc;
    const char* unit;
};

//! The variables of the atmosphere (Fortran AtmosVars with its container).
class AtmosVars {
public:
    //! Prognostic variables, in the order of the Fortran IDs (PRGVAR_*_ID).
    enum Prg { DDENS, THERM, MOMZ, MOMX, MOMY, kPrgNum };
    //! Auxiliary variables (AUXVAR_*_ID).
    enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES, PT, Rtot, CVtot, CPtot, Qdry, PRES_hyd_REF, kAuxNum };
    static const VarInfo kPrgInfo[kPrgNum];
    static const VarInfo kAuxInfo[kAuxNum];
    //! Number of the variables of the component ATMOS of the restart file (Fortran Setup_restartfile).
    static constexpr int kRestartVarNum = 15;

    explicit AtmosVars(const AtmosMesh& mesh);
    AtmosVars(const AtmosVars&) = delete;
    AtmosVars& operator=(const AtmosVars&) = delete;

    MeshField3D& PrgVar(int i) { return prg_.at(static_cast<std::size_t>(i)); }
    MeshField3D& AuxVar(int i) { return aux_.at(static_cast<std::size_t>(i)); }
    const MeshField3D& PrgVar(int i) const { return prg_.at(static_cast<std::size_t>(i)); }
    const MeshField3D& AuxVar(int i) const { return aux_.at(static_cast<std::size_t>(i)); }
    fd::PrgVars DynPrg();
    fd::AuxVars DynAux();
    fd::PhyTends DynTends() const;

    //! The specific heats of the dry air (Fortran Calc_SpecificHeat with QA = 0;
    //! MKINIT): Rtot = Rdry, CVtot = CVdry, CPtot = CPdry, Qdry = 1 (interior).
    void SetDryAir();

    //! Writes the restart data (Fortran Write_restart_file_prep, _file, _post):
    //! the prognostic variables, PRES_hyd and DENS_hyd, at the current time.
    //! Nothing if the output is off.
    void WriteRestart(FElib::file::FileRestartMeshFieldComponent& rst, MPI_Comm comm);
    //! Reads the restart data and sets the auxiliary variables (Fortran
    //! Read_restart_file: the specific heats, THERM_hyd, PRES, PRES_hyd_REF = 0).
    void ReadRestart(FElib::file::FileRestartMeshFieldComponent& rst);

    //! A diagnostic variable (Fortran vars_calc_diagnoseVar_lc) into out, over
    //! the interior: DENS, U, V, W, T, PT, PRES_diff, ENGK, ENGP, ENGI, ENGT.
    //! @throws std::invalid_argument for another name.
    void CalcDiagVar(const std::string& name, MeshField3D& out) const;

    //! The range check of Fortran Check (VALCHECK of DDENS, MOMZ, MOMX, MOMY on
    //! the interior; the statistics of U, V, W written to the log by Fortran
    //! are not computed). @throws std::runtime_error with a value out of range or NaN.
    void CheckRange() const;

private:
    const AtmosMesh* mesh_;
    std::vector<MeshField3D> prg_, aux_, tp_;
};

}  // namespace atm
}  // namespace FElibSample
