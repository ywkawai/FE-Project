/*
 * @par Description
 * Common part of the atmospheric nonhydrostatic 3D dynamical cores (DGM):
 * the indices and information of the variables, the conversions between the
 * thermodynamic variables, the tendencies of physical processes and the
 * horizontal gradient of the hydrostatic pressure.
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.F90.
 *
 * Prognostic variables (deviations from the hydrostatic state for DENS and
 * the thermodynamic variable): DDENS, THERM (DRHOT for the RHOT scheme, ETOT
 * for the total energy scheme), MOMZ, MOMX, MOMY.
 *
 * Data: the fields stay on the device. Every function reads and writes the device arrays of the
 * fields in the interior elements [0, Ne) of a local mesh, and returns after its kernels complete.
 *
 * Difference from the Fortran version: the long argument lists are grouped into structs (PrgVars,
 * AuxVars, and those of scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp).
 *
 * Not ported: atm_dyn_dgm_nonhydro3d_common_setup_variables (it needs the
 * variable managers of model_framework) and IntrpMat_VPOrdM1 (Init/Final; used
 * by the HEVI schemes only).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>

#include "data/scale_localmeshfield_base.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_variableinfo.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using data::MeshField3D;

// ---------------------------------------------------------------------------
// The variables of the model (kNodesVal fields on one mesh)
// ---------------------------------------------------------------------------

//! The prognostic variables (Fortran PROG_VARS).
struct PrgVars {
    MeshField3D& DDENS;
    MeshField3D& MOMX;
    MeshField3D& MOMY;
    MeshField3D& MOMZ;
    MeshField3D& THERM;  //!< DRHOT, or the total energy
};

//! The auxiliary variables (Fortran AUX_VARS) used by the dynamical core.
struct AuxVars {
    MeshField3D& PRES_hyd;
    MeshField3D& DENS_hyd;
    MeshField3D& THERM_hyd;
    MeshField3D& PRES_hyd_ref;  //!< reference for DPhydDx/DPhydDy (continuous across the elements)
    MeshField3D& PRES;          //!< output: the pressure
    MeshField3D& Rtot;
    MeshField3D& CVtot;
    MeshField3D& CPtot;
};

namespace nonhydro3d {

using data::LocalMeshField3D;

// Prognostic variables (0-based; Fortran PRGVAR_*_ID - 1).
constexpr int kPrgVarDDENS = 0;
constexpr int kPrgVarTHERM = 1;  //< variable of the energy equation: DRHOT or ETOT
constexpr int kPrgVarDRHOT = 1;
constexpr int kPrgVarETOT = 1;
constexpr int kPrgVarMOMZ = 2;
constexpr int kPrgVarMOMX = 3;
constexpr int kPrgVarMOMY = 4;
constexpr int kPrgVarScalarNum = 3;
constexpr int kPrgVarHVecNum = 1;
constexpr int kPrgVarNum = 5;

// Tendencies of physical processes (0-based; Fortran PHYTEND_*_ID - 1).
constexpr int kPhyTendDENS = 0;
constexpr int kPhyTendMOMX = 1;
constexpr int kPhyTendMOMY = 2;
constexpr int kPhyTendMOMZ = 3;
constexpr int kPhyTendRHOT = 4;
constexpr int kPhyTendRHOH = 5;
constexpr int kPhyTendNum = 6;

// Auxiliary variables (0-based; Fortran AUXVAR_*_ID - 1).
constexpr int kAuxVarPRESHYDRO = 0;
constexpr int kAuxVarDENSHYDRO = 1;
constexpr int kAuxVarTHERMHYDRO = 2;
constexpr int kAuxVarPRES = 3;
constexpr int kAuxVarPT = 4;
constexpr int kAuxVarRtot = 5;
constexpr int kAuxVarCVtot = 6;
constexpr int kAuxVarCPtot = 7;
constexpr int kAuxVarQdry = 8;
constexpr int kAuxVarPRESHYDRO_REF = 9;
constexpr int kAuxVarNum = 10;

//! Information of the variables (Fortran atm_dyn_dgm_nonhydro3d_common_get_varinfo);
//! keyID is the 0-based index above.
const std::array<data::VariableInfo, kPrgVarNum>& PrgVarInfo();
const std::array<data::VariableInfo, kAuxVarNum>& AuxVarInfo();
const std::array<data::VariableInfo, kPhyTendNum>& PhyTendInfo();

// ---------------------------------------------------------------------------
// Calculations on a mesh
// ---------------------------------------------------------------------------

//! PRES and DPRES = PRES - PRES_hyd from prg.THERM, which is the total energy if entot_conserve and
//! DRHOT otherwise (Fortran atm_dyn_dgm_nonhydro3d_common_calc_pressure). aux.PRES is not used.
void CalcPressure(MeshField3D& PRES, MeshField3D& DPRES, const PrgVars& prg, const AuxVars& aux, bool entot_conserve);

//! THERM_hyd (RHOT_hyd) from PRES_hyd (Fortran atm_dyn_dgm_nonhydro3d_common_calc_therm_phyd).
//! DENS_hyd is not used.
//! @throws std::invalid_argument if entot_conserve (not implemented, as in Fortran,
//!         which leaves THERM_hyd unchanged).
void CalcThermPhyd(MeshField3D& THERM_hyd, const MeshField3D& PRES_hyd, const MeshField3D& DENS_hyd,
                   bool entot_conserve);

// ---------------------------------------------------------------------------
// Calculations on a local mesh. They throw std::invalid_argument unless the fields are
// kNodesVal fields on the same local mesh.
// ---------------------------------------------------------------------------

//! The gas constant and the specific heats of the moist air.
struct SpecificHeatFields {
    const LocalMeshField3D &Rtot, &CVtot, &CPtot;
};

//! PRES = PRES00 * (Rtot * (THERM_hyd + DRHOT) / PRES00)^(CPtot / CVtot), DPRES = PRES - PRES_hyd.
void DRHOT2PRES(LocalMeshField3D& PRES, LocalMeshField3D& DPRES, const LocalMeshField3D& DRHOT,
                const HydroFields& hyd, const SpecificHeatFields& heat);

//! PRES = (EnTot - Grav * DENS * zlev - kinetic energy) * Rtot / CVtot, DPRES = PRES - PRES_hyd.
//! prg.DRHOT is not used.
void EnTot2PRES(LocalMeshField3D& PRES, LocalMeshField3D& DPRES, const LocalMeshField3D& EnTot, const PrgFields& prg,
                const HydroFields& hyd, const SpecificHeatFields& heat);

//! The total energy: EnTot = PRES * CVtot / Rtot + kinetic energy + Grav * DENS * zlev.
void DRHOT2EnTot(LocalMeshField3D& EnTot, const PrgFields& prg, const HydroFields& hyd,
                 const SpecificHeatFields& heat);

//! RHOT_hyd = PRES00 / Rdry * (PRES_hyd / PRES00)^(CVdry / CPdry).
void CalcRHOTHyd(LocalMeshField3D& RHOT_hyd, const LocalMeshField3D& PRES_hyd);

//! Adds the tendencies of the physical processes (RHOT scheme): X_dt += X_tp for DENS, MOMX, MOMY and MOMZ,
//! and RHOT_dt += RHOT_tp + RHOH_p / (CPtot * EXNER), where EXNER = ((PRES_hyd + DPRES) / PRES00)^(Rtot / CPtot).
void AddPhyTendRHOT(const TendViews& dt, const PhyTendFields& phytend, const LocalMeshField3D& DPRES,
                    const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot);

//! The same for the total energy scheme: EnTot_dt += RHOH_p + CPtot * EXNER * RHOT_tp.
//! EnTot_dt is given as dt.RHOT_dt.
void AddPhyTendEnTot(const TendViews& dt, const PhyTendFields& phytend, const LocalMeshField3D& DPRES,
                     const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot);

//! The horizontal gradient of the hydrostatic pressure in the general vertical coordinate
//! (Fortran atm_dyn_dgm_nonhydro3d_common_calc_phyd_hgrad_lc):
//!   DPhydDx = [ d(GsqrtV P)/dx + d(GsqrtV G13 P)/dz ] / GsqrtV, where P = PRES_hyd - PRES_hyd_ref,
//! and DPhydDy likewise with y and G23. PRES_hyd_ref is assumed continuous across the element
//! boundaries. The halos of PRES_hyd and PRES_hyd_ref must be filled.
//! @tparam ElemOp element::ElementOperationTensorProd3D or element::ElementOperationGeneral
template <typename ElemOp>
void CalcPhydHGrad(LocalMeshField3D& DPhydDx, LocalMeshField3D& DPhydDy, const LocalMeshField3D& PRES_hyd,
                   const LocalMeshField3D& PRES_hyd_ref, const ElemOp& elem_op);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
