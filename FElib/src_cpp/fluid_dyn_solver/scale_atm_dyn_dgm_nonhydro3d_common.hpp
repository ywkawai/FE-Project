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
 * Data: the fields stay on the device. Every function reads and writes the
 * device arrays of the fields (DeviceData().val; the host arrays without
 * OpenACC) over the interior elements [0, Ne) of each local mesh, with
 * kernels on queue kQueueDefault, and returns after they complete.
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

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using data::LocalMeshField3D;
using data::MeshField3D;
using Real = double;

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

// --- Local mesh -------------------------------------------------------------
// The fields must be (kNodesVal) fields on the same local mesh (checked:
// std::invalid_argument otherwise).

//! PRES = PRE00 * (Rtot * (THERM_hyd + DRHOT) / PRE00)^(CPtot / CVtot), DPRES = PRES - PRES_hyd.
void DRHOT2PRES(LocalMeshField3D& PRES, LocalMeshField3D& DPRES, const LocalMeshField3D& DRHOT,
                const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd, const LocalMeshField3D& Rtot,
                const LocalMeshField3D& CVtot, const LocalMeshField3D& CPtot);

//! PRES from the total energy: (EnTot - GRAV * DENS * zlev - kinetic energy) * Rtot / CVtot,
//! DPRES = PRES - PRES_hyd (DENS = DENS_hyd + DDENS; the kinetic energy uses G_ij).
void EnTot2PRES(LocalMeshField3D& PRES, LocalMeshField3D& DPRES, const LocalMeshField3D& DDENS,
                const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                const LocalMeshField3D& EnTot, const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& DENS_hyd,
                const LocalMeshField3D& Rtot, const LocalMeshField3D& CVtot);

//! The total energy from DRHOT: PRES * CVtot / Rtot + kinetic energy + GRAV * DENS * zlev.
void DRHOT2EnTot(LocalMeshField3D& EnTot, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                 const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                 const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& THERM_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CVtot,
                 const LocalMeshField3D& CPtot);

//! RHOT_hyd = PRE00 / Rdry * (PRES_hyd / PRE00)^(CVdry / CPdry).
void CalcRHOTHyd(LocalMeshField3D& RHOT_hyd, const LocalMeshField3D& PRES_hyd);

//! Adds the tendencies of physical processes (RHOT scheme):
//! X_dt += X_tp (X = DENS, MOMX, MOMY, MOMZ), RHOT_dt += RHOT_tp + RHOH_p / (CPtot * EXNER),
//! EXNER = ((PRES_hyd + DPRES) / PRE00)^(Rtot / CPtot).
void AddPhyTendRHOT(LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                    LocalMeshField3D& MOMZ_dt, LocalMeshField3D& RHOT_dt, const LocalMeshField3D& DENS_tp,
                    const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                    const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                    const LocalMeshField3D& RHOH_p, const LocalMeshField3D& DPRES, const LocalMeshField3D& PRES_hyd,
                    const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot);

//! The same for the total energy scheme: EnTot_dt += RHOH_p + CPtot * EXNER * RHOT_tp.
void AddPhyTendEnTot(LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                     LocalMeshField3D& MOMZ_dt, LocalMeshField3D& EnTot_dt, const LocalMeshField3D& DENS_tp,
                     const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                     const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                     const LocalMeshField3D& RHOH_p, const LocalMeshField3D& DPRES, const LocalMeshField3D& PRES_hyd,
                     const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot);

//! Horizontal gradient of the hydrostatic pressure in the general vertical
//! coordinate (Fortran atm_dyn_dgm_nonhydro3d_common_calc_phyd_hgrad_lc), from
//! PRES_hyd - PRES_hyd_ref (PRES_hyd_ref is assumed continuous across the
//! element boundaries). PRES_hyd and PRES_hyd_ref are read in the halo through
//! VMapP, so their halos must be filled.
void CalcPhydHGrad(LocalMeshField3D& DPhydDx, LocalMeshField3D& DPhydDy, const LocalMeshField3D& PRES_hyd,
                   const LocalMeshField3D& PRES_hyd_ref);

// --- Mesh ---------------------------------------------------------------------

//! PRES and DPRES on every local mesh: from EnTot (entot_conserve) or DRHOT
//! (Fortran atm_dyn_dgm_nonhydro3d_common_calc_pressure).
void CalcPressure(MeshField3D& PRES, MeshField3D& DPRES, const MeshField3D& DDENS, const MeshField3D& MOMX,
                  const MeshField3D& MOMY, const MeshField3D& MOMZ, const MeshField3D& THERM,
                  const MeshField3D& PRES_hyd, const MeshField3D& DENS_hyd, const MeshField3D& THERM_hyd,
                  const MeshField3D& Rtot, const MeshField3D& CVtot, const MeshField3D& CPtot, bool entot_conserve);

//! THERM_hyd on every local mesh (Fortran atm_dyn_dgm_nonhydro3d_common_calc_therm_phyd):
//! RHOT_hyd from PRES_hyd. DENS_hyd is not used.
//! @throws std::invalid_argument if entot_conserve (not implemented, as in Fortran,
//!         which leaves THERM_hyd unchanged).
void CalcThermPhyd(MeshField3D& THERM_hyd, const MeshField3D& PRES_hyd, const MeshField3D& DENS_hyd,
                   bool entot_conserve);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
