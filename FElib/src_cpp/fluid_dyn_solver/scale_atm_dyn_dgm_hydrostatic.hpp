/*
 * @par Description
 * Hydrostatic basic states of the atmospheric dynamical cores (DGM).
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.F90:
 * so far hydrostatic_calc_basicstate_constT, _constPT, _constPTLAPS and _constBVFreq, and
 * hydrostatic_build_rho_XYZ (the others are ported when needed).
 *
 * Data: as the other functions of fluid_dyn_solver, the fields stay on the
 * device: the values are computed at the nodes of the interior elements
 * [0, Ne) from the node positions of the local mesh, with a kernel on queue
 * kQueueDefault, and the function returns after it completes. The halos are
 * not set. BuildRhoXYZ is the exception: it is for the initial data and works on the host.
 *
 * Differences from the Fortran version: the coordinates are taken from the
 * local mesh instead of the x, y, z arguments. The argument zcoord chooses z
 * (ZCoord): over a topography the callers in Fortran pass either of them. For
 * BuildRhoXYZ, see its comment.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "data/scale_localmeshfield_base.hpp"
#include "data/scale_meshfield_base.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace hydrostatic {

using data::LocalMeshField2D;
using data::LocalMeshField3D;
using data::MeshField2D;
using data::MeshField3D;
using Real = double;

//! The height z of a basic state.
enum class ZCoord {
    kComputational,  //!< the third coordinate of pos_en (the height without a topography)
    kHeight          //!< zlev, the height over the topography
};

//! The hydrostatic state with a constant temperature T0
//! (Fortran hydrostatic_calc_basicstate_constT):
//!   PRES_hyd = PRES_sfc exp(- z / H0), H0 = Rdry T0 / g, DENS_hyd = PRES_hyd / (Rdry T0).
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local mesh.
void CalcBasicStateConstT(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real Temp0, Real PRES_sfc,
                          ZCoord zcoord = ZCoord::kComputational);
//! The same on every local mesh.
void CalcBasicStateConstT(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real Temp0, Real PRES_sfc,
                          ZCoord zcoord = ZCoord::kComputational);

//! The hydrostatic state with a constant potential temperature PT0
//! (Fortran hydrostatic_calc_basicstate_constPT):
//!   exner = (PRES_sfc / PRE00)^(Rdry/CPdry) - g / (CPdry PT0) z,
//!   PRES_hyd = PRE00 exner^(CPdry/Rdry), DENS_hyd = PRES_hyd / (Rdry exner PT0).
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local mesh.
void CalcBasicStateConstPT(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real PotTemp0, Real PRES_sfc,
                           ZCoord zcoord = ZCoord::kComputational);
//! The same on every local mesh.
void CalcBasicStateConstPT(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real PotTemp0, Real PRES_sfc,
                           ZCoord zcoord = ZCoord::kComputational);

//! The hydrostatic state with a constant lapse rate PTLAPS of the potential temperature
//! (Fortran hydrostatic_calc_basicstate_constPTLAPS):
//!   PT = PT0 + PTLAPS z,
//!   exner = (PRES_sfc / PRE00)^(Rdry/CPdry) - g / (CPdry PTLAPS) log(1 + PTLAPS/PT0 z),
//!   PRES_hyd = PRE00 exner^(CPdry/Rdry), DENS_hyd = PRES_hyd / (Rdry exner PT).
//! It is CalcBasicStateConstPT if PTLAPS = 0.
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local mesh.
void CalcBasicStateConstPTLAPS(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real PTLAPS, Real PotTemp0,
                               Real PRES_sfc, ZCoord zcoord = ZCoord::kComputational);
//! The same on every local mesh.
void CalcBasicStateConstPTLAPS(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real PTLAPS, Real PotTemp0, Real PRES_sfc,
                               ZCoord zcoord = ZCoord::kComputational);

//! The hydrostatic state with a constant Brunt-Vaisala frequency N
//! (Fortran hydrostatic_calc_basicstate_constBVFreq):
//!   PT = PT0 exp(N^2 z / g),
//!   exner = (PRES_sfc / PRE00)^(Rdry/CPdry) + g^2 / (CPdry N^2) (1/PT - 1/PT0),
//!   PRES_hyd = PRE00 exner^(CPdry/Rdry), DENS_hyd = PRES_hyd / (Rdry exner PT).
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local mesh.
void CalcBasicStateConstBVFreq(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real BruntVaisalaFreq,
                               Real PotTemp0, Real PRES_sfc, ZCoord zcoord = ZCoord::kComputational);
//! The same on every local mesh.
void CalcBasicStateConstBVFreq(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real BruntVaisalaFreq,
                               Real PotTemp0, Real PRES_sfc, ZCoord zcoord = ZCoord::kComputational);

//! The density in the discrete hydrostatic balance with the potential temperature PT of the dry air
//! (Fortran hydrostatic_build_rho_XYZ): DDENS such that, for DENS = DENS_hyd + DDENS and
//! PRES = PRE00 (Rdry DENS PT / PRE00)^(CPdry/CVdry),
//!   (dPRES/dz with the DG derivative) = - g I(DENS),
//! where I removes the highest vertical mode of the element, the flux at the face between two elements
//! is PRES of the lower one, and that at the bottom SFC_PRES, or PRES_hyd there if it is nullptr.
//!
//! Host to host: DENS_hyd, PRES_hyd, PT and SFC_PRES are read, and DDENS is set in the interior, in the host
//! memory (call UpdateHost and UpdateDevice as needed).
//!
//! Difference from the Fortran version: an element depends only on that below it, and the horizontal
//! nodes are independent, so Newton's method is applied to each vertical line of an element from the
//! bottom, with a direct solver instead of GMRES for the whole column.
//! @param SFC_PRES the pressure at the surface (Fortran bnd_SFC_PRES), on the 2D mesh of the mesh.
//! @throws std::invalid_argument if the fields are not kNodesVal fields on one local mesh (and its 2D mesh).
//! @throws std::runtime_error if the iteration does not converge.
void BuildRhoXYZ(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& PT, const LocalMeshField2D* SFC_PRES = nullptr);
//! The same on every local mesh.
void BuildRhoXYZ(MeshField3D& DDENS, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd,
                 const MeshField3D& PT, const MeshField2D* SFC_PRES = nullptr);

//! The same for the moist air, PRES = PRE00 (Rtot DENS PT / PRE00)^CPtot_ov_CVtot.
//! @param PT the potential temperature TEMP (PRE00 / PRES)^(Rtot/CPtot), with Rtot and CPtot of the moist air.
//! @param Rtot the gas constant of the moist air [J/kg/K].
//! @param CPtot_ov_CVtot the ratio of the specific heats of the moist air, CPtot / CVtot.
void BuildRhoXYZ(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& PT, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot_ov_CVtot,
                 const LocalMeshField2D* SFC_PRES = nullptr);
//! The same on every local mesh.
void BuildRhoXYZ(MeshField3D& DDENS, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd,
                 const MeshField3D& PT, const MeshField3D& Rtot, const MeshField3D& CPtot_ov_CVtot,
                 const MeshField2D* SFC_PRES = nullptr);

}  // namespace hydrostatic
}  // namespace fluid_dyn_solver
}  // namespace FElib
