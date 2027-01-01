/*
 * @par Description
 * The heating by the radiation.
 * Ported from FElib/src/radiation/scale_atm_phy_rd_dgm_common.F90 (ATM_PHY_RD_DGM_calc_heating).
 *
 * Differences from the Fortran version:
 *  - The flux is the net upward one of the longwave and shortwave radiation, and is differentiated once.
 *  - The tendency of the temperature by each of them, which the model does not use, is left out.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "data/scale_meshfield_base.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"

namespace FElib {
namespace radiation {

//! RHOH = - d FLX_net / dz [J/m3/s] in the interior, where z is the height over the topography. The flux is
//! continuous between the elements, so that there is no numerical flux.
//! @param FLX_net net upward flux [W/m2] (interior).
//! @param op element operation for the element of the mesh.
//! @throws std::invalid_argument if the fields are not on the same mesh, or op does not match it.
void CalcRadiativeHeating(data::MeshField3D& RHOH, const data::MeshField3D& FLX_net, fluid_dyn_solver::ElemOpRef op);

}  // namespace radiation
}  // namespace FElib
