/*
 * @par Description
 * The initial data (mod_mkinit of model/atm_nonhydro3d): PARAM_MKINIT gives the
 * name of the experiment, and PARAM_EXP its parameters.
 *
 * Only inertia_gravity_wave (test/case/inertia_gravity_wave/mod_user.F90) is
 * supported. Its initial state (Fortran exp_SetInitCond_inertia_gravity_wave):
 *   the hydrostatic state of a constant Brunt-Vaisala frequency N
 *     (PRES_hyd, DENS_hyd at the nodes),
 *   the potential temperature
 *     PT = THETA0 exp(N^2 z / g) + DTHETA sin(pi z / H) / (1 + ((x - x_c)/r_x)^2 + ((y - y_c)/r_y)^2)
 *   projected (Galerkin) from the nodes of an element of order IntrpPolyOrder_h,
 *   IntrpPolyOrder_v (mkinitutil_GalerkinProjection),
 *   DDENS = PRES_hyd / (Rdry PT (PRES_hyd / PRE00)^(Rdry/CPdry)) - DENS_hyd,
 *   and the momentum and DRHOT zero.
 *
 * TODO: the initial data given by the user part of each test case.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_component.hpp"

namespace ScaleDG {

//! Sets the initial state of the variables of the atmosphere.
//! @throws std::invalid_argument for an unknown initname.
void MkInit(const std::string& conf, AtmosComponent& atmos);

}  // namespace ScaleDG
