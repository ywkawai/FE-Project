/*
 * @par Description
 * The driver of the initial data (mod_mkinit of model/atm_nonhydro3d). The
 * initial state itself is given by the user part of a test case
 * (UserBase::MkInit).
 *
 * As in the Fortran model, initname of PARAM_MKINIT only says whether the initial
 * data are made ('NONE', the default: no); any other name is accepted.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_component.hpp"
#include "ocean/ocean_component.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

//! Sets the initial state of the variables of the atmosphere, and of the ocean if it is not null.
//! @return whether the initial data were made (and are to be written).
bool MkInit(const std::string& conf, AtmosComponent& atmos, OceanComponent* ocean, UserBase& user);

}  // namespace ScaleDG
