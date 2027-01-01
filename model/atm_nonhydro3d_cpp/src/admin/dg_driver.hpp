/*
 * @par Description
 * The time integration of the model (mod_dg_driver of model/atm_nonhydro3d).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

namespace ScaleDG {

//! Runs the model with a configuration file, from the setup to the finalization of MPI.
//! @return the exit status.
int DgDriver(const std::string& conf);

}  // namespace ScaleDG
