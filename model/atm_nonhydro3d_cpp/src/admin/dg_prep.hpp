/*
 * @par Description
 * The preprocess of the model, which makes the initial data (mod_dg_prep of
 * model/atm_nonhydro3d; the topography is not supported).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

namespace ScaleDG {

//! Makes the initial data with a configuration file, from the setup to the finalization of MPI.
//! @return the exit status.
int DgPrep(const std::string& conf);

}  // namespace ScaleDG
