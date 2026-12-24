/*
 * @par Description
 * The topography data (mod_mktopo of model/atm_nonhydro3d): makes the topography
 * of PARAM_MKTOPO in the preprocess, and writes it to a file, which the time
 * integration reads (TOPO_IN_BASENAME of PARAM_ATMOS_MESH).
 *
 * toponame: NONE (the default: nothing is made), FLAT, BELLSHAPE, SCHAER and
 * INPUT_FILE. Those of the global model are not supported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_mesh_rm.hpp"

namespace ScaleDG {

//! Makes the topography of the mesh and sets the vertical coordinate again.
//! @return whether the topography was made (and is to be written).
//! @throws std::invalid_argument for an unknown or unsupported toponame.
bool MkTopo(const std::string& conf, AtmosMeshRM& mesh);

//! Writes the topography of the mesh to OUT_BASENAME of PARAM_MKTOPO.
//! @throws std::invalid_argument if OUT_BASENAME is empty.
void MkTopoWrite(const std::string& conf, const AtmosMeshRM& mesh, int myrank);

}  // namespace ScaleDG
