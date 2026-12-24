/*
 * @par Description
 * The name of the model written to the output files (H_SOURCE), as MODELNAME of
 * the Fortran model. SCALE_DG_VERSION (the commit) is given by the Makefile.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#ifndef SCALE_DG_VERSION
#define SCALE_DG_VERSION ""
#endif

namespace ScaleDG {

constexpr const char* kModelName = "SCALE-DG ver. " SCALE_DG_VERSION;

}  // namespace ScaleDG
