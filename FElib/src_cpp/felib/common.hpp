/*
 * @par Description
 * The common layer of FElib for the programs using it (an umbrella header):
 * constants, the log, the time manager and the profiler of the SCALE library,
 * the namelist reader, the coordinate conversions of the cubed sphere, the
 * Coriolis parameter, sparse matrices, linear algebra, the Runge-Kutta time
 * integrators and the device utilities (views and parallel loops).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "common/scale_coriolis_param.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "common/scale_geographic_coord_cnv.hpp"
#include "common/scale_linalgebra.hpp"
#include "common/scale_namelist.hpp"
#include "common/scale_proc_context.hpp"
#include "common/scale_prof.hpp"
#include "common/scale_sparsemat.hpp"
#include "common/scale_timeint_rk.hpp"
#include "utility/device.hpp"
#include "utility/index_range.hpp"
#include "utility/parallel_for.hpp"
#include "utility/view.hpp"
