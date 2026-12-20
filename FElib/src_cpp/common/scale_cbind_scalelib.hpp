/*
 * @par Description
 * C++ side of the C binding to the SCALE library (scalelib), through the
 * bind(C) routines of FElib/src/common/scale_cbind_scalelib.F90.
 *
 * These functions call Fortran: a program that uses them must also link
 * libScaleFECore (FElib Fortran), the SCALE library, MPI (Fortran), NetCDF
 * and the Fortran runtime. The rest of libScaleFECoreCpp does not depend on
 * them (they live in their own object file).
 *
 * Usage from a C++ main program:
 *   const auto proc = ScaleSetup("my_app", "run.conf");  // MPI, IO, log, CONST_setup
 *   ConstSyncFromFortran();                               // Const() <- scale_const
 *   ...
 *   ScaleFinalize();                                      // also finalizes MPI
 * When a Fortran main program has already set up SCALE, only
 * ConstSyncFromFortran() is needed.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

namespace FElib {
namespace common {

//! Process layout returned by ScaleSetup().
struct ScaleProcInfo {
    int comm_f = 0;         //< Fortran MPI communicator handle (MPI_Comm_f2c to use it from C/C++)
    int myrank = 0;
    int nprocs = 0;
    bool ismaster = false;
};

//! Set up the SCALE library for a C++ main program, as UNITTEST_init does for
//! a Fortran test: PRC_MPIstart (MPI_Init), PRC_SINGLECOM_setup,
//! PRC_ERRHANDLER_setup, IO_setup, IO_LOG_setup and CONST_setup.
//! @param conf_fname configuration file; empty means none (the command-line
//!        arguments are not consulted).
//! Errors in the SCALE library abort the program (PRC_abort).
ScaleProcInfo ScaleSetup(const std::string& app_name, const std::string& conf_fname = "");

//! Finalize the SCALE library (PRC_MPIfinish, which also finalizes MPI).
void ScaleFinalize();

//! Replace Const() (common/scale_const.hpp) with the values of scale_const on
//! the Fortran side. CONST_setup must have been called (ScaleSetup() does).
//! @throws std::runtime_error if the Fortran side is not built with RP = double.
void ConstSyncFromFortran();

}  // namespace common
}  // namespace FElib
