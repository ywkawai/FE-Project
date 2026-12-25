/*
 * @par Description
 * The regional and global atmospheric model (C++ version of scale-dg of
 * model/atm_nonhydro3d; the dynamics of the dry atmosphere).
 *
 * Usage: mpiexec -n <number of processes> scale-dg_cpp run.conf
 *
 * The configuration file is that of the Fortran scale-dg. A setting that is not
 * supported is an error.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/dg_driver.hpp"

int main(int argc, char** argv) { return ScaleDG::DgDriver((argc > 1) ? argv[1] : ""); }
