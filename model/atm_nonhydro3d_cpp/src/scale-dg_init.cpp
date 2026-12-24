/*
 * @par Description
 * The initial data of the regional atmospheric model (C++ version of
 * scale-dg_init of model/atm_nonhydro3d).
 *
 * Usage: mpiexec -n NprcX*NprcY scale-dg_cpp_init init.conf
 *
 * The configuration file is that of the Fortran scale-dg_init.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/dg_prep.hpp"

int main(int argc, char** argv) { return ScaleDG::DgPrep((argc > 1) ? argv[1] : ""); }
