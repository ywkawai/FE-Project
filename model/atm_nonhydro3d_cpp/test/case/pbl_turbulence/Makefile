################################################################################
#
# Test case pbl_turbulence of the C++ version of the regional atmospheric model
# (the planetary boundary layer turbulence, with the surface fluxes and the sub-grid
# scale turbulence). init.conf and run.conf are those of the Fortran model
# (model/atm_nonhydro3d/test/case/pbl_turbulence).
# See ../../Makefile.common for the targets.
#
# The random numbers of the initial disturbance are different from those of the
# Fortran model. To compare the results (make compare), set RANDOM_THETA = 0 in
# init.conf of both, or run both from the same initial data.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/pbl_turbulence
TPROC       = 8

include ../../Makefile.common
