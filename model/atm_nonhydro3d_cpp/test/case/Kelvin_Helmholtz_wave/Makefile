################################################################################
#
# Test case Kelvin_Helmholtz_wave of the C++ version of the regional atmospheric
# model (with the sub-grid scale turbulence, SMAGORINSKY). init.conf and run.conf are
# those of the Fortran model (model/atm_nonhydro3d/test/case/Kelvin_Helmholtz_wave).
# See ../../Makefile.common for the targets.
#
# The random numbers of the initial disturbance are different from those of the
# Fortran model. To compare the results (make compare), set RANDOM_U = 0 in init.conf
# of both, or run both from the same initial data.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/Kelvin_Helmholtz_wave
TPROC       = 8

include ../../Makefile.common
