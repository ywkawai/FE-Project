################################################################################
#
# Test case baroclinic_wave of the C++ version of the regional atmospheric
# model. init.conf and run.conf are those of the Fortran model
# (model/atm_nonhydro3d/test/case/baroclinic_wave).
# See ../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/baroclinic_wave
TPROC       = 8

# The default CMP_TOL = 1e-6 was checked only with short runs of 2 hours on the CPU (the
# largest relative difference is 6e-8), not for the whole integration of run.conf.

include ../../Makefile.common
