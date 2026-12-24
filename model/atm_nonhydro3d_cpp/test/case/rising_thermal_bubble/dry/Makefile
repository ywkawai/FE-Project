################################################################################
#
# Test case rising_thermal_bubble/dry of the C++ version of the regional
# atmospheric model. init.conf and run.conf are those of the Fortran model
# (model/atm_nonhydro3d/test/case/rising_thermal_bubble/dry).
# See ../../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/rising_thermal_bubble/dry
TPROC       = 8
# zero except for rounding errors: THERM of the initial data, and the velocity in the y direction
CMP_ATOL    = THERM=1e-12 V=1e-11 MOMY=1e-11

include ../../../Makefile.common
