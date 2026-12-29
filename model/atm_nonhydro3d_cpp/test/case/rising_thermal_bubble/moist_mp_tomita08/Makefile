################################################################################
#
# Test case rising_thermal_bubble/moist_mp_tomita08 of the C++ version of the regional
# atmospheric model. init.conf and run.conf are those of the Fortran model
# (model/atm_nonhydro3d/test/case/rising_thermal_bubble/moist_mp_tomita08).
# The user part is that of moist_mp_kessler.
# See ../../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/rising_thermal_bubble/moist_mp_tomita08
TPROC       = 10
USER_SRC    = $(abspath ../moist_mp_kessler/user.cpp)

include ../../../Makefile.common
