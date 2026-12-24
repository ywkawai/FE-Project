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
# The velocity in the y direction is zero except for rounding errors, which grow by
# about 10 times per 100 s after 400 s (5e-6 m/s at 800 s, in Fortran and in C++), and
# the differences of the other variables grow with them. The tolerances are for the
# run of 800 s. DDENS and THERM: rounding errors in the initial data.
CMP_TOL     = 1e-4
CMP_ATOL    = DDENS=1e-14 THERM=1e-12 V=2e-5 MOMY=2e-5

include ../../../Makefile.common
