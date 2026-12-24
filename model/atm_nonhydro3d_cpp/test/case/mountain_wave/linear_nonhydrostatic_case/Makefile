################################################################################
#
# Test case mountain_wave/linear_nonhydrostatic_case of the C++ version of the
# regional atmospheric model. init.conf and run.conf are those of the Fortran model
# (model/atm_nonhydro3d/test/case/mountain_wave/linear_nonhydrostatic_case).
# See ../../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/mountain_wave/linear_nonhydrostatic_case
USER_SRC    = $(abspath ../user.cpp)
TPROC       = 8

include ../../../Makefile.common
