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

# The velocity in the y direction is zero except for rounding errors (about 1e-11 m/s).
# The tolerances (with the default CMP_TOL = 1e-6) were checked only with short runs of
# 240 s, on the CPU and on A100, in which the differences hardly grow; they have not been
# checked for the whole integration of run.conf.
CMP_ATOL    = V=1e-9 MOMY=1e-9

include ../../../Makefile.common
