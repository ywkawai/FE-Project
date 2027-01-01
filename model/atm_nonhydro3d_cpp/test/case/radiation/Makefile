################################################################################
#
# Test case radiation of the C++ version of the regional atmospheric model
# (the radiative equilibrium of the moist air at rest, without the dynamics). init.conf and run.conf
# are those of the Fortran model (model/atm_nonhydro3d/test/case/radiation).
#
# DDENS is zero except for rounding errors (about 1e-13).
#
# See ../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/radiation
TPROC       = 1
CMP_ATOL    = DDENS=1e-12

include ../../Makefile.common
