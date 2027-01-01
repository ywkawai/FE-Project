################################################################################
#
# Test case isentropic_vortex of the C++ version of the regional atmospheric model:
# the advection of a vortex by a uniform flow. init.conf and run.conf are
# those of the Fortran model (model/atm_nonhydro3d/test/case/isentropic_vortex).
# See ../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/isentropic_vortex
TPROC       = 4
# MOMZ: zero except for rounding errors (1e-13 after 8 s).
CMP_ATOL    = MOMZ=1e-11

include ../../Makefile.common
