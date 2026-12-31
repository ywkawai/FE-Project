################################################################################
#
# Test case coupling/atm_ocn of the C++ version of the regional atmospheric model
# (the moist air at rest and a slab ocean, without the dynamics). init.conf and run.conf
# are those of the Fortran model (model/atm_nonhydro3d/test/case/coupling/atm_ocn).
#
# DDENS is zero except for rounding errors (about 1e-13).
#
# See ../../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/coupling/atm_ocn
TPROC       = 1
CMP_ATOL    = DDENS=1e-12

include ../../../Makefile.common
