################################################################################
#
# Test case boundary_layer of the C++ version of the regional atmospheric model
# (the vertical mixing of the wind and the water vapor, without the dynamics). init.conf and run.conf
# are those of the Fortran model (model/atm_nonhydro3d/test/case/boundary_layer).
#
# BL_RHOT_t is zero except for rounding errors (about 1e-13) because the potential temperature is uniform.
#
# See ../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/boundary_layer
TPROC       = 1
CMP_ATOL    = BL_RHOT_t=1e-11

include ../../Makefile.common
