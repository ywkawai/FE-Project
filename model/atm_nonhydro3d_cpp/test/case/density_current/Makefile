################################################################################
#
# Test case density_current of the C++ version of the regional atmospheric model
# (with the numerical diffusion). init.conf and run.conf are those of the Fortran
# model (model/atm_nonhydro3d/test/case/density_current).
# See ../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/density_current
TPROC       = 4
# THERM: rounding errors in the initial data. MOMY: zero except for rounding errors (1e-12
# after 100 s). The tolerances have been checked with runs of 100 s.
CMP_ATOL    = THERM=1e-12 MOMY=1e-11

include ../../Makefile.common
