################################################################################
#
# Makefile for the C++ unit test of scale_atm_dyn_dgm_globalnonhydro3d_rhot and of
# scale_atm_dyn_dgm_driver_nonhydro3d on the cubed sphere (FElib/src_cpp/fluid_dyn_solver).
# Also run with 6 MPI processes (the decomposition of the domain over processes must not
# change the results).
# See FElib/test_cpp/Makefile.common for the shared build recipe.
#
################################################################################

TOPDIR           = $(abspath ../../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib

BINNAME         = test_globalnonhydro3d_rhot_cpp
TEST_MPI_NPROCS = 6

include $(SCALEFELIBDIR)/test_cpp/Makefile.common
