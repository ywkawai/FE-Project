################################################################################
#
# Makefile for the C++ unit test of scale_atm_dyn_dgm_nonhydro3d_numdiff
# (FElib/src_cpp/fluid_dyn_solver). Also run with 4 MPI processes (the
# decomposition of the domain over processes must not change the results).
# See FElib/test_cpp/Makefile.common for the shared build recipe.
#
################################################################################

TOPDIR           = $(abspath ../../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib

BINNAME         = test_nonhydro3d_numdiff_cpp
TEST_MPI_NPROCS = 4

include $(SCALEFELIBDIR)/test_cpp/Makefile.common
