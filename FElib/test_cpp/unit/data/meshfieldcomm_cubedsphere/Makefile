################################################################################
#
# Makefile for the C++ unit test of the halo exchange on the cubed sphere
# (FElib/src_cpp/data): run with one MPI process and with TEST_MPI_NPROCS
# processes (any divisor of 24, e.g. 24).
# See FElib/test_cpp/Makefile.common for the shared build recipe.
#
################################################################################

TOPDIR           = $(abspath ../../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib

BINNAME         = test_meshfieldcomm_cubedsphere_cpp
TEST_MPI_NPROCS = 6

include $(SCALEFELIBDIR)/test_cpp/Makefile.common
