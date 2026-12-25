################################################################################
#
# Makefile for the comparison with the Fortran version of the halo exchange on the
# cubed sphere (C++ main program compare_meshfieldcomm_cubedsphere.cpp, Fortran
# bind(C) wrappers compare_meshfieldcomm_cubedsphere_f.F90).
#
# Like the C binding tests (FElib/test_cpp/cbind), it needs FElib (Fortran,
# libScaleFECore; its modules in $(MODDIR)) and the SCALE library besides the
# C++ library. It is run by `make -C FElib/src_cpp test_compare`, not by
# `make test`.
#
################################################################################

TOPDIR           = $(abspath ../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep

BINNAME = compare_meshfieldcomm_cubedsphere
FOBJ    = compare_meshfieldcomm_cubedsphere_f

BUILD_DIR = "undefined"
include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)

all: build

build: $(BINNAME)
	@echo "Complete making $(BINNAME)."

$(BINNAME): $(BUILD_DIR)/$(BINNAME).o $(BUILD_DIR)/$(FOBJ).o $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(BUILD_DIR)/$(BINNAME).o $(BUILD_DIR)/$(FOBJ).o $(LINK_LIBS)

$(BUILD_DIR)/$(BINNAME).o: $(BINNAME).cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -I$(SCALEFELIBDIR)/test_cpp -MMD -MP -MT $@ -o $@ -c $<

$(BUILD_DIR)/$(FOBJ).o: $(FOBJ).F90 $(LIBFE) | $(BUILD_DIR)
	$(FC) $(FFLAGS) -I$(BUILD_DIR) -I$(MODDIR) -I$(SCALEFELIBDIR)/include $(MODDIROPT) $(BUILD_DIR) -o $@ -c $<

$(BUILD_DIR):
	mkdir -p $@

$(LIBCPP):
	@echo "$(LIBCPP) not found -- build and install it first:"
	@echo "  make -C $(SCALEFELIBDIR)/src_cpp build install"
	@exit 1

$(LIBFE):
	@echo "$(LIBFE) not found -- build FElib (Fortran) first:"
	@echo "  make -C $(SCALEFELIBDIR)/src"
	@exit 1

# With 1, 6 and 24 MPI processes. The launcher is $(MPIEXEC) of sysdep/Makedef.*
# (written there with quotes for the job scripts); TEST_MPIEXEC overrides it, as in
# the unit tests.
TEST_MPIEXEC ?= $(subst ",,$(MPIEXEC))

run: $(BINNAME)
	$(TEST_MPIEXEC) 1 ./$(BINNAME)
	$(TEST_MPIEXEC) 6 ./$(BINNAME)
	$(TEST_MPIEXEC) 24 ./$(BINNAME)

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .F90 .d

.PHONY : all build run check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
