################################################################################
#
# Makefile for the comparison of the monitor files written by the C++ layer
# (FElib/src_cpp/file/scale_file_monitor_meshfield) with those of FElib Fortran
# (C++ main program compare_file_monitor.cpp, Fortran bind(C) wrappers
# compare_file_monitor_f.F90), and for the check of the integrals of the C++
# layer against their exact values.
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

BINNAME = compare_file_monitor
FOBJ    = compare_file_monitor_f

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

# The launcher is $(MPIEXEC) of sysdep/Makedef.* (written there with quotes for
# the job scripts).
# TEST_MPIEXEC overrides the launcher, as in the unit tests (e.g. with
# --oversubscribe where there are fewer cores than processes).
TEST_MPIEXEC ?= $(subst ",,$(MPIEXEC))
MPIRUN = $(TEST_MPIEXEC)

# The cases (see compare_file_monitor.cpp) are run with 1 and 4 processes:
# the values of the monitor file are summed over the processes.
# By default, a set of cases that covers each dimension, several processes and
# several local meshes; TEST_FULL=T also runs the other combinations.
run: $(BINNAME)
	$(MAKE) run_case CASE=2d_lm2 NPROCS=4
	$(MAKE) run_case CASE=3d_lm2 NPROCS=1
	$(MAKE) run_case CASE=3d NPROCS=4
ifeq ($(TEST_FULL),T)
	$(MAKE) run_case CASE=2d NPROCS=1
	$(MAKE) run_case CASE=2d_lm2 NPROCS=1
	$(MAKE) run_case CASE=3d NPROCS=1
	$(MAKE) run_case CASE=2d NPROCS=4
	$(MAKE) run_case CASE=3d_lm2 NPROCS=4
endif

# One case: the integrals of the C++ layer are checked against their exact
# values, each version writes the monitor file, then they are compared.
CASE   = 2d
NPROCS = 1
run_case: $(BINNAME)
	@echo "== case $(CASE), $(NPROCS) process(es)"
	rm -f monitor_cpp* monitor_f* LOG_cpp* LOG_f*
	$(MPIRUN) $(NPROCS) ./$(BINNAME) exact test_cpp.conf $(CASE)
	rm -f monitor_cpp* LOG_cpp*
	$(MPIRUN) $(NPROCS) ./$(BINNAME) cpp test_cpp.conf $(CASE)
	$(MPIRUN) $(NPROCS) ./$(BINNAME) f test_f.conf $(CASE)
	$(MPIRUN) 1 ./$(BINNAME) cmp

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG* monitor_cpp* monitor_f*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .F90 .d

.PHONY : all build run run_case check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
