################################################################################
#
# Makefile for the comparison of the netCDF files written and read by the C++
# layer (FElib/src_cpp/file/scale_file_base_meshfield) with those of FElib
# Fortran (C++ main program compare_file_base.cpp, Fortran bind(C) wrappers
# compare_file_base_f.F90). The files are compared with netCDF-C
# ($(SCALE_NETCDF_INCLUDE), $(SCALE_NETCDF_LIBS)).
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

BINNAME = compare_file_base
FOBJ    = compare_file_base_f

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
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -I$(SCALEFELIBDIR)/test_cpp $(SCALE_NETCDF_INCLUDE) -MMD -MP -MT $@ -o $@ -c $<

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
# the job scripts). TEST_MPIEXEC overrides it, as in the unit tests (e.g. with
# --oversubscribe where there are fewer cores than processes).
TEST_MPIEXEC ?= $(subst ",,$(MPIEXEC))
MPIRUN = $(TEST_MPIEXEC)

# The cases (see compare_file_base.cpp) are run as those of file_history: 1d
# with one process (the 1D file of FElib Fortran is for one process only), 2d
# and 3d with 1 and 4 processes (each process writes its own part of the
# domain into its own file). _lm2 and _lm4: 2 and 4 (2 x 2) local meshes per
# process.
# By default, a set of cases that covers each dimension, several processes and
# several local meshes; TEST_FULL=T also runs the other combinations.
run: $(BINNAME)
	$(MAKE) run_case CASE=1d NPROCS=1
	$(MAKE) run_case CASE=2d_lm2 NPROCS=4
	$(MAKE) run_case CASE=3d NPROCS=4
	$(MAKE) run_case CASE=3d_lm4 NPROCS=1
ifeq ($(TEST_FULL),T)
	$(MAKE) run_case CASE=1d_lm2 NPROCS=1
	$(MAKE) run_case CASE=2d NPROCS=1
	$(MAKE) run_case CASE=2d_lm2 NPROCS=1
	$(MAKE) run_case CASE=2d_lm4 NPROCS=1
	$(MAKE) run_case CASE=2d NPROCS=4
	$(MAKE) run_case CASE=3d NPROCS=1
	$(MAKE) run_case CASE=3d_lm2 NPROCS=1
	$(MAKE) run_case CASE=3d_lm2 NPROCS=4
endif

# One case: each version writes its files, each reads those of the other, then
# the files are compared.
CASE   = 1d
FCASE  = $(CASE)
NPROCS = 1
run_case: $(BINNAME)
	@echo "== case $(CASE) (Fortran: $(FCASE)), $(NPROCS) process(es)"
	rm -f base_cpp.pe*.nc base_f.pe*.nc LOG_cpp* LOG_f* LOG_r*
	$(MPIRUN) $(NPROCS) ./$(BINNAME) cpp test_cpp.conf $(CASE)
	$(MPIRUN) $(NPROCS) ./$(BINNAME) f test_f.conf $(FCASE)
	$(MPIRUN) $(NPROCS) ./$(BINNAME) read test_r.conf $(CASE) $(FCASE)
	$(MPIRUN) 1 ./$(BINNAME) cmp $(NPROCS)

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG* base_*.nc

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .F90 .d

.PHONY : all build run run_case check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
