################################################################################
#
# Makefile for the comparison of the history, restart and monitor files of the
# cubed-sphere meshes written and read by the C++ layer (FElib/src_cpp/file)
# with those of FElib Fortran (C++ main program compare_file_cubedsphere.cpp,
# Fortran bind(C) wrappers compare_file_cubedsphere_f.F90).
# See compare/file_restart/Makefile for what it needs.
#
################################################################################

TOPDIR           = $(abspath ../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep

BINNAME = compare_file_cubedsphere
FOBJ    = compare_file_cubedsphere_f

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

# The cases (see compare_file_cubedsphere.cpp): all the panels on one process,
# three panels, one panel, and one tile of 2 x 2 on a panel per process; and one
# panel of 2 x 2 local meshes per process, compared with one local mesh of Fortran.
# By default, a set of cases that covers each dimension, several processes and
# several local meshes; TEST_FULL=T also runs the other combinations.
run: $(BINNAME)
	$(MAKE) run_case CASE=3d NPROCS=1 NLOCAL=6
	$(MAKE) run_case CASE=2d NPROCS=2 NLOCAL=3
	$(MAKE) run_case CASE=3d NPROCS=6 NLOCAL=1
	$(MAKE) run_case CASE=2d NPROCS=6 NLOCAL=4 FNLOCAL=1
ifeq ($(TEST_FULL),T)
	$(MAKE) run_case CASE=2d NPROCS=1 NLOCAL=6
	$(MAKE) run_case CASE=3d NPROCS=2 NLOCAL=3
	$(MAKE) run_case CASE=2d NPROCS=6 NLOCAL=1
	$(MAKE) run_case CASE=3d NPROCS=6 NLOCAL=4 FNLOCAL=1
	$(MAKE) run_case CASE=2d NPROCS=24 NLOCAL=1
	$(MAKE) run_case CASE=3d NPROCS=24 NLOCAL=1
endif

# One case: each version writes its files, each reads the restart files of the
# other, then the files are compared.
CASE    = 2d
NPROCS  = 1
NLOCAL  = 6
FNLOCAL = $(NLOCAL)
run_case: $(BINNAME)
	@echo "== case $(CASE), $(NPROCS) process(es), $(NLOCAL) local mesh(es) (Fortran: $(FNLOCAL))"
	rm -f history_*.nc restart_*.nc monitor_cpp* monitor_f* LOG_*
	$(MPIRUN) $(NPROCS) ./$(BINNAME) cpp test_cpp.conf $(CASE) $(NLOCAL)
	$(MPIRUN) $(NPROCS) ./$(BINNAME) f test_f.conf $(CASE) $(FNLOCAL)
	$(MPIRUN) $(NPROCS) ./$(BINNAME) rcpp test_rc.conf $(CASE) $(NLOCAL)
	$(MPIRUN) $(NPROCS) ./$(BINNAME) rf test_rf.conf $(CASE) $(FNLOCAL)
	$(MPIRUN) 1 ./$(BINNAME) cmp $(NPROCS)

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG* history_*.nc restart_*.nc monitor_cpp* monitor_f*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .F90 .d

.PHONY : all build run run_case check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
