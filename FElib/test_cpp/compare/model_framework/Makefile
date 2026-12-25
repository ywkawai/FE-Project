################################################################################
#
# Makefile for the comparison of the C++ parts to build a model
# (FElib/src_cpp/common/scale_time_manager, model_framework/scale_model_var_set)
# with TIME_manager_component and ModelVarManager of FElib Fortran
# (C++ main program compare_model_framework.cpp, Fortran bind(C) wrappers
# compare_model_framework_f.F90).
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

BINNAME = compare_model_framework
FOBJ    = compare_model_framework_f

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
# the job scripts).
# TEST_MPIEXEC overrides the launcher, as in the unit tests (e.g. with
# --oversubscribe where there are fewer cores than processes).
TEST_MPIEXEC ?= $(subst ",,$(MPIEXEC))
MPIRUN = $(TEST_MPIEXEC)

run: $(BINNAME)
	$(MPIRUN) 1 ./$(BINNAME) time test_cpp.conf
	$(MAKE) run_error
	$(MAKE) run_var NPROCS=1
	$(MAKE) run_var NPROCS=4

# The settings for which C++ throws (checked in the mode time) must stop
# Fortran with its message (kErrors of compare_model_framework.cpp).
# Stopping SCALE takes several seconds, so only the first setting is run by default
# (all of them with TEST_FULL=T); C++ is checked for all of them in any case.
ERROR_CASES = 0
ifeq ($(TEST_FULL),T)
ERROR_CASES = 0 1 2 3
endif
run_error: $(BINNAME)
	@for n in $(ERROR_CASES); do \
	  if $(MPIRUN) 1 ./$(BINNAME) time_error test_cpp.conf $$n > LOG_error.out 2>&1; then \
	    echo "  FAILED: Fortran accepts the wrong setting $$n"; exit 1; \
	  elif ! cat LOG_error.out LOG_cpp.pe000000 | grep -q "must be a multiple of delta t"; then \
	    cat LOG_error.out; echo "  FAILED: another error for the wrong setting $$n"; exit 1; \
	  else echo "  ok: Fortran also stops for the wrong setting $$n"; fi; \
	done

# Each version writes the history and the monitor, then the files are compared.
NPROCS = 1
run_var: $(BINNAME)
	@echo "== variables, $(NPROCS) process(es)"
	rm -f history_cpp.pe*.nc history_f.pe*.nc monitor_cpp* monitor_f* LOG_cpp* LOG_f*
	$(MPIRUN) $(NPROCS) ./$(BINNAME) cpp test_cpp.conf
	$(MPIRUN) $(NPROCS) ./$(BINNAME) f test_f.conf
	$(MPIRUN) 1 ./$(BINNAME) cmp $(NPROCS)

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG* history_*.nc monitor_*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .F90 .d

.PHONY : all build run run_error run_var check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
