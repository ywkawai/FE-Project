################################################################################
#
# Makefile for a thin C++ version of the regional atmospheric model
# model/atm_nonhydro3d (scale-dg_init and scale-dg) with the dynamical core
# only, for the test case inertia_gravity_wave.
#
# It needs the C++ library (libScaleFECoreCpp), FElib (Fortran, libScaleFECore)
# and the SCALE library:
#   make -C ../../src && make -C ../../src_cpp build install
#
#   make             build dg_init and dg_run
#   make run         run dg_init with init.conf, then dg_run with run.conf
#                    (the configuration files of scale-dg_init and scale-dg)
#   make compare     compare the netCDF files (init, restart and history) with
#                    those of scale-dg (FORTRAN_DIR, default
#                    ../../../model/atm_nonhydro3d/test/case/inertia_gravity_wave,
#                    which must have been run with the same init.conf and run.conf),
#                    allowing relative differences up to CMP_TOL. The default 1e-6
#                    covers those of 700 s on the CPU (1e-8 in the restart, 1e-7 in
#                    the REAL4 history) and on the A100: gfortran vectorizes exp and
#                    pow with libmvec, which rounds differently from C++.
#
################################################################################

TOPDIR           = $(abspath ../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep
BUILD_DIR        = ./.libs

BINS     = dg_init dg_run
COMMON_SRCS = atmos_model.cpp

INITCONF = init.conf
RUNCONF  = run.conf
TPROC    = 4
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/inertia_gravity_wave
CMP_TOL  = 1e-6

include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

# H_SOURCE of the output files, as in scale-dg: "SCALE-DG ver. <commit>"
VERSION = $(shell git rev-parse --short HEAD 2> /dev/null)
CXXFLAGS += -DSCALE_DG_VERSION=\"$(VERSION)\"

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)
CXXINC    = -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -I$(SCALEFELIBDIR)/sample_cpp

COMMON_OBJS = $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(COMMON_SRCS))
OBJS = $(COMMON_OBJS) $(patsubst %,$(BUILD_DIR)/%.o,$(BINS))

all: build

build: $(BINS)
	@echo "Complete making $(BINS)."

$(BINS): %: $(BUILD_DIR)/%.o $(COMMON_OBJS) $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(BUILD_DIR)/$@.o $(COMMON_OBJS) $(LINK_LIBS)

# no errno from the math functions, so that GCC can call their vector variants (utility/simd_math.hpp)
$(BUILD_DIR)/dg_init.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)

$(BUILD_DIR)/%.o: %.cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CXXINC) -MMD -MP -MT $@ -o $@ -c $<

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

# The launcher is $(MPIEXEC) of sysdep/Makedef.* (written there with quotes for the job scripts).
MPIRUN = $(subst ",,$(MPIEXEC))

run: $(BINS)
	$(MPIRUN) $(TPROC) ./dg_init $(INITCONF)
	$(MPIRUN) $(TPROC) ./dg_run $(RUNCONF)

NCCOMPARE = ../tools/nccompare
$(NCCOMPARE):
	$(MAKE) -C ../tools

# The global attribute "source" has the commit each program was built from.
compare: $(NCCOMPARE)
	@files=$$(ls init_*.pe*.nc restart_*.pe*.nc history.pe*.nc 2> /dev/null); \
	if [ -z "$$files" ]; then echo "no output files: make run first"; exit 1; fi; \
	failed=""; \
	for f in $$files; do \
	  $(NCCOMPARE) -t $(CMP_TOL) -x source $$f $(FORTRAN_DIR)/$$f || failed="$$failed $$f"; \
	done; \
	if [ -n "$$failed" ]; then echo "FAILED:$$failed"; exit 1; \
	else echo "All files agree with $(FORTRAN_DIR) (relative differences <= $(CMP_TOL))."; fi

clean:
	rm -rf $(BUILD_DIR)

distclean: clean
	rm -f $(BINS) *LOG* history*.nc init_*.nc restart_*.nc monitor.peall

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build run compare clean distclean

-include $(patsubst %.o,%.d,$(OBJS))
