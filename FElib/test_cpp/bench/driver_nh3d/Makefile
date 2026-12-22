################################################################################
#
# Makefile for the performance of the C++ driver of the regional nonhydrostatic
# 3D dynamical core on the inertia gravity wave (bench_driver_nh3d.cpp), for the
# comparison with the Fortran model scale-dg by the PROF items (S4d). It needs
# FElib (Fortran, for the C binding of SCALE) and the SCALE library besides the
# C++ library. Built by `make -C FElib/src_cpp bench_build`; run by hand, e.g.
#   make run ARGS="--nex 6 --ney 6 --nez 4 --nstep 100"
#   mpiexec -n 4 ./bench_driver_nh3d --nprcx 2 --nprcy 2
# (the PROF items are written to LOG.pe000000).
#
################################################################################

TOPDIR           = $(abspath ../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep

BINNAME = bench_driver_nh3d

BUILD_DIR = "undefined"
include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)

ARGS =

all: build

build: $(BINNAME)
	@echo "Complete making $(BINNAME)."

$(BINNAME): $(BUILD_DIR)/$(BINNAME).o $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(BUILD_DIR)/$(BINNAME).o $(LINK_LIBS)

$(BUILD_DIR)/$(BINNAME).o: $(BINNAME).cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -MMD -MP -MT $@ -o $@ -c $<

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

RUN = $(subst ",,$(MPIEXEC)) 1

run: $(BINNAME)
	$(RUN) ./$(BINNAME) $(ARGS)

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build run clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
