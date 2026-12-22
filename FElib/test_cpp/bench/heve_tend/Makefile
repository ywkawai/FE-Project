################################################################################
#
# Makefile for the prototype of the fused solver kernels (the volume terms of the
# HEVE tendency of the nonhydrostatic 3D dynamical core), C++
# (FElib/src_cpp) versus Fortran (FElib/src), with a C++ main program.
#
# Like the C binding tests (FElib/test_cpp/cbind), it needs FElib (Fortran,
# libScaleFECore; its modules in $(MODDIR)) and the SCALE library besides the
# C++ library. It is built by `make -C FElib/src_cpp bench_build` (not by
# `make test`) and run with `make run` (on a GPU node for an OpenACC build).
#
################################################################################

TOPDIR           = $(abspath ../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep

BINNAME = bench_heve_tend
FOBJ    = bench_heve_tend_f

BUILD_DIR = "undefined"
include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)

# Arguments of the program: [orders] [MiB of the inputs and outputs] [iters]
ARGS =

all: build

build: $(BINNAME)
	@echo "Complete making $(BINNAME)."

$(BINNAME): $(BUILD_DIR)/$(BINNAME).o $(BUILD_DIR)/$(FOBJ).o $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(BUILD_DIR)/$(BINNAME).o $(BUILD_DIR)/$(FOBJ).o $(LINK_LIBS)

$(BUILD_DIR)/$(BINNAME).o: $(BINNAME).cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -MMD -MP -MT $@ -o $@ -c $<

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

RUN = $(subst ",,$(MPIEXEC)) 1

run: $(BINNAME)
	$(RUN) ./$(BINNAME) $(ARGS)

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .F90 .d

.PHONY : all build run clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
