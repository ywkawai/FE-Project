################################################################################
#
# Makefile for the test of the C binding to scale_const (C++ main program).
#
# Unlike the C++ unit tests (FElib/test_cpp/unit, test_cpp/Makefile.common), this
# program calls the SCALE library through FElib/src/common/scale_cbind_scalelib.F90,
# so FElib (Fortran, libScaleFECore) and the SCALE library must be built
# first. It is run by `make -C FElib/src_cpp test_cbind`, not by `make test`.
# The C++ main is linked with the Fortran driver ($(LD)) plus the C++ runtime
# and the option to leave out the Fortran main ($(CXX_RUNTIME_LIBS) and
# $(LDFLAGS_CXXMAIN), set in sysdep/Makedef.*).
#
################################################################################

TOPDIR           = $(abspath ../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep

BINNAME = test_const_cbind

BUILD_DIR = "undefined"
include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)

all: build

build: $(BINNAME)
	@echo "Complete making $(BINNAME)."

$(BINNAME): $(BUILD_DIR)/$(BINNAME).o $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(BUILD_DIR)/$(BINNAME).o $(LINK_LIBS)

$(BUILD_DIR)/$(BINNAME).o: $(BINNAME).cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -I$(SCALEFELIBDIR)/test_cpp -MMD -MP -MT $@ -o $@ -c $<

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

# Two runs (one MPI process each): without a configuration file (the Fortran
# defaults must equal DefaultConstTable()), and with test.conf (values
# changed by PARAM_CONST must reach the C++ side). The launcher is $(MPIEXEC)
# of sysdep/Makedef.* (written there with quotes for the job scripts);
# some MPI libraries (e.g. HPC-X of nvhpc) cannot start without it.
RUN = $(subst ",,$(MPIEXEC)) 1

run: $(BINNAME)
	$(RUN) ./$(BINNAME) default
	$(RUN) ./$(BINNAME) changed test.conf

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG*

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build run check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
