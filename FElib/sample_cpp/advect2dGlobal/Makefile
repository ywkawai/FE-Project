################################################################################
#
# Makefile for the C++ version of sample/advect2dGlobal (2D linear advection on the sphere).
#
# It needs the C++ library (libScaleFECoreCpp), FElib (Fortran, libScaleFECore)
# and the SCALE library:
#   make -C ../../src && make -C ../../src_cpp build install
#
#   make             build test_advect2dGlobal
#   make run         run it with test.conf (history.pe000000.nc, LOG.pe000000)
#   make compare     compare the history files with those of the Fortran version (FORTRAN_DIR,
#                    default ../../../sample/advect2dGlobal, which must have been run with the
#                    same test.conf and number of processes). The values agree to
#                    rounding errors (COMPARE_OPTS), and the unit of lon and lat differs
#
################################################################################

TOPDIR           = $(abspath ../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep
BUILD_DIR        = ./.libs

BINNAME = test_advect2dGlobal
SRCS    = test_advect2dGlobal.cpp advect2dGlobal_kernel.cpp

RUNCONF = test.conf
TPROC   = 2
FORTRAN_DIR = $(TOPDIR)/sample/advect2dGlobal
COMPARE_OPTS = -t 1.0e-6 -x units

include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)
CXXINC    = -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -I$(SCALEFELIBDIR)/sample_cpp

OBJS = $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(SRCS))

all: build

build: $(BINNAME)
	@echo "Complete making $(BINNAME)."

$(BINNAME): $(OBJS) $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(OBJS) $(LINK_LIBS)

# The velocity is computed with many mathematical functions in every stage
# (CXXFLAGS_NOMATHERRNO: set in Makedef for GCC; no errno, as in gfortran)
$(BUILD_DIR)/test_advect2dGlobal.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)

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

run: $(BINNAME)
	$(MPIRUN) $(TPROC) ./$(BINNAME) $(RUNCONF)

NCCOMPARE = ../tools/nccompare
$(NCCOMPARE):
	$(MAKE) -C ../tools

compare: $(NCCOMPARE)
	@ret=0; for f in history.pe*.nc; do \
	  echo $(NCCOMPARE) $(COMPARE_OPTS) $$f $(FORTRAN_DIR)/$$f; \
	  $(NCCOMPARE) $(COMPARE_OPTS) $$f $(FORTRAN_DIR)/$$f || ret=1; \
	done; exit $$ret

clean:
	rm -rf $(BUILD_DIR)

distclean: clean
	rm -f $(BINNAME) LOG* history*.nc

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build run compare clean distclean

-include $(patsubst %.o,%.d,$(OBJS))
