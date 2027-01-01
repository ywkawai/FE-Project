################################################################################
#
# Makefile for the C++ version of sample/advect3d (3D linear advection).
#
# It needs the C++ library (libScaleFECoreCpp), FElib (Fortran, libScaleFECore)
# and the SCALE library:
#   make -C ../../src && make -C ../../src_cpp build install
#
#   make             build test_advect3d
#   make run         run it with test.conf (history.pe000000.nc, LOG.pe000000)
#   make compare     compare history.pe000000.nc and LOG_NUMERROR.peall (the
#                    numerical errors, with Do_NumErrorAnalysis) with those of
#                    the Fortran version (FORTRAN_DIR, default ../../../sample/advect3d,
#                    which must have been run with the same test.conf)
#
################################################################################

TOPDIR           = $(abspath ../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep
BUILD_DIR        = ./.libs

BINNAME = test_advect3d
SRCS    = test_advect3d.cpp advect3d_kernel.cpp

RUNCONF = test.conf
TPROC   = 1
FORTRAN_DIR = $(TOPDIR)/sample/advect3d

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
NUMERRCOMPARE = ../tools/numerrcompare
$(NCCOMPARE) $(NUMERRCOMPARE):
	$(MAKE) -C ../tools

compare: $(NCCOMPARE) $(NUMERRCOMPARE)
	$(NCCOMPARE) history.pe000000.nc $(FORTRAN_DIR)/history.pe000000.nc
	@if [ -f LOG_NUMERROR.peall ]; then \
	  echo $(NUMERRCOMPARE) LOG_NUMERROR.peall $(FORTRAN_DIR)/LOG_NUMERROR.peall; \
	  $(NUMERRCOMPARE) LOG_NUMERROR.peall $(FORTRAN_DIR)/LOG_NUMERROR.peall; \
	fi

clean:
	rm -rf $(BUILD_DIR)

distclean: clean
	rm -f $(BINNAME) LOG* history*.nc

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build run compare clean distclean

-include $(patsubst %.o,%.d,$(OBJS))
