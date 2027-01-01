################################################################################
#
# Makefile for the tools of the C++ samples:
#   nccompare      compare two netCDF files (e.g. the history of the C++ and the Fortran versions)
#   numerrcompare  compare two logs of the numerical errors (LOG_NUMERROR.peall)
#
################################################################################

TOPDIR     = $(abspath ../../..)
SYSDEP_DIR := $(TOPDIR)/sysdep

include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

all: nccompare numerrcompare

# A host program: built without the OpenACC options of CXXFLAGS.
nccompare: nccompare.cpp
	$(CXX) -O2 -std=c++17 $(SCALE_NETCDF_INCLUDE) -o $@ $< $(SCALE_NETCDF_LIBS)

numerrcompare: numerrcompare.cpp
	$(CXX) -O2 -std=c++17 -o $@ $<

clean:
	rm -f nccompare numerrcompare

distclean: clean

.PHONY : all clean distclean
