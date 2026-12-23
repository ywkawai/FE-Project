################################################################################
#
# Makefile for the tools of the C++ samples:
#   nccompare  compare two netCDF files (e.g. the history of the C++ and the Fortran versions)
#
################################################################################

TOPDIR     = $(abspath ../..)
SYSDEP_DIR := $(TOPDIR)/sysdep

include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

all: nccompare

# A host program: built without the OpenACC options of CXXFLAGS.
nccompare: nccompare.cpp
	$(CXX) -O2 -std=c++17 $(SCALE_NETCDF_INCLUDE) -o $@ $< $(SCALE_NETCDF_LIBS)

clean:
	rm -f nccompare

distclean: clean

.PHONY : all clean distclean
