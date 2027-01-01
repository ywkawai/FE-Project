################################################################################
#
# Makefile for the reference manual
#
################################################################################

TOPDIR = ../..

# version number shown in the manual
export FE_PROJECT_VERSION = $(shell cat $(TOPDIR)/model/atm_nonhydro3d/VERSION)

all: html

# "clean" removes the old files left for the modules that no longer exist
dox:
				$(MAKE) -C $(TOPDIR)/FElib/doc clean
				$(MAKE) -C $(TOPDIR)/FElib/doc dox
				$(MAKE) -C $(TOPDIR)/model/atm_nonhydro3d/doc clean
				$(MAKE) -C $(TOPDIR)/model/atm_nonhydro3d/doc dox

html: dox
				rm -rf html
				doxygen FE-Project.cfg

clean:
				rm -rf html doxygen_warnings.log

allclean: clean
				$(MAKE) -C $(TOPDIR)/FElib/doc clean
				$(MAKE) -C $(TOPDIR)/model/atm_nonhydro3d/doc clean

.PHONY: all dox html clean allclean
