################################################################################
#
# Makefile for each test program
#
################################################################################

PWD         = $(shell pwd)
TOPDIR      = $(abspath ../../../..)
FELIB_TEST_DIR = ../../

BINNAME = test_timeint_rk
OBJS    = mod_timeint_rk_scenario.o

RUNCONF         = test.conf
TPROC           = 1
OMP_NUM_THREADS = 1

#------------------------------------------------------
include $(FELIB_TEST_DIR)/Makefile.common

# Dependencies of the modules used by the scenario test
$(BUILD_DIR)/mod_timeint_rk_scenario.o: timeint_rk_scenario.inc $(LIBS)
