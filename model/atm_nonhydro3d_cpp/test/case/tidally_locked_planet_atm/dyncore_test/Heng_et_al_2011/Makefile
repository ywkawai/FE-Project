################################################################################
#
# Test case Heng_et_al_2011 of the C++ version of the atmospheric model (global
# mode). The configuration files are those of the Fortran model
# (model/atm_nonhydro3d/test/case/tidally_locked_planet_atm/dyncore_test/Heng_et_al_2011).
# See ../../../../Makefile.common for the targets.
#
# "make run" makes the initial data and runs the first spin-up (run_spinup1.conf, 50
# days). The other periods start from the restart data of the one before; run them in this order:
#   mpiexec -n 24 ./scale-dg_cpp run_spinup2.conf   # 150 days
#   mpiexec -n 24 ./scale-dg_cpp run1.conf          # 500 days
#   mpiexec -n 24 ./scale-dg_cpp run2.conf          # 500 days
#
# The flow becomes chaotic, so that "make compare" is meaningful only for a short
# integration (set TIME_DURATION and the output interval of both models).
#
################################################################################

TOPDIR      = $(abspath ../../../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/tidally_locked_planet_atm/dyncore_test/Heng_et_al_2011
RUNCONF     = run_spinup1.conf
TPROC       = 24
RUN_DIRS    = run_spinup1 run_spinup2 run1 run2

include ../../../../Makefile.common
