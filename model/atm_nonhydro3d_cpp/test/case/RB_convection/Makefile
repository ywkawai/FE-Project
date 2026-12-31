################################################################################
#
# Test case RB_convection of the C++ version of the regional atmospheric model
# (the Rayleigh-Benard convection between two walls with fixed heat fluxes, with the
# viscosity and the diffusion of TB_TYPE = 'DNS'). init.conf and run.conf are those
# of the Fortran model (model/atm_nonhydro3d/test/case/RB_convection).
# See ../../Makefile.common for the targets.
#
# The random numbers of the initial disturbance are different from those of the
# Fortran model. To compare the results (make compare), set PERTURB_TYPE = "BUBBLE" in
# init.conf of both, or run both from the same initial data.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/RB_convection
TPROC       = 16

include ../../Makefile.common
