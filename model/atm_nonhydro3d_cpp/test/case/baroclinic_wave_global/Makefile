################################################################################
#
# Test case baroclinic_wave_global of the C++ version of the atmospheric model (global
# mode). The configuration files are those of the Fortran model
# (model/atm_nonhydro3d/test/case/baroclinic_wave_global).
# The topography is not supported yet on the global mesh: here skip_topo = .true., and
# there is neither PARAM_MKTOPO nor TOPO_IN_BASENAME.
# See ../../Makefile.common for the targets.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/baroclinic_wave_global
TPROC       = 24

include ../../Makefile.common
