################################################################################
#
# Test case inertia_gravity_wave of the C++ version of the regional atmospheric
# model. init.conf and run.conf are those of the Fortran model
# (model/atm_nonhydro3d/test/case/inertia_gravity_wave).
#
#   make             build scale-dg_cpp and scale-dg_cpp_init (in BINDIR)
#   make run         make the initial data and run the model
#   make compare     compare the netCDF files (init, restart and history) with
#                    those of the Fortran model (FORTRAN_DIR, which must have been
#                    run with the same settings), allowing relative differences up
#                    to CMP_TOL. The default covers the different rounding of exp
#                    and pow (libmvec) in gfortran and C++.
#
################################################################################

TOPDIR      = $(abspath ../../../../..)
SYSDEP_DIR := $(TOPDIR)/sysdep

include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

INITCONF = init.conf
RUNCONF  = run.conf
TPROC    = 4
FORTRAN_DIR = $(TOPDIR)/model/atm_nonhydro3d/test/case/inertia_gravity_wave
CMP_TOL  = 1e-6

SRCDIR    = $(TOPDIR)/model/atm_nonhydro3d_cpp/src
TOOLSDIR  = $(SCALEFELIBDIR)/sample_cpp/tools
NCCOMPARE = $(TOOLSDIR)/nccompare
# The launcher is $(MPIEXEC) of sysdep/Makedef.* (written there with quotes for the job scripts).
MPIRUN    = $(subst ",,$(MPIEXEC))

all: build

build:
	$(MAKE) -C $(SRCDIR) build

run: build
	$(MPIRUN) $(TPROC) $(BINDIR)/scale-dg_cpp_init$(POSTFIX) $(INITCONF)
	$(MPIRUN) $(TPROC) $(BINDIR)/scale-dg_cpp$(POSTFIX) $(RUNCONF)

# The global attribute "source" has the commit each program was built from.
compare:
	$(MAKE) -C $(TOOLSDIR) nccompare
	@files=$$(ls init_*.pe*.nc restart_*.pe*.nc history.pe*.nc 2> /dev/null); \
	if [ -z "$$files" ]; then echo "no output files: make run first"; exit 1; fi; \
	failed=""; \
	for f in $$files; do \
	  $(NCCOMPARE) -t $(CMP_TOL) -x source $$f $(FORTRAN_DIR)/$$f || failed="$$failed $$f"; \
	done; \
	if [ -n "$$failed" ]; then echo "FAILED:$$failed"; exit 1; \
	else echo "All files agree with $(FORTRAN_DIR) (relative differences <= $(CMP_TOL))."; fi

.PHONY : all build run compare
