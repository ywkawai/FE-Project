################################################################################
#
# Makefile for the test of the process context, log, profiler and abort of the C binding (C++ main program).
#
# Unlike the C++ unit tests (FElib/test_cpp/unit, test_cpp/Makefile.common), this
# program calls the SCALE library through FElib/src/common/scale_cbind_scalelib.F90,
# so FElib (Fortran, libScaleFECore) and the SCALE library must be built
# first. It is run by `make -C FElib/src_cpp test_cbind`, not by `make test`.
# The C++ main is linked with the Fortran driver ($(LD)) plus the C++ runtime
# and the option to leave out the Fortran main ($(CXX_RUNTIME_LIBS) and
# $(LDFLAGS_CXXMAIN), set in sysdep/Makedef.*).
#
################################################################################

TOPDIR           = $(abspath ../../../..)
SCALEFELIBDIR    := $(TOPDIR)/FElib
SYSDEP_DIR       := $(TOPDIR)/sysdep

BINNAME = test_prof_log_cbind

BUILD_DIR = "undefined"
include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

LINK_LIBS = $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)

all: build

build: $(BINNAME)
	@echo "Complete making $(BINNAME)."

$(BINNAME): $(BUILD_DIR)/$(BINNAME).o $(LIBCPP) $(LIBFE)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(BUILD_DIR)/$(BINNAME).o $(LINK_LIBS)

$(BUILD_DIR)/$(BINNAME).o: $(BINNAME).cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -I$(SCALEFELIBDIR)/test_cpp -MMD -MP -MT $@ -o $@ -c $<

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

# Runs with 2 MPI processes (the launcher is $(MPIEXEC) of sysdep/Makedef.*,
# written there with quotes for the job scripts):
#  normal: the checks in the program, then the log file of the master process
#          (LOG_prof_log.pe000000) must contain the INFO/PROGRESS messages and the
#          report of the measured items (level 3 must not be reported, a long
#          name is truncated to H_SHORT=32 characters), and the standard output
#          must contain the WARN message;
#  normal with test_level3.conf (PROF_rap_level = 3): the C++ copy of the level
#          must be 3, and the level-3 item must be reported;
#  abort:  one rank throws while the other waits in MPI_Barrier; the run must
#          end with a nonzero status without hanging and the message must be written by LOG_ERROR.
# TEST_MPIEXEC overrides the launcher, as in the unit tests (e.g. with
# --oversubscribe where there are fewer cores than processes).
TEST_MPIEXEC ?= $(subst ",,$(MPIEXEC))
MPIRUN = $(TEST_MPIEXEC)
LOGF   = LOG_prof_log.pe000000
LOGF3  = LOG_prof_log_lv3.pe000000
# A hang of the abort run (the failure that RunScaleMain prevents) is stopped
# after 60 s (exit status 124 of timeout) and counted as a failure.
TIMEOUT = $(if $(shell command -v timeout 2>/dev/null),timeout 60)

run: $(BINNAME)
	rm -f LOG_prof_log* normal.out normal3.out abort.out
	$(MPIRUN) 2 ./$(BINNAME) normal test.conf 2 > normal.out 2>&1 || { cat normal.out; exit 1; }
	@grep -v "  ok:" normal.out | grep -E "checks run|succeeded|FAILED" || true
	$(MPIRUN) 2 ./$(BINNAME) normal test_level3.conf 3 > normal3.out 2>&1 || { cat normal3.out; exit 1; }
	@grep -v "  ok:" normal3.out | grep -E "checks run|succeeded|FAILED" || true
	@fail=0; \
	chk() { if grep -qF -- "$$2" $$1; then echo "  ok: $$1 contains '$$2'"; else echo "  FAILED: $$1 does not contain '$$2'"; fail=1; fi; }; \
	chk $(LOGF) "INFO  [test_prof_log] hello from C++ on rank 0"; \
	chk $(LOGF) "+++++ progress from C++"; \
	chk $(LOGF) "INFO  [PROF_rapreport]"; \
	chk $(LOGF) " cbind_outer "; \
	chk $(LOGF) " cbind_sleep "; \
	chk $(LOGF) " cbind_scope "; \
	chk $(LOGF) " cbind_long_name_truncated_to_32_ "; \
	chk normal.out "WARN  [test_prof_log] a warning from C++"; \
	if grep -q "cbind_level3" $(LOGF); then echo "  FAILED: the level-3 item is reported"; fail=1; \
	else echo "  ok: the level-3 item is not reported"; fi; \
	chk $(LOGF3) " cbind_level3 "; \
	if awk '/ cbind_sleep / { sub(/.*T\(avg\)=/, ""); t = $$1 + 0; exit !(t > 0.15 && t < 0.5) } END { }' $(LOGF); \
	then echo "  ok: cbind_sleep took about 0.2 s"; else echo "  FAILED: the time of cbind_sleep"; fail=1; fi; \
	$(TIMEOUT) $(MPIRUN) 2 ./$(BINNAME) abort test.conf > abort.out 2>&1; st=$$?; \
	if [ $$st -eq 0 ]; then echo "  FAILED: the abort run ended with status 0"; fail=1; \
	elif [ $$st -eq 124 ]; then echo "  FAILED: the abort run hung (stopped by timeout)"; fail=1; \
	else echo "  ok: the abort run ended with a nonzero status ($$st)"; fi; \
	chk abort.out "uncaught exception: intended failure for the test"; \
	if [ $$fail -ne 0 ]; then echo "test_prof_log_cbind FAILED."; exit 1; fi; \
	echo "test_prof_log_cbind: the log, report and abort checks passed."

check: run

clean:
	rm -rf $(BUILD_DIR)
	rm -f LOG* normal.out normal3.out abort.out

distclean: clean
	rm -f $(BINNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build run check clean distclean

-include $(BUILD_DIR)/$(BINNAME).d
