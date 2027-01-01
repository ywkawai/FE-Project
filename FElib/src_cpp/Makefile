################################################################################
#
# Makefile for FElib C++ implementation (libScaleFECpp)
#
################################################################################

TOPDIR      =../../
SYSDEP_DIR :=../../sysdep

BUILD_DIR = "undefined"
include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

LIBNAME = libScaleFECoreCpp$(POSTFIX).a

VPATH = \
	common:element:mesh:data:atmosphere:cloud:fluid_dyn_solver:turbulence:bl_turbulence:surface:radiation:file:

OBJS_NAME_COMMON = \
	scale_sparsemat.o   \
	scale_polynomial.o  \
	scale_linalgebra.o  \
	scale_timeint_rk_butcher_tab.o \
	scale_timeint_rk.o  \
	scale_const.o       \
	scale_random.o      \
	scale_cbind_scalelib.o \
	scale_namelist.o \
	scale_namelist_log.o \
	scale_time_manager.o

OBJS_NAME_ELEMENT = \
	scale_element_lgl1d.o \
	scale_element_base.o \
	scale_element_line.o \
	scale_element_quadrilateral.o \
	scale_element_hexahedral.o \
	scale_element_modalfilter.o \
	scale_element_operation.o

OBJS_NAME_MESH = \
	scale_meshutil_common.o \
	scale_meshutil_1d.o \
	scale_meshutil_2d.o \
	scale_meshutil_3d.o \
	scale_localmesh_base.o \
	scale_localmesh_1d.o \
	scale_localmesh_2d.o \
	scale_localmesh_3d.o \
	scale_mesh_base.o \
	scale_mesh_base1d.o \
	scale_mesh_base2d.o \
	scale_mesh_base3d.o \
	scale_mesh_linedom1d.o \
	scale_mesh_rectdom2d.o \
	scale_mesh_cubedom3d.o \
	scale_mesh_bndinfo.o \
	scale_meshutil_vcoord.o \
	scale_mesh_topography.o \
	scale_meshutil_cubedsphere.o \
	scale_mesh_cubedspheredom2d.o \
	scale_mesh_cubedspheredom3d.o

OBJS_NAME_DATA = \
	scale_localmeshfield_base.o \
	scale_meshfield_base.o \
	scale_meshfieldcomm_base.o \
	scale_meshfieldcomm_1d.o \
	scale_meshfieldcomm_rectdom2d.o \
	scale_meshfieldcomm_cubedom3d.o \
	scale_meshfieldcomm_cubedsphere.o \
	scale_meshfieldcomm_cubedspheredom2d.o \
	scale_meshfieldcomm_cubedspheredom3d.o \
	scale_meshfield_analysis_numerror.o

OBJS_NAME_ATMOSPHERE = \
	scale_atmos_thermodyn.o

OBJS_NAME_CLOUD = \
	scale_cbind_atm_phy_mp.o \
	scale_cbind_atm_phy_mac.o \
	scale_atm_phy_mp_dgm_driver.o \
	scale_atm_phy_mac_dgm_driver.o \
	scale_atm_phy_cloud_dgm_sedimentation.o \
	scale_atm_phy_cloud_dgm_condensate_removal.o \
	scale_atm_phy_cloud_dgm_common.o

OBJS_NAME_FLUID_DYN_SOLVER = \
	scale_atm_dyn_dgm_nonhydro3d_common.o \
	scale_atm_dyn_dgm_none.o \
	scale_atm_dyn_dgm_nonhydro3d_rhot_common.o \
	scale_atm_dyn_dgm_nonhydro3d_rhot_heve.o \
	scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.o \
	scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_vi.o \
	scale_atm_dyn_dgm_globalnonhydro3d_rhot.o \
	scale_atm_dyn_dgm_bnd.o \
	scale_atm_dyn_dgm_modalfilter.o \
	scale_atm_dyn_dgm_spongelayer.o \
	scale_atm_dyn_dgm_trcadvect3d_heve.o \
	scale_atm_dyn_dgm_driver_base.o \
	scale_atm_dyn_dgm_driver_nonhydro3d.o \
	scale_atm_dyn_dgm_driver_trcadv3d.o \
	scale_atm_dyn_dgm_nonhydro3d_numdiff.o \
	scale_atm_dyn_dgm_hydrostatic.o

OBJS_NAME_TURBULENCE = \
	scale_atm_phy_tb_dgm_common.o \
	scale_atm_phy_tb_dgm_dns.o \
	scale_atm_phy_tb_dgm_smg.o \
	scale_atm_phy_tb_dgm_globalsmg.o \
	scale_atm_phy_tb_dgm_driver.o

OBJS_NAME_BL_TURBULENCE = \
	scale_atm_phy_bl_dgm_mynn_lv2.o \
	scale_atm_phy_bl_dgm_common.o

OBJS_NAME_SURFACE = \
	scale_atm_phy_sf_dgm_driver.o \
	scale_atm_phy_sf_simple_2d.o

OBJS_NAME_RADIATION = \
	scale_cbind_atmos_solarins.o \
	scale_atm_phy_rd_solarins_simple.o \
	scale_atm_phy_rd_dgm_simple.o \
	scale_atm_phy_rd_dgm_common.o

OBJS_NAME_FILE = \
	scale_file_common_meshfield.o \
	scale_file_base_meshfield.o \
	scale_file_history_meshfield.o \
	scale_file_monitor_meshfield.o \
	scale_file_restart_meshfield.o

OBJS_NAME = \
	$(OBJS_NAME_COMMON) \
	$(OBJS_NAME_ELEMENT) \
	$(OBJS_NAME_MESH) \
	$(OBJS_NAME_DATA) \
	$(OBJS_NAME_ATMOSPHERE) \
	$(OBJS_NAME_CLOUD) \
	$(OBJS_NAME_FLUID_DYN_SOLVER) \
	$(OBJS_NAME_TURBULENCE) \
	$(OBJS_NAME_BL_TURBULENCE) \
	$(OBJS_NAME_SURFACE) \
	$(OBJS_NAME_RADIATION) \
	$(OBJS_NAME_FILE)

# Tests of the C++ library: FElib/test_cpp/{unit,cbind,compare,bench}/<group>/<name>
CPP_TESTROOT = $(SCALEFELIBDIR)/test_cpp

# Unit tests of the C++ library (FElib/test_cpp/unit/<src_cpp directory>/<module>), run by `make test`
CPP_TEST_DIRS = $(sort $(patsubst %/Makefile, %, $(wildcard $(CPP_TESTROOT)/unit/*/*/Makefile)))
# One target per test directory (test_build/<dir under FElib/test_cpp/unit>), so that `make -jN` builds them in parallel
CPP_TEST_BUILD_TARGETS = $(patsubst $(CPP_TESTROOT)/unit/%, test_build/%, $(CPP_TEST_DIRS))

# Tests of the C binding to the SCALE library (FElib/test_cpp/cbind/*), run by
# `make test_cbind`. They also need FElib (Fortran, libScaleFECore) and the
# SCALE library built, so `make test` does not run them.
CBIND_TEST_DIRS = $(sort $(patsubst %/Makefile, %, $(wildcard $(CPP_TESTROOT)/cbind/*/Makefile)))
CBIND_BUILD_TARGETS = $(patsubst $(CPP_TESTROOT)/%, fortran_test_build/%, $(CBIND_TEST_DIRS))

# Comparisons of the results with the Fortran version (FElib/test_cpp/compare/*): the
# same computation is called from Fortran (bind(C) wrappers) and C++ on the same
# inputs, run by `make test_compare`. Like the C binding tests, they need FElib
# (Fortran) built. The comparisons of the files run a set of representative cases;
# `make test_compare TEST_FULL=T` runs all of them.
COMPARE_TEST_DIRS = $(sort $(patsubst %/Makefile, %, $(wildcard $(CPP_TESTROOT)/compare/*/Makefile)))
COMPARE_BUILD_TARGETS = $(patsubst $(CPP_TESTROOT)/%, fortran_test_build/%, $(COMPARE_TEST_DIRS))

# Performance comparisons with the Fortran version (FElib/test_cpp/bench/*), built by
# `make bench_build` and run by hand (`make -C <dir> run`, on a GPU node for an
# OpenACC build). Like the C binding tests, they need FElib (Fortran) built.
BENCH_DIRS = $(sort $(patsubst %/Makefile, %, $(wildcard $(CPP_TESTROOT)/bench/*/Makefile)))
BENCH_BUILD_TARGETS = $(patsubst $(CPP_TESTROOT)/%, fortran_test_build/%, $(BENCH_DIRS))

#------------------------------------------
OBJS = $(patsubst %, $(BUILD_DIR)/%, $(OBJS_NAME))
DEPS = $(OBJS:.o=.d)

all:
	$(MAKE) build
	$(MAKE) install

build:
	@echo;echo "Entering FElib/src_cpp..."
	mkdir -p $(BUILD_DIR)
	$(MAKE) $(LIBNAME)
	@echo "Complete making $(LIBNAME)."

# Depends on build so that `make -jN build install` does not install before the library is built.
install: build
	mkdir -p $(LIBDIR)
	install $(LIBNAME) $(LIBDIR)

$(LIBNAME): $(OBJS)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@

$(BUILD_DIR):
	mkdir -p $@

# Number of the tests which run at the same time (each uses up to 24 MPI processes)
TEST_RUN_JOBS ?= 1

# $(call run_tests,DIRS,NAME): runs the tests of DIRS, TEST_RUN_JOBS at a time. When a test ends, its result, name
# and time are printed; then follow the outputs of all the tests in the order of DIRS, and the failures.
# For each test, <name>.txt (output) and <name>.res (result) are written in $(BUILD_DIR)/test_logs.
define run_tests
@mkdir -p $(BUILD_DIR)/test_logs; \
	for t in $(patsubst $(CPP_TESTROOT)/%,%,$(1)); do echo "not run" > $(BUILD_DIR)/test_logs/$$(echo $$t | tr / _).res; done; \
	printf '%s\n' $(patsubst $(CPP_TESTROOT)/%,%,$(1)) | xargs -P $(TEST_RUN_JOBS) -I{} sh -c \
	  'f=$(BUILD_DIR)/test_logs/$$(echo {} | tr / _); t0=$$(date +%s); \
	  if $(MAKE) -C $(CPP_TESTROOT)/{} build run > $$f.txt 2>&1; then r=ok; else r=FAILED; fi; \
	  echo $$r > $$f.res; echo "$$r: {} ($$(($$(date +%s) - t0)) s)"'; \
	failed=""; \
	for t in $(patsubst $(CPP_TESTROOT)/%,%,$(1)); do \
	  f=$(BUILD_DIR)/test_logs/$$(echo $$t | tr / _); echo; echo "### $$t"; cat $$f.txt; \
	  [ "$$(cat $$f.res)" = ok ] || failed="$$failed $$t"; \
	done; \
	echo; \
	if [ -n "$$failed" ]; then echo "$(2) FAILED:$$failed"; exit 1; \
	else echo "All $(2) passed ($(words $(1)) tests)."; fi
endef

# Build and install the library, then build and run every C++ unit test.
# With `make -jN test`, the library and the tests are compiled in parallel
# (N jobs at most); the tests are then run TEST_RUN_JOBS at a time. A test that
# fails to build is built again when it is run, which reports it with the failures.
# Keeps going after a failing test and reports all failures at the end.
test:
	$(MAKE) build
	$(MAKE) install
	-$(MAKE) test_build
	$(call run_tests,$(CPP_TEST_DIRS),C++ unit tests)

# Build every C++ unit test (the library must be installed); parallel with -jN.
test_build: $(CPP_TEST_BUILD_TARGETS)

$(CPP_TEST_BUILD_TARGETS): test_build/%:
	$(MAKE) -C $(CPP_TESTROOT)/unit/$* build

# Like `make test`, test_cbind and test_compare compile in parallel with -jN, and
# then run the tests TEST_RUN_JOBS at a time.
test_cbind_build: $(CBIND_BUILD_TARGETS)

test_compare_build: $(COMPARE_BUILD_TARGETS)

$(CBIND_BUILD_TARGETS) $(COMPARE_BUILD_TARGETS) $(BENCH_BUILD_TARGETS): fortran_test_build/%:
	$(MAKE) -C $(CPP_TESTROOT)/$* build

test_cbind:
	$(MAKE) build
	$(MAKE) install
	-$(MAKE) test_cbind_build
	$(call run_tests,$(CBIND_TEST_DIRS),C binding tests)

test_compare:
	$(MAKE) build
	$(MAKE) install
	-$(MAKE) test_compare_build
	$(call run_tests,$(COMPARE_TEST_DIRS),Fortran comparison tests)

bench_build:
	$(MAKE) build
	$(MAKE) install
	$(MAKE) $(BENCH_BUILD_TARGETS)

test_clean:
	@for d in $(CPP_TEST_DIRS) $(CBIND_TEST_DIRS) $(COMPARE_TEST_DIRS) $(BENCH_DIRS); do $(MAKE) -C $$d distclean; done

clean:
	rm -rf $(BUILD_DIR)
	rm -f *.o *.d

distclean: clean
	rm -f $(LIBNAME)

allclean: distclean
	rm -f $(LIBDIR)/$(LIBNAME)

.SUFFIXES:
.SUFFIXES: .o .cpp .d

# The files that include utility/simd_math.hpp, or whose vectorized loops call sqrt
# (CXXFLAGS_NOMATHERRNO: set in Makedef for GCC; no errno, as in gfortran)
$(BUILD_DIR)/scale_atm_dyn_dgm_nonhydro3d_common.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_dyn_dgm_hydrostatic.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_vi.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_dyn_dgm_globalnonhydro3d_rhot.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_dyn_dgm_trcadvect3d_heve.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_phy_tb_dgm_smg.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)
$(BUILD_DIR)/scale_atm_phy_tb_dgm_globalsmg.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)

$(BUILD_DIR)/%.o : %.cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common -MMD -MP -MT $@ -o $@ -c $<

.PHONY : all build install test test_build $(CPP_TEST_BUILD_TARGETS) test_cbind test_compare \
	test_cbind_build test_compare_build $(CBIND_BUILD_TARGETS) $(COMPARE_BUILD_TARGETS) $(BENCH_BUILD_TARGETS) bench_build test_clean clean distclean allclean

-include $(DEPS)
