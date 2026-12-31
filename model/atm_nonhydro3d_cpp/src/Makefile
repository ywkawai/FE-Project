################################################################################
#
# Makefile for the C++ version of the atmospheric model
# (model/atm_nonhydro3d): scale-dg_cpp and scale-dg_cpp_init
#
# It needs FElib (Fortran), the C++ library and the SCALE library:
#   make -C ../../../FElib/src && make -C ../../../FElib/src_cpp build install
#
#   make / make build   build the library libScaleDGCpp and the programs (in BINDIR)
#
# The programs are linked with the user part USER_SRC (absolute path; see
# user/user_base.hpp). The default, user/user.cpp, has no initial state: the test
# cases (../test/case) call this Makefile with their user.cpp, and with BINDIR and
# USER_BUILD_DIR in their directory.
#
################################################################################

TOPDIR          = $(abspath ../../..)
SYSDEP_DIR     := $(TOPDIR)/sysdep
BUILD_DIR       = ./.libs$(POSTFIX)

include $(SYSDEP_DIR)/Makedef.$(SCALE_FE_SYS)
include $(TOPDIR)/Mkinclude

USER_SRC       = $(abspath user/user.cpp)
USER_BUILD_DIR = $(BUILD_DIR)/user_default
USER_OBJ       = $(USER_BUILD_DIR)/user.o

BINNAME  = scale-dg_cpp
INITNAME = scale-dg_cpp_init
LIBNAME  = libScaleDGCpp$(POSTFIX).a

BINS   = $(BINDIR)/$(BINNAME)$(POSTFIX) $(BINDIR)/$(INITNAME)$(POSTFIX)
LIBDG  = $(LIBDIR)/$(LIBNAME)
LIBCPP = $(LIBDIR)/libScaleFECoreCpp$(POSTFIX).a
LIBFE  = $(LIBDIR)/libScaleFECore$(POSTFIX).a

# "source" of the output files, as in scale-dg: "SCALE-DG ver. <commit>"
VERSION = $(shell git rev-parse --short HEAD 2> /dev/null)
CXXFLAGS += -DSCALE_DG_VERSION=\"$(VERSION)\"

LINK_LIBS = $(LIBDG) $(LIBCPP) $(LIBFE) $(CONTRIB_LIBS) $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(CXX_RUNTIME_LIBS)
CXXINC    = -I. -I$(SCALEFELIBDIR)/src_cpp -I$(SCALEFELIBDIR)/src_cpp/common

SUB_SRCS = \
	admin/dg_driver.cpp       \
	admin/dg_prep.cpp         \
	admin/mesh_params.cpp     \
	atmos/atmos_component.cpp \
	atmos/atmos_dyn.cpp       \
	atmos/atmos_mesh.cpp      \
	atmos/atmos_mesh_gm.cpp   \
	atmos/atmos_mesh_rm.cpp   \
	atmos/atmos_phy_bl.cpp    \
	atmos/atmos_phy_mac.cpp   \
	atmos/atmos_phy_mp.cpp    \
	atmos/atmos_phy_rd.cpp    \
	atmos/atmos_phy_sfc.cpp   \
	atmos/atmos_phy_tb.cpp    \
	atmos/atmos_vars.cpp      \
	coupler/coupler.cpp       \
	ocean/ocean_component.cpp \
	ocean/ocean_dyn.cpp       \
	ocean/ocean_mesh.cpp      \
	ocean/ocean_vars.cpp      \
	preprocess/mkinit.cpp     \
	preprocess/mktopo.cpp     \
	user/user_base.cpp
MAIN_SRCS = scale-dg.cpp scale-dg_init.cpp

SUB_OBJS  = $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(SUB_SRCS))
MAIN_OBJS = $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(MAIN_SRCS))

all: build

build: $(BINS)
	@echo "Complete making scale-dg_cpp."

$(BINDIR)/$(BINNAME)$(POSTFIX):  $(BUILD_DIR)/scale-dg.o
$(BINDIR)/$(INITNAME)$(POSTFIX): $(BUILD_DIR)/scale-dg_init.o
$(BINS): $(USER_OBJ) $(LIBDG) $(LIBCPP) $(LIBFE)
	@mkdir -p $(BINDIR)
	$(LD) $(LDFLAGS) $(LDFLAGS_CXXMAIN) -o $@ $(filter %.o,$^) $(LINK_LIBS)

$(LIBDG): $(SUB_OBJS)
	@mkdir -p $(LIBDIR)
	rm -f $@
	$(AR) $(ARFLAGS) $@ $^
	$(RANLIB) $@

# no errno from the math functions, so that GCC can call their vector variants (utility/simd_math.hpp)
$(USER_OBJ) $(BUILD_DIR)/atmos/atmos_mesh_gm.o: CXXFLAGS += $(CXXFLAGS_NOMATHERRNO)

$(USER_OBJ): $(USER_SRC)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(CXXINC) -MMD -MP -MT $@ -o $@ -c $<

$(BUILD_DIR)/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(CXXINC) -MMD -MP -MT $@ -o $@ -c $<

$(LIBCPP):
	@echo "$(LIBCPP) not found -- build and install it first:"
	@echo "  make -C $(SCALEFELIBDIR)/src_cpp build install"
	@exit 1

$(LIBFE):
	@echo "$(LIBFE) not found -- build FElib (Fortran) first:"
	@echo "  make -C $(SCALEFELIBDIR)/src"
	@exit 1

clean:
	rm -rf $(BUILD_DIR)

distclean: clean
	rm -f $(BINS) $(LIBDG)

.SUFFIXES:
.SUFFIXES: .o .cpp .d

.PHONY : all build clean distclean

-include $(patsubst %.o,%.d,$(SUB_OBJS) $(MAIN_OBJS) $(USER_OBJ))
