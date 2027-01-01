/*
 * @par Description
 * Physical and numerical constants of the SCALE library (scalelib's
 * scale_const) for the C++ version of FElib.
 *
 * Const() returns the current table. It starts with the values that
 * CONST_setup gives without the namelist PARAM_CONST (double precision), so
 * C++ code and its unit tests work without the SCALE library. When the C++
 * code runs together with the SCALE library, ConstSyncFromFortran()
 * (common/scale_cbind_scalelib.hpp) replaces the table with the values set
 * up on the Fortran side, including those changed by PARAM_CONST (e.g.
 * CONST_GRAV, CONST_SmallPlanetFactor).
 *
 * ConstTable is trivially copyable: copy it (or the needed members) into a
 * kernel lambda by value, e.g. `const auto c = Const(); ... [=] { ... c.GRAV ... }`.
 * No device-side global (Fortran's `!$acc declare create(CONST_EPS)`) is needed.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <type_traits>

namespace FElib {
namespace common {

//! Values of scale_const. Member names follow CONST_<name> of scale_const.F90.
//! The layout must match the bind(C) type FElib_ConstTable in
//! FElib/src/common/scale_cbind_scalelib.F90 (all members are double, in the same order).
struct ConstTable {
    double PI, D2R, R2D;
    double EPS, EPS1, HUGE_;           //!< HUGE_ is CONST_HUGE (HUGE is a macro of glibc <math.h>)
    double UNDEF, UNDEF8;
    double RADIUS, OHM, GRAV;          //!< [m], [1/s], [m/s2]
    double STB, KARMAN, R;
    double Mdry, Rdry, CPdry, CVdry, LAPS, LAPSdry;
    double Mvap, Rvap, CPvap, CVvap, CL, CI;
    double EPSvap, EPSTvap;
    double EMELT, TMELT;
    double LHV0, LHV00, LHS0, LHS00, LHF0, LHF00;
    double PSAT0, DWATR, DICE;
    double SOUND;
    double Pstd, PRE00, Tstd, TEM00, PPM;
};
static_assert(std::is_trivially_copyable_v<ConstTable> && std::is_standard_layout_v<ConstTable>,
              "ConstTable must be a plain struct (shared with Fortran via bind(C))");
static_assert(sizeof(ConstTable) == 45 * sizeof(double), "ConstTable: unexpected padding");

//! The values of CONST_setup without PARAM_CONST, with RP = double
//! (scalelib/src/common/scale_const.F90).
//! The values set directly (EPS, HUGE_, UNDEF, GRAV, ...) are exact. The
//! derived ones (CVdry, LHF00, SOUND, ...) use the same expressions as
//! CONST_setup, but may differ from the Fortran values in the last bits when
//! the compiler contracts them into FMAs (e.g. nvc++/nvfortran -fast); after
//! ConstSyncFromFortran(), Const() holds the Fortran values themselves.
ConstTable DefaultConstTable();

//! The current constants (DefaultConstTable() until ConstSyncFromFortran() is called).
const ConstTable& Const();

namespace const_detail {
//! Replace the current table (used by ConstSyncFromFortran()).
void Set(const ConstTable& table);
}  // namespace const_detail

}  // namespace common
}  // namespace FElib
