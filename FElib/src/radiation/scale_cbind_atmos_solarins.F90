!-------------------------------------------------------------------------------
!> module FElib / Atmosphere / Physics radiation / C binding to the solar insolation of the SCALE library
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib (FElib/src_cpp,
!!      radiation/scale_cbind_atmos_solarins.hpp) uses the orbital parameters of scale_atmos_solarins.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_atmos_solarins
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_c_binding
  use scale_precision

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: FElib_cbind_ATMOS_SOLARINS_setup
  public :: FElib_cbind_ATMOS_SOLARINS_ecliptic_longitude

contains

  !> ATMOS_SOLARINS_setup (reads PARAM_ATMOS_SOLARINS). CALENDAR_setup must have been called.
  !! @param solar_constant [out] ATMOS_SOLARINS_constant [W/m2]
  subroutine FElib_cbind_ATMOS_SOLARINS_setup( basepoint_lon, basepoint_lat, iyear, solar_constant ) &
      bind(C, name="felib_cbind_atmos_solarins_setup")
    use scale_atmos_solarins, only: &
      ATMOS_SOLARINS_setup,         &
      ATMOS_SOLARINS_constant
    implicit none
    real(c_double), value :: basepoint_lon, basepoint_lat !< [rad]
    integer(c_int), value :: iyear                        !< reference year of the orbital parameters
    real(c_double), intent(out) :: solar_constant
    !--------------------------------------------------
    call ATMOS_SOLARINS_setup( real(basepoint_lon, RP), real(basepoint_lat, RP), int(iyear) )
    solar_constant = real(ATMOS_SOLARINS_constant, c_double)
    return
  end subroutine FElib_cbind_ATMOS_SOLARINS_setup

  !> ATMOS_SOLARINS_ecliptic_longitude without the hour angle.
  subroutine FElib_cbind_ATMOS_SOLARINS_ecliptic_longitude( Re_factor, sinDEC, cosDEC, date, offset_year ) &
      bind(C, name="felib_cbind_atmos_solarins_ecliptic_longitude")
    use scale_atmos_solarins, only: &
      ATMOS_SOLARINS_ecliptic_longitude
    implicit none
    real(c_double), intent(out) :: Re_factor, sinDEC, cosDEC
    integer(c_int), intent(in) :: date(6)      !< year, month, day, hour, minute, second
    integer(c_int), value :: offset_year

    real(RP) :: re_, sin_, cos_, hourangle
    integer :: date_(6)
    !--------------------------------------------------
    date_(:) = date(:)
    call ATMOS_SOLARINS_ecliptic_longitude( re_, sin_, cos_, hourangle, & ! (out)
      date_, int(offset_year)                                           ) ! (in)
    Re_factor = real(re_, c_double)
    sinDEC = real(sin_, c_double)
    cosDEC = real(cos_, c_double)
    return
  end subroutine FElib_cbind_ATMOS_SOLARINS_ecliptic_longitude

end module scale_cbind_atmos_solarins
