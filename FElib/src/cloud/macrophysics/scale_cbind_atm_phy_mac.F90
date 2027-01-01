!-------------------------------------------------------------------------------
!> module FElib / Atmosphere / Physics / Cloud / C binding to the macrophysics
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib (FElib/src_cpp,
!!      cloud/scale_cbind_atm_phy_mac.hpp) registers the tracers of the schemes of the cloud macrophysics
!!      and sets the schemes up. The schemes themselves are ported to C++.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_atm_phy_mac
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io
  use scale_prc, only: PRC_abort

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: FElib_cbind_ATMOS_PHY_MAC_regist
  public :: FElib_cbind_ATMOS_PHY_MAC_setup

  !> Schemes. The values must match FElib::cloud::MacType (src_cpp/cloud/scale_cbind_atm_phy_mac.hpp).
  integer(c_int), parameter :: MAC_TYPEID_LSCOND = 2

contains

  !> Register the tracers of a scheme (ATMOS_HYDROMETEOR_regist), as AtmosPhyMac_setup of the model.
  !! @param iqs [out] index of QV (from 1), which the other tracers follow; 0 if water substances are
  !!            already registered
  !! @param nwaters [out] number of the tracers of the liquid water
  !! @param nices [out] number of the tracers of the ice
  subroutine FElib_cbind_ATMOS_PHY_MAC_regist( mac_typeid, iqs, nwaters, nices ) &
      bind(C, name="felib_cbind_atmos_phy_mac_regist")
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_dry, &
      ATMOS_HYDROMETEOR_regist
    use scale_atm_phy_mac_lscond, only: &
      ATMOS_PHY_MAC_lscond_nwaters,             &
      ATMOS_PHY_MAC_lscond_nices,               &
      ATMOS_PHY_MAC_lscond_tracer_names,        &
      ATMOS_PHY_MAC_lscond_tracer_descriptions, &
      ATMOS_PHY_MAC_lscond_tracer_units
    implicit none
    integer(c_int), value :: mac_typeid
    integer(c_int), intent(out) :: iqs, nwaters, nices

    integer :: iq
    !--------------------------------------------------
    iqs = 0_c_int; nwaters = 0_c_int; nices = 0_c_int
    if ( .not. ATMOS_HYDROMETEOR_dry ) return

    select case( mac_typeid )
    case( MAC_TYPEID_LSCOND )
      nwaters = ATMOS_PHY_MAC_lscond_nwaters
      nices   = ATMOS_PHY_MAC_lscond_nices
      call ATMOS_HYDROMETEOR_regist( &
        ATMOS_PHY_MAC_lscond_nwaters,                & ! (in)
        ATMOS_PHY_MAC_lscond_nices,                  & ! (in)
        ATMOS_PHY_MAC_lscond_tracer_names(:),        & ! (in)
        ATMOS_PHY_MAC_lscond_tracer_descriptions(:), & ! (in)
        ATMOS_PHY_MAC_lscond_tracer_units(:),        & ! (in)
        iq                                           ) ! (out)
    case default
      LOG_ERROR("FElib_cbind_ATMOS_PHY_MAC_regist",*) 'Unknown type of the scheme: ', mac_typeid
      call PRC_abort
    end select
    iqs = int( iq, c_int )
    return
  end subroutine FElib_cbind_ATMOS_PHY_MAC_regist

  !> Set up a scheme.
  subroutine FElib_cbind_ATMOS_PHY_MAC_setup( mac_typeid ) &
      bind(C, name="felib_cbind_atmos_phy_mac_setup")
    use scale_atm_phy_mac_lscond, only: ATMOS_PHY_MAC_lscond_setup
    implicit none
    integer(c_int), value :: mac_typeid
    !--------------------------------------------------
    select case( mac_typeid )
    case( MAC_TYPEID_LSCOND )
      call ATMOS_PHY_MAC_lscond_setup
    case default
      LOG_ERROR("FElib_cbind_ATMOS_PHY_MAC_setup",*) 'Unknown type of the scheme: ', mac_typeid
      call PRC_abort
    end select
    return
  end subroutine FElib_cbind_ATMOS_PHY_MAC_setup

end module scale_cbind_atm_phy_mac
