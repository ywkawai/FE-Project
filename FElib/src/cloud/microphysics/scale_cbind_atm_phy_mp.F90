!-------------------------------------------------------------------------------
!> module FElib / Atmosphere / Physics / Cloud / C binding to the microphysics of the SCALE library
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib (FElib/src_cpp,
!!      cloud/scale_cbind_atm_phy_mp.hpp) uses the schemes of the cloud microphysics of the
!!      SCALE library: the registration of the tracers, the setup and the adjustment.
!!
!!      The arrays are passed as they are. With OpenACC, the host addresses of arrays which are
!!      present on the device are given; the data clauses of the schemes then find them there, and
!!      nothing is copied between the host and the device.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_atm_phy_mp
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
  public :: FElib_cbind_ATMOS_PHY_MP_regist
  public :: FElib_cbind_ATMOS_PHY_MP_setup
  public :: FElib_cbind_ATMOS_PHY_MP_adjustment

  !> Schemes. The values must match FElib::cloud::MpType (src_cpp/cloud/scale_cbind_atm_phy_mp.hpp).
  integer(c_int), parameter :: MP_TYPEID_KESSLER = 1

contains

  !> Register the tracers of a scheme (ATMOS_HYDROMETEOR_regist), as AtmosPhyMp_setup of the model.
  !! @param iqs [out] index of QV (from 1), which the other tracers follow; 0 if water substances are
  !!            already registered
  !! @param nwaters [out] number of the tracers of the liquid water
  !! @param nices [out] number of the tracers of the ice
  subroutine FElib_cbind_ATMOS_PHY_MP_regist( mp_typeid, iqs, nwaters, nices ) &
      bind(C, name="felib_cbind_atmos_phy_mp_regist")
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_dry, &
      ATMOS_HYDROMETEOR_regist
    use scale_atmos_phy_mp_kessler, only: &
      ATMOS_PHY_MP_KESSLER_nwaters,             &
      ATMOS_PHY_MP_KESSLER_nices,               &
      ATMOS_PHY_MP_KESSLER_tracer_names,        &
      ATMOS_PHY_MP_KESSLER_tracer_descriptions, &
      ATMOS_PHY_MP_KESSLER_tracer_units
    implicit none
    integer(c_int), value :: mp_typeid
    integer(c_int), intent(out) :: iqs, nwaters, nices

    integer :: iq
    !--------------------------------------------------
    iqs = 0_c_int; nwaters = 0_c_int; nices = 0_c_int
    if ( .not. ATMOS_HYDROMETEOR_dry ) return

    select case( mp_typeid )
    case( MP_TYPEID_KESSLER )
      nwaters = ATMOS_PHY_MP_KESSLER_nwaters
      nices   = ATMOS_PHY_MP_KESSLER_nices
      call ATMOS_HYDROMETEOR_regist( &
        ATMOS_PHY_MP_KESSLER_nwaters,                & ! (in)
        ATMOS_PHY_MP_KESSLER_nices,                  & ! (in)
        ATMOS_PHY_MP_KESSLER_tracer_names(:),        & ! (in)
        ATMOS_PHY_MP_KESSLER_tracer_descriptions(:), & ! (in)
        ATMOS_PHY_MP_KESSLER_tracer_units(:),        & ! (in)
        iq                                           ) ! (out)
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_regist', mp_typeid )
    end select
    iqs = int( iq, c_int )
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_regist

  !> Set up a scheme.
  subroutine FElib_cbind_ATMOS_PHY_MP_setup( mp_typeid ) &
      bind(C, name="felib_cbind_atmos_phy_mp_setup")
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_KESSLER_setup
    implicit none
    integer(c_int), value :: mp_typeid
    !--------------------------------------------------
    if ( RP /= c_double ) then
      LOG_ERROR("FElib_cbind_ATMOS_PHY_MP_setup",*) 'The C++ version needs RP = DP. Check!'
      call PRC_abort
    end if

    select case( mp_typeid )
    case( MP_TYPEID_KESSLER )
      call ATMOS_PHY_MP_KESSLER_setup
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_setup', mp_typeid )
    end select
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_setup

  !> Change the state by the phase changes during dt (ATMOS_PHY_MP_*_adjustment).
  !! The first index of the arrays is the vertical one for the schemes with processes between the
  !! levels; for the others (KESSLER), the nodes can be in any order.
  !! @param QTRC [inout] mass ratios of the tracers of the scheme, from QV
  !! @param RHOE_t [out] tendency of the internal energy [J/m3/s]
  !! @param EVAPORATE [out] number concentration of evaporated cloud [/m3/s]
  subroutine FElib_cbind_ATMOS_PHY_MP_adjustment( mp_typeid, KA, IA, JA, QA_MP, &
      DENS, PRES, dt, TEMP, QTRC, CPtot, CVtot, RHOE_t, EVAPORATE )               &
      bind(C, name="felib_cbind_atmos_phy_mp_adjustment")
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_KESSLER_adjustment
    implicit none
    integer(c_int), value :: mp_typeid
    integer(c_int), value :: KA, IA, JA, QA_MP
    real(RP), intent(in) :: DENS(KA,IA,JA)
    real(RP), intent(in) :: PRES(KA,IA,JA)
    real(c_double), value :: dt
    real(RP), intent(inout) :: TEMP(KA,IA,JA)
    real(RP), intent(inout) :: QTRC(KA,IA,JA,QA_MP)
    real(RP), intent(inout) :: CPtot(KA,IA,JA)
    real(RP), intent(inout) :: CVtot(KA,IA,JA)
    real(RP), intent(out) :: RHOE_t(KA,IA,JA)
    real(RP), intent(out) :: EVAPORATE(KA,IA,JA)

    integer :: KA_, IA_, JA_
    real(DP) :: dt_
    !--------------------------------------------------
    KA_ = KA; IA_ = IA; JA_ = JA
    dt_ = dt

    select case( mp_typeid )
    case( MP_TYPEID_KESSLER )
      call ATMOS_PHY_MP_KESSLER_adjustment( &
        KA_, 1, KA_, IA_, 1, IA_, JA_, 1, JA_, & ! (in)
        DENS, PRES, dt_,                       & ! (in)
        TEMP, QTRC, CPtot, CVtot,              & ! (inout)
        RHOE_t, EVAPORATE                      ) ! (out)
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_adjustment', mp_typeid )
    end select
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_adjustment

  !- private ------------------------------------------------

  subroutine unknown_type( routine_name, mp_typeid )
    implicit none
    character(len=*), intent(in) :: routine_name
    integer(c_int), intent(in) :: mp_typeid
    !--------------------------------------------------
    LOG_ERROR(routine_name,*) 'Unknown type of the microphysics: ', mp_typeid
    call PRC_abort
    return
  end subroutine unknown_type

end module scale_cbind_atm_phy_mp
