!-------------------------------------------------------------------------------
!> module FElib / Atmosphere / Physics / Cloud / C binding to the microphysics of the SCALE library
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib (FElib/src_cpp,
!!      cloud/scale_cbind_atm_phy_mp.hpp) uses the schemes of the cloud microphysics of the
!!      SCALE library: the registration of the tracers, the setup, the adjustment and
!!      the terminal velocities.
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
  public :: FElib_cbind_ATMOS_PHY_MP_terminal_velocity
  public :: FElib_cbind_ATMOS_PHY_MP_KESSLER_terminal_velocity

  !> Schemes. The values must match FElib::cloud::MpType (src_cpp/cloud/scale_cbind_atm_phy_mp.hpp).
  integer(c_int), parameter :: MP_TYPEID_KESSLER  = 1
  integer(c_int), parameter :: MP_TYPEID_TOMITA08 = 2
  integer(c_int), parameter :: MP_TYPEID_LSCOND   = 4 !< only the registration and the setup

  logical :: tomita08_ready = .false. !< Is TOMITA08 set up?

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
    use scale_atmos_phy_mp_tomita08, only: &
      ATMOS_PHY_MP_TOMITA08_nwaters,             &
      ATMOS_PHY_MP_TOMITA08_nices,               &
      ATMOS_PHY_MP_TOMITA08_tracer_names,        &
      ATMOS_PHY_MP_TOMITA08_tracer_descriptions, &
      ATMOS_PHY_MP_TOMITA08_tracer_units
    use scale_atm_phy_mp_lscond, only: &
      ATMOS_PHY_MP_lscond_nwaters,             &
      ATMOS_PHY_MP_lscond_nices,               &
      ATMOS_PHY_MP_lscond_tracer_names,        &
      ATMOS_PHY_MP_lscond_tracer_descriptions, &
      ATMOS_PHY_MP_lscond_tracer_units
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
    case( MP_TYPEID_TOMITA08 )
      nwaters = ATMOS_PHY_MP_TOMITA08_nwaters
      nices   = ATMOS_PHY_MP_TOMITA08_nices
      call ATMOS_HYDROMETEOR_regist( &
        ATMOS_PHY_MP_TOMITA08_nwaters,                & ! (in)
        ATMOS_PHY_MP_TOMITA08_nices,                  & ! (in)
        ATMOS_PHY_MP_TOMITA08_tracer_names(:),        & ! (in)
        ATMOS_PHY_MP_TOMITA08_tracer_descriptions(:), & ! (in)
        ATMOS_PHY_MP_TOMITA08_tracer_units(:),        & ! (in)
        iq                                            ) ! (out)
    case( MP_TYPEID_LSCOND )
      nwaters = ATMOS_PHY_MP_lscond_nwaters
      nices   = ATMOS_PHY_MP_lscond_nices
      call ATMOS_HYDROMETEOR_regist( &
        ATMOS_PHY_MP_lscond_nwaters,                & ! (in)
        ATMOS_PHY_MP_lscond_nices,                  & ! (in)
        ATMOS_PHY_MP_lscond_tracer_names(:),        & ! (in)
        ATMOS_PHY_MP_lscond_tracer_descriptions(:), & ! (in)
        ATMOS_PHY_MP_lscond_tracer_units(:),        & ! (in)
        iq                                          ) ! (out)
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_regist', mp_typeid )
    end select
    iqs = int( iq, c_int )
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_regist

  !> Set up a scheme. If TOMITA08 is already set up, it is set up again for the new sizes.
  !! @param KA, IA, JA [in] the sizes of the arrays of the adjustment (the maximum if they vary)
  subroutine FElib_cbind_ATMOS_PHY_MP_setup( mp_typeid, KA, IA, JA ) &
      bind(C, name="felib_cbind_atmos_phy_mp_setup")
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_KESSLER_setup
    use scale_atmos_phy_mp_tomita08, only: &
      ATMOS_PHY_MP_TOMITA08_setup, &
      ATMOS_PHY_MP_TOMITA08_finalize
    use scale_atm_phy_mp_lscond, only: ATMOS_PHY_MP_lscond_setup
    implicit none
    integer(c_int), value :: mp_typeid
    integer(c_int), value :: KA, IA, JA

    integer :: KA_, IA_, JA_
    !--------------------------------------------------
    if ( RP /= c_double ) then
      LOG_ERROR("FElib_cbind_ATMOS_PHY_MP_setup",*) 'The C++ version needs RP = DP. Check!'
      call PRC_abort
    end if

    select case( mp_typeid )
    case( MP_TYPEID_KESSLER )
      call ATMOS_PHY_MP_KESSLER_setup
    case( MP_TYPEID_TOMITA08 )
      KA_ = KA; IA_ = IA; JA_ = JA
      if ( tomita08_ready ) call ATMOS_PHY_MP_TOMITA08_finalize
      call ATMOS_PHY_MP_TOMITA08_setup( KA_, 1, KA_, IA_, 1, IA_, JA_, 1, JA_ )
      tomita08_ready = .true.
    case( MP_TYPEID_LSCOND )
      call ATMOS_PHY_MP_lscond_setup
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_setup', mp_typeid )
    end select
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_setup

  !> Change the state by the phase changes during dt (ATMOS_PHY_MP_*_adjustment).
  !! The first index of the arrays is the vertical one for the schemes with processes between the
  !! levels; for the others (KESSLER, TOMITA08), the nodes can be in any order.
  !! @param CCN [in] number concentration of the CCN [/m3]; not used by KESSLER
  !! @param QTRC [inout] mass ratios of the tracers of the scheme, from QV
  !! @param RHOE_t [out] tendency of the internal energy [J/m3/s]
  !! @param EVAPORATE [out] number concentration of evaporated cloud [/m3/s]
  subroutine FElib_cbind_ATMOS_PHY_MP_adjustment( mp_typeid, KA, IA, JA, QA_MP, &
      DENS, PRES, CCN, dt, TEMP, QTRC, CPtot, CVtot, RHOE_t, EVAPORATE )          &
      bind(C, name="felib_cbind_atmos_phy_mp_adjustment")
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_KESSLER_adjustment
    use scale_atmos_phy_mp_tomita08, only: ATMOS_PHY_MP_TOMITA08_adjustment
    implicit none
    integer(c_int), value :: mp_typeid
    integer(c_int), value :: KA, IA, JA, QA_MP
    real(RP), intent(in) :: DENS(KA,IA,JA)
    real(RP), intent(in) :: PRES(KA,IA,JA)
    real(RP), intent(in) :: CCN(KA,IA,JA)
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
    case( MP_TYPEID_TOMITA08 )
      call ATMOS_PHY_MP_TOMITA08_adjustment( &
        KA_, 1, KA_, IA_, 1, IA_, JA_, 1, JA_, & ! (in)
        DENS, PRES, CCN, dt_,                  & ! (in)
        TEMP, QTRC, CPtot, CVtot,              & ! (inout)
        RHOE_t, EVAPORATE                      ) ! (out)
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_adjustment', mp_typeid )
    end select
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_adjustment

  !> Calculate the terminal velocities of the hydrometeors (negative downward).
  !! For KESSLER, see FElib_cbind_ATMOS_PHY_MP_KESSLER_terminal_velocity.
  !! @param RHOQ [in] densities of the hydrometeors [kg/m3]
  subroutine FElib_cbind_ATMOS_PHY_MP_terminal_velocity( mp_typeid, KA, IA, QHA_MP, &
      DENS, TEMP, RHOQ, vterm )                                                     &
      bind(C, name="felib_cbind_atmos_phy_mp_terminal_velocity")
#ifdef _OPENACC
    use scale_atmos_phy_mp_tomita08, only: ATMOS_PHY_MP_TOMITA08_terminal_velocity_3D
#else
    use scale_atmos_phy_mp_tomita08, only: ATMOS_PHY_MP_TOMITA08_terminal_velocity
#endif
    implicit none
    integer(c_int), value :: mp_typeid
    integer(c_int), value :: KA, IA, QHA_MP
    real(RP), intent(in) :: DENS(KA,IA)
    real(RP), intent(in) :: TEMP(KA,IA)
    real(RP), intent(in) :: RHOQ(KA,QHA_MP,IA)
    real(RP), intent(inout) :: vterm(KA,QHA_MP,IA)

    integer :: KA_, IA_
#ifndef _OPENACC
    integer :: i
#endif
    !--------------------------------------------------
    KA_ = KA; IA_ = IA

    select case( mp_typeid )
    case( MP_TYPEID_TOMITA08 )
#ifdef _OPENACC
      call ATMOS_PHY_MP_TOMITA08_terminal_velocity_3D( &
        KA_, 1, KA_, IA_, 1, IA_, 1, 1, 1, & ! (in)
        DENS, TEMP, RHOQ,                  & ! (in)
        vterm                              ) ! (inout)
      !$acc wait
#else
      !$omp parallel do
      do i=1, IA_
        call ATMOS_PHY_MP_TOMITA08_terminal_velocity( &
          KA_, 1, KA_,                       & ! (in)
          DENS(:,i), TEMP(:,i), RHOQ(:,:,i), & ! (in)
          vterm(:,:,i)                       ) ! (inout)
      end do
#endif
    case default
      call unknown_type( 'FElib_cbind_ATMOS_PHY_MP_terminal_velocity', mp_typeid )
    end select
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_terminal_velocity

  !> Calculate the terminal velocities of the hydrometeors of KESSLER (negative downward) in the columns
  !! of a local mesh. The formula depends on the density of the reference state at the bottom of the column.
  !! @param Nh [in] number of the nodes of an element in a horizontal plane
  !! @param Nv [in] number of the nodes of an element in the vertical direction
  !! @param DENS_ref [in] density of the reference state [kg/m3]
  !! @param RHOQC, RHOQR [in] densities of the cloud water and the rain [kg/m3]
  subroutine FElib_cbind_ATMOS_PHY_MP_KESSLER_terminal_velocity( Nh, Nv, Ne2D, NeZ, &
      DENS, DENS_ref, RHOQC, RHOQR, vterm_QC, vterm_QR )                            &
      bind(C, name="felib_cbind_atmos_phy_mp_kessler_terminal_velocity")
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_KESSLER_terminal_velocity
    implicit none
    integer(c_int), value :: Nh, Nv, Ne2D, NeZ
    real(RP), intent(in) :: DENS(Nh,Nv,Ne2D,NeZ)
    real(RP), intent(in) :: DENS_ref(Nh,Nv,Ne2D,NeZ)
    real(RP), intent(in) :: RHOQC(Nh,Nv,Ne2D,NeZ)
    real(RP), intent(in) :: RHOQR(Nh,Nv,Ne2D,NeZ)
    real(RP), intent(inout) :: vterm_QC(Nh,Nv,Ne2D,NeZ)
    real(RP), intent(inout) :: vterm_QR(Nh,Nv,Ne2D,NeZ)

    real(RP) :: DENS_z(Nv*NeZ), DENS_ref_z(Nv*NeZ)
    real(RP) :: RHOQ_z(Nv*NeZ,2), vterm_z(Nv*NeZ,2)
    integer :: KA_
    integer :: h, ke2D, k, v, ke_z
    !--------------------------------------------------
    KA_ = Nv * NeZ

    !$omp parallel do collapse(2) private( h, ke2D, k, v, ke_z, DENS_z, DENS_ref_z, RHOQ_z, vterm_z )
    !$acc parallel loop gang collapse(2) default(present) private( DENS_z, DENS_ref_z, RHOQ_z, vterm_z )
    do ke2D=1, Ne2D
    do h=1, Nh
      !$acc loop vector private( v, ke_z )
      do k=1, KA_
        ke_z = (k-1) / Nv + 1
        v = k - (ke_z-1) * Nv
        DENS_z    (k)   = DENS    (h,v,ke2D,ke_z)
        DENS_ref_z(k)   = DENS_ref(h,v,ke2D,ke_z)
        RHOQ_z    (k,1) = RHOQC   (h,v,ke2D,ke_z)
        RHOQ_z    (k,2) = RHOQR   (h,v,ke2D,ke_z)
      end do
      call ATMOS_PHY_MP_KESSLER_terminal_velocity( &
        KA_, 1, KA_,                & ! (in)
        DENS_z, RHOQ_z, DENS_ref_z, & ! (in)
        vterm_z                     ) ! (out)
      !$acc loop vector private( v, ke_z )
      do k=1, KA_
        ke_z = (k-1) / Nv + 1
        v = k - (ke_z-1) * Nv
        vterm_QC(h,v,ke2D,ke_z) = vterm_z(k,1)
        vterm_QR(h,v,ke2D,ke_z) = vterm_z(k,2)
      end do
    end do
    end do
    return
  end subroutine FElib_cbind_ATMOS_PHY_MP_KESSLER_terminal_velocity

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
