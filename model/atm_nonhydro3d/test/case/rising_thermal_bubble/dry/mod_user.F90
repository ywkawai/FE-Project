!-------------------------------------------------------------------------------
!> module USER
!!
!! @par Description
!!          User defined module for a test case of rising warm bubble
!!
!! @author Yuta Kawai, Team SCALE
!!
!! @par Reference
!!  - Giraldo, F. X., Restelli, M. 2008: 
!!    A study of spectral element and discontinuous Galerkin methods for the Navier–Stokes equations in nonhydrostatic mesoscale atmospheric modeling: Equation sets and test cases. 
!!    J.　Comput.　Phys., 227(8), 3849-3877.
!! - Robert, A. 1993: 
!!   Bubble convection experiments with a semi-implicit formulation of the Euler equations. 
!!   J. Atmos. Sci., 50, 1865–1873.
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module mod_user

  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_prc, only: PRC_abort  

  use mod_atmos_component, only: &
    AtmosComponent

  use scale_element_base, only: ElementBase3D
  use scale_element_hexahedral, only: HexahedralElement
  use scale_localmesh_3d, only: LocalMesh3D  
  
  use mod_user_base, only: UserBase
  use mod_experiment, only: Experiment
  
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !
  type, public, extends(UserBase) :: User
  contains
    procedure :: mkinit_ => USER_mkinit
    generic :: mkinit => mkinit_
    procedure :: setup_ => USER_setup
    generic :: setup => setup_
  end type User

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !

  !-----------------------------------------------------------------------------
contains
!OCL SERIAL
  subroutine USER_mkinit( this, atm )
    implicit none

    class(User), intent(inout) :: this
    class(AtmosComponent), intent(inout) :: atm

    type(Experiment) :: exp_manager
    !------------------------------------------

    call exp_manager%Init('rising_therm_bubble_dry')
    call exp_manager%Regist_SetInitCond( exp_SetInitCond_rising_therm_bubble )
    call this%UserBase%mkinit( atm, exp_manager )
    call exp_manager%Final()

    return
  end subroutine USER_mkinit

!OCL SERIAL
  subroutine USER_setup( this, atm )
    implicit none
    class(User), intent(inout) :: this    
    class(AtmosComponent), intent(inout) :: atm

    logical :: USER_do                   = .false. !< do user step?
    namelist / PARAM_USER / &
       USER_do

    integer :: ierr    
    !------------------------------------------


    LOG_NEWLINE
    LOG_INFO("USER_setup",*) 'Setup'

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_USER,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("USER_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("USER_setup",*) 'Not appropriate names in namelist PARAM_USER. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_USER)

    call this%UserBase%Setup( atm, USER_do )    

    return
  end subroutine USER_setup

  !------

!OCL SERIAL  
  subroutine exp_SetInitCond_rising_therm_bubble( this,                    &
    DENS_hyd, PRES_hyd, DDENS, MOMX, MOMY, MOMZ, DRHOT, tracer_field_list, &
    x, y, z, dom_xmin, dom_xmax, dom_ymin, dom_ymax, dom_zmin, dom_zmax,   &
    lcmesh, elem )
    
    use scale_const, only: &
      PI => CONST_PI,       &
      GRAV => CONST_GRAV,   &
      Rdry => CONST_Rdry,   &
      CPdry => CONST_CPdry, &
      CVdry => CONST_CVdry, &
      PRES00 => CONST_PRE00
    
    use scale_atm_dyn_dgm_hydrostatic, only: &
      hydrostatic_calc_basicstate_constPT
    
    use mod_mkinit_util, only: &
      mkinitutil_calc_cosinebell
    use mod_experiment, only: &
      TracerLocalMeshField_ptr
    
    implicit none

    class(Experiment), intent(inout) :: this
    type(LocalMesh3D), intent(in) :: lcmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(out) :: DENS_hyd(elem%Np,lcmesh%NeA)
    real(RP), intent(out) :: PRES_hyd(elem%Np,lcmesh%NeA)
    real(RP), intent(out) :: DDENS(elem%Np,lcmesh%NeA)
    real(RP), intent(out) :: MOMX(elem%Np,lcmesh%NeA)
    real(RP), intent(out) :: MOMY(elem%Np,lcmesh%NeA)    
    real(RP), intent(out) :: MOMZ(elem%Np,lcmesh%NeA)
    real(RP), intent(out) :: DRHOT(elem%Np,lcmesh%NeA)
    type(TracerLocalMeshField_ptr), intent(inout) :: tracer_field_list(:)    
    real(RP), intent(in) :: x(elem%Np,lcmesh%Ne)
    real(RP), intent(in) :: y(elem%Np,lcmesh%Ne)
    real(RP), intent(in) :: z(elem%Np,lcmesh%Ne)
    real(RP), intent(in) :: dom_xmin, dom_xmax
    real(RP), intent(in) :: dom_ymin, dom_ymax
    real(RP), intent(in) :: dom_zmin, dom_zmax
    
    real(RP) :: THETA0
    real(RP) :: DTHETA
    real(RP) :: x_c, y_c, z_c
    real(RP) :: r_x, r_y, r_z

    integer :: IntrpPolyOrder_h
    integer :: IntrpPolyOrder_v
    namelist /PARAM_EXP/ &
      THETA0, DTHETA,    &
      x_c, y_c, z_c,     &
      r_x, r_y, r_z,     &
      IntrpPolyOrder_h,  &
      IntrpPolyOrder_v

    real(RP), allocatable :: THETA_purtub(:,:)
    
    real(RP) :: RovCp
    real(RP) :: PT
    real(RP) :: DENS

    integer :: ke, p
    integer :: ierr
    !-----------------------------------------------------------------------------

    x_c = 500.0_RP; y_c = 500.0_RP; z_c = 350.0_RP
    r_x = 250.0_RP; r_y = 250.0_RP; r_z = 250.0_RP;
    THETA0    = 300.0_RP
    DTHETA    = 0.5_RP

    IntrpPolyOrder_h = elem%PolyOrder_h
    IntrpPolyOrder_v = elem%PolyOrder_v

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_EXP,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("RISING_THERMAL_BUBBL_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("RISING_THERMAL_BUBBL_setup",*) 'Not appropriate names in namelist PARAM_EXP. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_EXP)

    !---

    allocate( THETA_purtub(elem%Np,lcmesh%NeA) )
    !$acc data create( THETA_purtub )

    call mkinitutil_calc_cosinebell( &
      THETA_purtub,                          &
      DTHETA, r_x, r_y, r_z, x_c, y_c, z_c,  &
      x, y, z, lcmesh, elem,                 &
      IntrpPolyOrder_h, IntrpPolyOrder_v     )  
    
    call hydrostatic_calc_basicstate_constPT( DENS_hyd, PRES_hyd,                       &
      THETA0, PRES00, lcmesh%pos_en(:,:,1), lcmesh%pos_en(:,:,2), lcmesh%pos_en(:,:,3), &
      lcmesh, elem )
    
    !---
    RovCp = Rdry / CpDry

    !$omp parallel do private(PT, DENS)
    !$acc parallel loop gang present(DDENS, DRHOT, DENS_hyd, PRES_hyd, THETA_purtub, lcmesh, elem)
    do ke=lcmesh%NeS, lcmesh%NeE
      !$acc loop vector
      do p=1, elem%Np
        PT = THETA0 + THETA_purtub(p,ke)
        DENS = PRES_hyd(p,ke) / ( Rdry * PT * (PRES_hyd(p,ke)/PRES00)**(RovCp) )
        DDENS(p,ke) = DENS - DENS_hyd(p,ke)
        DRHOT(p,ke) = DENS * PT - DENS_hyd(p,ke)*THETA0
      end do
    end do

    !$acc end data
    return
  end subroutine exp_SetInitCond_rising_therm_bubble

end module mod_user
