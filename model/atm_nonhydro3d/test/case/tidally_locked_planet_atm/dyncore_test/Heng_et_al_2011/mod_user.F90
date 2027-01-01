!-------------------------------------------------------------------------------
!> module USER
!!
!! @par Description
!!          User defined module for a benchmark test of dynamical core for tidally locked Earth atmosphere proposed by Heng et al. (2011).
!!          
!!
!! @author Yuta Kawai, Team SCALE
!!
!! @par Reference
!!  - Heng, K., Menou, K., and Phillipps, P. J., 2011:
!!    Atmospheric circulation of tidally locked exoplanets: a suite of benchmark tests for dynamical solvers. 
!!    Mon. Not. R. Astron. Soc.,  413(4), 2380-2402.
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
  use scale_const, only: &
    Rdry => CONST_Rdry,    &
    CPdry => CONST_CPdry,  & 
    CVdry => CONST_CVdry,  &      
    PRES00 => CONST_PRE00, &
    Grav => CONST_GRAV,    &
    PI => CONST_PI
  
  use mod_atmos_component, only: &
    AtmosComponent

  use scale_element_base, only: ElementBase3D
  use scale_element_line, only: LineElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmesh_3d, only: LocalMesh3D  
  use scale_meshfield_base, only: MeshField3D

  use mod_user_base, only: UserBase
  use mod_experiment, only: Experiment

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  type, public, extends(UserBase) :: User
  contains
    procedure :: mkinit_ => USER_mkinit
    generic :: mkinit => mkinit_
    procedure :: setup_ => USER_setup
    generic :: setup => setup_
    procedure :: update => USER_update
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

  real(RP), private, parameter :: kf          = 1.0_RP / ( 86400.0_RP * 1.0_RP  )
  real(RP), private, parameter :: ka          = 1.0_RP / ( 86400.0_RP * 40.0_RP )
  real(RP), private, parameter :: ks          = 1.0_RP / ( 86400.0_RP * 4.0_RP  )
  real(RP), private, parameter :: TEMP_strato = 200.0_RP
  real(RP), private, parameter :: SFCTEMP_eq  = 315.0_RP
  real(RP), private, parameter :: DelT_y      = 60.0_RP
  real(RP), private, parameter :: DelPT_z     = 10.0_RP
  real(RP), private, parameter :: sigb        = 0.7_RP

  !-----------------------------------------------------------------------------

contains

!OCL SERIAL
  subroutine USER_mkinit ( this, atm )
    implicit none
    class(User), intent(inout) :: this
    class(AtmosComponent), intent(inout) :: atm

    type(Experiment) :: exp_manager
    !------------------------------------------

    call exp_manager%Init('TidallyLockedEarth')
    call exp_manager%Regist_SetInitCond( exp_SetInitCond_Heng2011_TidallyLockedEarth )
    call this%UserBase%mkinit( atm, exp_manager )
    call exp_manager%Final()

    return
  end subroutine USER_mkinit

!OCL SERIAL  
  subroutine USER_setup( this, atm )
    implicit none
    class(User), intent(inout) :: this    
    class(AtmosComponent), intent(inout) :: atm

    logical :: USER_do        = .false. !< do user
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

!OCL SERIAL
  subroutine USER_update( this, atm )
    use scale_localmeshfield_base, only: LocalMeshFieldBase

    use scale_file_history_meshfield, only: &
      FILE_HISTORY_meshfield_in
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      MOMX_p  => PHYTEND_MOMX_ID, &
      MOMY_p  => PHYTEND_MOMY_ID, &
      MOMZ_p  => PHYTEND_MOMZ_ID, &
      RHOH_p  => PHYTEND_RHOH_ID

    use mod_atmos_vars, only: &
      AtmosVars_GetLocalMeshPrgVars,    &
      AtmosVars_GetLocalMeshPhyAuxVars

    implicit none
    class(User), intent(inout) :: this 
    class(AtmosComponent), intent(inout) :: atm

    class(LocalMesh3D), pointer :: lcmesh
    class(LocalMeshFieldBase), pointer :: DDENS, MOMX, MOMY, MOMZ, DRHOT
    class(LocalMeshFieldBase), pointer :: DENS_hyd, PRES_hyd
    class(LocalMeshFieldBase), pointer :: PRES, PT
    class(LocalMeshFieldBase), pointer :: Rtot, CVtot, CPtot

    integer :: n
    real(DP) :: dt
    !----------------------------------------------------------

    if ( .not. this%USER_do ) return

    dt = atm%time_manager%dtsec

    do n=1, atm%mesh%ptr_mesh%LOCAL_MESH_NUM
      call AtmosVars_GetLocalMeshPrgVars( n, atm%mesh%ptr_mesh,  &
        atm%vars%PROGVARS_manager, atm%vars%AUXVARS_manager,     &
        DDENS, MOMX, MOMY, MOMZ, DRHOT,                          &
        DENS_hyd, PRES_hyd, Rtot, CVtot, CPtot, lcmesh           )      

      call AtmosVars_GetLocalMeshPhyAuxVars( n, atm%mesh%ptr_mesh, &
        atm%vars%AUXVARS_manager, PRES, PT                         )
      
      call apply_forcing( MOMX%val, MOMY%val, DRHOT%val,                        & ! (inout)
        DDENS%val, DENS_hyd%val, PRES%val, PT%val, lcmesh%lon2D, lcmesh%lat2D, & ! (in)
        dt, lcmesh, lcmesh%refElem3D                                            ) ! (in)
    end do

    return
  end subroutine USER_update

  !> Update the momentum with the Rayleigh damping and DRHOT with the Newtonian cooling implicitly
!OCL SERIAL
  subroutine apply_forcing( MOMX, MOMY, DRHOT, & ! (inout)
    DDENS, DENS_hyd, PRES, PT, lon2D, lat2D,   & ! (in)
    dt, lcmesh, elem                           ) ! (in)
    implicit none
    type(LocalMesh3D), intent(in) :: lcmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(inout) :: MOMX(elem%Np,lcmesh%NeA)
    real(RP), intent(inout) :: MOMY(elem%Np,lcmesh%NeA)
    real(RP), intent(inout) :: DRHOT(elem%Np,lcmesh%NeA)
    real(RP), intent(in) :: DDENS(elem%Np,lcmesh%NeA)
    real(RP), intent(in) :: DENS_hyd(elem%Np,lcmesh%NeA)
    real(RP), intent(in) :: PRES(elem%Np,lcmesh%NeA)
    real(RP), intent(in) :: PT(elem%Np,lcmesh%NeA)
    real(RP), intent(in) :: lon2D(elem%Nnode_h1D**2,lcmesh%Ne2D)
    real(RP), intent(in) :: lat2D(elem%Nnode_h1D**2,lcmesh%Ne2D)
    real(DP), intent(in) :: dt

    integer :: ke, ke2D, p, ph
    real(RP) :: DENS, T, Teq, sig, lon, lat
    real(RP) :: rtauT, rtauV
    real(RP) :: gamm
    !----------------------------------------------------------

    gamm = CpDry / CvDry

    !$omp parallel do private(ke2D, ph, DENS, T, Teq, sig, lon, lat, rtauT, rtauV)
    !$acc parallel loop gang present(MOMX, MOMY, DRHOT, DDENS, DENS_hyd, PRES, PT, lcmesh, elem) copyin(lon2D, lat2D)
    do ke=lcmesh%NeS, lcmesh%NeE
      ke2D = lcmesh%EMap3Dto2D(ke)
      !$acc loop vector
      do p=1, elem%Np
        ph = elem%IndexH2Dto3D(p)
        sig = PRES(p,ke) / PRES(elem%Hslice(ph,1),ke2D)
        lon = lon2D(ph,ke2D)
        lat = lat2D(ph,ke2D)

        rtauT = ka + (ks - ka) * max( 0.0_RP, (sig - sigb)/(1.0_RP - sigb) ) * cos(lat)**4
        rtauV = kf * max( 0.0_RP, (sig - sigb)/(1.0_RP - sigb) )

        Teq = max( TEMP_strato, &
          ( SFCTEMP_eq + DelT_y * cos(PI - lon) * cos(lat) - DelPT_z * log(PRES(p,ke)/PRES00) * cos(lat)**2 ) &
          * (PRES(p,ke)/PRES00)**(Rdry/CPDry) )

        DENS = DENS_hyd(p,ke) + DDENS(p,ke)
        T = PRES(p,ke) / ( Rdry * DENS )

        MOMX(p,ke) = MOMX(p,ke) / ( 1.0_RP + dt * rtauV )
        MOMY(p,ke) = MOMY(p,ke) / ( 1.0_RP + dt * rtauV )

        !-- For the case where diabatic heating is calculated by Q = dens * CVtot * ( Teq - T ) / tauT  <- ( Ullrich and Jablonowski (2012, JCP) )
        !  D(DRHOT)/Dt = 1/(CPtot * EXNER) * Q
        !           = dens / (GamTot * EXNER ) * ( Teq - T ) / tauT
        !           = dens PT / GamTot * ( Teq/T - 1 ) / tauT
        ! Then,
        ! DRHOT(p,ke) = DRHOT(p,ke) &
        !                 - dt * rtauT / gamm * ( 1.0_RP - Teq / T ) * DENS * PT(p,ke)     &
        !                 / ( 1.0_RP + dt * rtauT / gamm * ( 1.0_RP + (gamm - 1.0_RP) * Teq / T ) )

        !- For the case where diabatic heating is calculated by Q = dens * CPtot * ( Teq - T ) / tauT
        !  It is based on the forcing form in Held-Suarez test in which the temperature evolution equation is assumed to be dT/dt = R/Cp * T/p * dp/dt + (Teq - T) / tauT
        !  D(DRHOT)/Dt = 1/(CPtot * EXNER) * Q
        !           = dens / EXNER * ( Teq - T ) / tauT
        !           = dens PT * ( Teq/T - 1 ) / tauT
        DRHOT(p,ke) = DRHOT(p,ke) &
                    - dt * rtauT * ( 1.0_RP - Teq / T ) * DENS * PT(p,ke)     &
                    / ( 1.0_RP + dt * rtauT * ( 1.0_RP + (gamm - 1.0_RP) * Teq / T ) )
      end do
    end do

    return
  end subroutine apply_forcing

  !------

!OCL SERIAL
  subroutine exp_SetInitCond_Heng2011_TidallyLockedEarth( this,                            &
    DENS_hyd, PRES_hyd, DDENS, MOMX, MOMY, MOMZ, DRHOT, tracer_field_list, &
    x, y, z, dom_xmin, dom_xmax, dom_ymin, dom_ymax, dom_zmin, dom_zmax,   &
    lcmesh, elem )
    
    use mod_experiment, only: &
      TracerLocalMeshField_ptr

    use scale_const, only: &
      PRES00 => CONST_PRE00, &
      RPlanet => CONST_Radius, &
      CPdry => CONST_CPdry, &     
      CVdry => CONST_CVdry

    use scale_atm_dyn_dgm_hydrostatic, only: &
      hydrostatic_calc_basicstate_constT
  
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
    
    real(RP) :: TEMP0    = 264.0_RP
    namelist /PARAM_EXP/ &
      TEMP0
  
    integer :: ierr
    !-----------------------------------------------------------------------------

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_EXP,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("Heng2011_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("Heng2011_setup",*) 'Not appropriate names in namelist PARAM_EXP. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_EXP)

    !---
    call hydrostatic_calc_basicstate_constT( DENS_hyd, PRES_hyd, & ! (out)
      TEMP0, PRES00,                                             & ! (in)
      x, y, z, lcmesh, elem                                      ) ! (in)

    return
  end subroutine exp_SetInitCond_Heng2011_TidallyLockedEarth

end module mod_user
