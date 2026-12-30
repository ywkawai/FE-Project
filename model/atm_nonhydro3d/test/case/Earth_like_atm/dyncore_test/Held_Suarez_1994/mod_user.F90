!-------------------------------------------------------------------------------
!> module USER
!!
!! @par Description
!!          User defined module for a benchmark test of dynamical core for Earth-like atmosphere proposed by Held and Suarez (1994).
!!          
!!
!! @author Yuta Kawai, Team SCALE
!!
!! @par Reference
!!  - Held and Suarez 1994:
!!    A proposal for the intercomparison of the dynamical cores of atmospheric general circulation models
!!    Bulletin of the American Meteorological Society, 75, 1825–1830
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
    Grav => CONST_GRAV  
  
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
  !++ Public type & procedure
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

    call exp_manager%Init( 'Held_Suarez' )
    call exp_manager%Regist_SetInitCond( exp_SetInitCond_Held_Suarez )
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
      
      call apply_forcing( MOMX%val, MOMY%val, DRHOT%val,         & ! (inout)
        DDENS%val, DENS_hyd%val, PRES%val, PT%val, lcmesh%lat2D, & ! (in)
        dt, lcmesh, lcmesh%refElem3D                             ) ! (in)
    end do

    return
  end subroutine USER_update

  !> Update the momentum with the Rayleigh damping and DRHOT with the Newtonian cooling implicitly
!OCL SERIAL
  subroutine apply_forcing( MOMX, MOMY, DRHOT, & ! (inout)
    DDENS, DENS_hyd, PRES, PT, lat2D,          & ! (in)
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
    real(RP), intent(in) :: lat2D(elem%Nnode_h1D**2,lcmesh%Ne2D)
    real(DP), intent(in) :: dt

    integer :: ke, ke2D, p, ph
    real(RP) :: DENS, T, Teq, sig, lat
    real(RP) :: rtauT, rtauV
    real(RP) :: gamm
    !----------------------------------------------------------

    gamm = CpDry / CvDry

    !$omp parallel do private(ke2D, ph, DENS, T, Teq, sig, lat, rtauT, rtauV)
    !$acc parallel loop gang present(MOMX, MOMY, DRHOT, DDENS, DENS_hyd, PRES, PT, lcmesh, elem) copyin(lat2D)
    do ke=lcmesh%NeS, lcmesh%NeE
      ke2D = lcmesh%EMap3Dto2D(ke)
      !$acc loop vector
      do p=1, elem%Np
        ph = elem%IndexH2Dto3D(p)
        sig = PRES(p,ke) / PRES(elem%Hslice(ph,1),ke2D)
        lat = lat2D(ph,ke2D)

        rtauT = ka + (ks - ka) * max( 0.0_RP, (sig - sigb)/(1.0_RP - sigb) ) * cos(lat)**4
        rtauV = kf * max( 0.0_RP, (sig - sigb)/(1.0_RP - sigb) )

        Teq = max( TEMP_strato, &
          ( SFCTEMP_eq - DelT_y * sin(lat)**2 - DelPT_z * log(PRES(p,ke)/PRES00) * cos(lat)**2 ) &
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
  subroutine exp_SetInitCond_Held_Suarez( this,                            &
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
    
    real(RP) :: TEMP0           = 280.0_RP
    namelist /PARAM_EXP/ &
      TEMP0

    integer :: ke, ke2D
    integer :: p, p_h, p_v   
    integer :: ierr

    real(RP) :: DENS_ini(elem%Np)
    real(RP) :: PRES_ini(elem%Np)
    !-----------------------------------------------------------------------------

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_EXP,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("Held_Suarez_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("Held_Suarez_setup",*) 'Not appropriate names in namelist PARAM_EXP. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_EXP)

    !---
    call hydrostatic_calc_basicstate_constT( DENS_hyd, PRES_hyd, & ! (out)
      TEMP0, PRES00,                                             & ! (in)
      x, y, z, lcmesh, elem                                      ) ! (in)

    ! The following calculation is performed on the host.
    !$acc update host( DENS_hyd, PRES_hyd )

    !$omp parallel do private( p_h, p_v, p, ke2D, &
    !$omp DENS_ini, PRES_ini                      )
    do ke=lcmesh%NeS, lcmesh%NeE
      ke2D = lcmesh%EMap3Dto2D(ke)
      do p_v=1, elem%Nnode_v
      do p_h=1, elem%Nnode_h1D**2
        p = p_h + (p_v-1)*elem%Nnode_h1D**2

        call calc_hydrostatic_state_1pt( DENS_ini(p), PRES_ini(p),          & ! (out)
          lcmesh%zlev(p,ke), lcmesh%lon2D(p_h,ke2D), lcmesh%lat2D(p_h,ke2D) ) ! (in)
      end do
      end do

      DDENS(:,ke) = DENS_ini(:) - DENS_hyd(:,ke)
      DRHOT(:,ke) = PRES00 / Rdry * (  ( PRES_ini   (:) / PRES00 )**(CVdry/CPdry) &
                                     - ( PRES_hyd(:,ke) / PRES00 )**(CVdry/CPdry) )
    end do

    !$acc update device( DDENS, DRHOT )

    return
  end subroutine exp_SetInitCond_Held_Suarez

!OCL SERIAL
  subroutine calc_hydrostatic_state_1pt( dens, pres, z, lon, lat )
    implicit none 
    real(RP), intent(inout) :: dens    
    real(RP), intent(inout) :: pres
    real(RP), intent(in)  :: z
    real(RP), intent(in) :: lon    
    real(RP), intent(in) :: lat

    real(RP) :: geopot
    real(RP) :: temp
    real(RP) :: C1_temp
    real(RP) :: C2_temp
    real(RP) :: eta
    real(RP) :: ln_eta    
    real(RP) :: del_eta
    real(RP) :: exner
    real(RP) :: ln_exner
    real(RP) :: RdryOvCpDry
    real(RP) :: exner_Tstrato
    real(RP) :: ln_exner_Tstrato    
    real(RP) :: geopot_Tstrato

    integer :: itr
    integer,  parameter :: ITRMAX   = 1000
    real(RP), parameter :: CONV_EPS = 1E-15_RP 
    !------------------------------------------------

    C1_temp = SFCTEMP_eq - DelT_y * sin(lat)**2
    C2_temp = - CpDry / Rdry * DelPT_z * cos(lat)**2

    call calc_exner_at_strato( exner_Tstrato, & ! (out)
      lon, lat, C1_temp, C2_temp              ) ! (in)
    
    ln_exner_Tstrato = log(exner_Tstrato)

    geopot_Tstrato = - CpDry * (  &
                      C2_temp * exner_Tstrato * ln_exner_Tstrato         &
                    + ( exner_Tstrato - 1.0_RP ) * ( C1_temp - C2_temp ) &
                  )

    RdryOvCpDry = Rdry / CPDry

    !-- The loop for iteration
    itr     = 0
    eta     = 1.0E-8_RP ! Set first guess of eta
    del_eta = 1.0_RP

    do while( abs(del_eta) > CONV_EPS )
      ln_eta = log(eta)
      exner = eta**RdryOvCpDry
      ln_exner = log(exner)

      temp = ( C1_temp + C2_temp * ln_exner ) * exner  

      if ( temp <= TEMP_strato ) then
        geopot = geopot_Tstrato + CpDry * TEMP_strato * ( ln_exner_Tstrato - ln_exner )
        temp   = TEMP_strato
      else
      ! Pi = eta^(R/Cp)
      ! ln Pi = R/Cp ln eta
      ! d Phi / d Pi = - Cp PT
      ! = - Cp (C1_temp + C2_temp * ln_PI )
        geopot = - CpDry * (  &
                      C2_temp * exner * ln_exner                 &
                    + ( exner - 1.0_RP ) * ( C1_temp - C2_temp ) &
                   )
      end if

      del_eta = -  ( - Grav * z + geopot )        & ! <- F
                 * ( - eta / ( Rdry * temp ) )      ! <- (dF/deta)^-1

      eta = eta + del_eta
      itr = itr + 1

      if ( itr > ITRMAX ) then
        LOG_ERROR("Held_Suarez_setup_calc_hydrostatic_state_1pt",*) "Fail the convergence of iteration. Check!"
        LOG_ERROR_CONT(*) "* (lon,lat,z)=", lon, lat, z
        LOG_ERROR_CONT(*) "itr=", itr, "del_eta=", del_eta, "eta=", eta, "temp=", temp
        call PRC_abort
      end if                                   
    end do  !- End of loop for iteration ----------------------------

    pres = eta * PRES00
    dens = pres / ( Rdry * temp )

    return
  end subroutine calc_hydrostatic_state_1pt

!OCL SERIAL
  subroutine calc_exner_at_strato( exner, lon, lat, C1, C2 )
    implicit none 
    real(RP), intent(out) :: exner 
    real(RP), intent(in) :: lon    
    real(RP), intent(in) :: lat
    real(RP), intent(in) :: C1
    real(RP), intent(in) :: C2

    integer :: itr
    integer,  parameter :: ITRMAX   = 1000
    real(RP), parameter :: CONV_EPS = 1E-15_RP

    real(RP) :: del_exner
    real(RP) :: ln_exner
    !-----------------------------------------

    !-- The loop for iteration
    itr       = 0
    exner     = 1.0E-1_RP ! Set first guess of exner
    del_exner = 1.0_RP

    do while( abs(del_exner) > CONV_EPS )
      ln_exner = log(exner)
      del_exner = -  ( exner * ( C1 + C2 * ln_exner ) - TEMP_strato )  & ! <- F
                   / ( C2 * ln_exner + C1 + C2 )                         ! <- (dF/dexner)^-1

      exner = exner + del_exner
      itr = itr + 1

      if ( itr > ITRMAX ) then
        LOG_ERROR("Held_Suarez_setup_calc_eta_at_strato",*) "Fail the convergence of iteration. Check!"
        LOG_ERROR_CONT(*) "* (lon,lat,z)=", lon, lat
        LOG_ERROR_CONT(*) "itr=", itr, "del_exner=", del_exner, "eta=", exner
        call PRC_abort
      end if                                   
    end do  !- End of loop for iteration ----------------------------

    return
  end subroutine calc_exner_at_strato

end module mod_user
