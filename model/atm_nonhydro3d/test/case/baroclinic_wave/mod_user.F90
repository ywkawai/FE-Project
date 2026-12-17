!-------------------------------------------------------------------------------
!> module USER
!!
!! @par Description
!!    Set the initial data for baroclinic wave in a channel based on Ullrich et al. (2015).
!!
!! @author Team SCALE
!!
!! @par Reference
!!  - Ullrich, P.A., Reed, K.A. and Jablonowski, C. 2015:
!!    Analytical initial conditions and an analysis of baroclinic instability waves in f- and β-plane 3D channel models
!!    Q.J.R. Meteorol. Soc., 141, 2972-2988. 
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
  PI => CONST_PI,          &
  GRAV => CONST_GRAV,      &
  Rdry => CONST_Rdry,      &
  CPdry => CONST_CPdry,    &
  CVdry => CONST_CVdry,    &
  PRES00 => CONST_PRE00,   &
  RPlanet => CONST_RADIUS, &
  OHM     => CONST_OHM
 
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
  !++ Public procedure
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

  real(RP), private :: f0, beta0
  real(RP), private :: y0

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

    call exp_manager%Init( 'baroclinic_wave' )
    call exp_manager%Regist_SetInitCond( exp_SetInitCond_baroclinicwave )
    call exp_manager%Regist_geostrophic_balance_correction( exp_geostrophic_balance_correction )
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

    !-
    call this%UserBase%Setup( atm, USER_do )

    return
  end subroutine USER_setup

  !------

!OCL SERIAL  
  subroutine exp_SetInitCond_baroclinicwave( this, &
    DENS_hyd, PRES_hyd, DDENS, MOMX, MOMY, MOMZ, DRHOT, tracer_field_list, &
    x, y, z, dom_xmin, dom_xmax, dom_ymin, dom_ymax, dom_zmin, dom_zmax,   &
    lcmesh, elem )
    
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
    
    
    ! Parameters for initial stratification
    real(RP) :: REF_TEMP    = 288.E0_RP !< The reference temperature [K]
    real(RP) :: REF_PRES    = 1.E5_RP   !< The reference pressure [Pa]
    real(RP) :: LAPSE_RATE  = 5.E-3_RP  !< The lapse rate [K/m]

    ! Parameters associated with coriolis parameter on a beta-plane
    real(RP) :: Phi0Deg     = 45.E0_RP  !< The central latitude [degree_north]

    ! Parameters for background zonal jet
    real(RP) :: U0 = 35.E0_RP          !< The parameter associated with zonal jet maximum amplitude  [m/s]
    real(RP) :: b  = 2.E0_RP           !< The vertical half-width [1]

    ! Parameters for initial perturbation of zonal wind with a Gaussian profile
    !
    real(RP) :: Up  = 1.E0_RP         !< The maximum amplitude of zonal wind perturbation [m/s]
    real(RP) :: Lp  = 600.E3_RP       !< The width of Gaussian profile
    real(RP) :: Xc  = 2000.E3_RP      !< The center point (x) of initial perturbation
    real(RP) :: Yc  = 2500.E3_RP      !< The center point (y) of initial perturbation

    namelist /PARAM_EXP/ &
      REF_TEMP, REF_PRES, LAPSE_RATE, &
      phi0Deg,                        &
      U0, b,                          &
      Up, Lp, Xc, Yc

    real(RP) :: Ly
    real(RP) :: y_, z_
    real(RP) :: geopot_hvari
    real(RP), allocatable :: pres_z(:,:)
    real(RP), allocatable :: temp_z(:,:)
    real(RP), allocatable :: pres_yz(:,:,:,:)
    real(RP), allocatable :: temp_yz(:,:,:,:)
    integer,  allocatable :: itr_info(:,:,:,:)   !< Convergence status of the Newton iteration at each (y,z) point (0: converged, >0: number of iterations when stopped)
    real(RP), allocatable :: del_eta_yz(:,:,:,:) !< Last increment of eta in the Newton iteration at each (y,z) point
    integer :: err_flag

    integer :: ke, ke2D
    integer :: i, j, k
    integer :: p, p1, p2, p3, p_, p2D_

    integer, parameter :: IntrpPolyOrder_min = 8 !< Minimum polynomial order of the element used for the interpolation
    integer :: IntrpPolyOrder_h
    integer :: IntrpPolyOrder_v
    type(HexahedralElement) :: elem_intrp
    real(RP), allocatable :: x1_ref(:), x2_ref(:), x3_ref(:) !< Coordinates of nodes in the reference element used for the interpolation
    real(RP) :: vy(elem%Nv), vz(elem%Nv)
    real(RP), allocatable :: GPMat(:,:)
    real(RP), allocatable :: IntrpVM1Mat(:,:)
    real(RP), allocatable :: dens_tmp(:,:)       !< Density projected onto the DG nodes before the modal truncation
    integer :: p_intrp

    ! Local copies of scalars used in the device kernels
    integer :: NeX, NeY, NeZ, Ne, Np, Np_intrp, Nnode_h1D_intrp, Nnode_v_intrp
    real(RP) :: y0_, f0_, beta0_

    ! Work variables in the device kernels
    real(RP) :: vx1, vx2, vy1, vy4
    real(RP) :: x_intrp, y_intrp
    real(RP) :: pres_, temp_, dens_, ln_eta_, gmat
    real(RP) :: sum_pres, sum_dens, sum_momx

    real(RP) :: Gamm, RGamma
    real(RP) :: Fy(elem%Np)

    integer :: ierr
    !-----------------------------------------------------------------------------

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_EXP,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("BAROCLINIC_WAVE_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("BAROCLINIC_WAVE_setup",*) 'Not appropriate names in namelist PARAM_EXP. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_EXP)

    !---

    ! The order should be higher than that of elem; otherwise, the number of quadrature points is insufficient for the L2 projection.
    IntrpPolyOrder_h = max( IntrpPolyOrder_min, elem%PolyOrder_h + 1 )
    IntrpPolyOrder_v = max( IntrpPolyOrder_min, elem%PolyOrder_v + 1 )
    call elem_intrp%Init( IntrpPolyOrder_h, IntrpPolyOrder_v, elem%IsLumpedMatrix() )

    allocate( GPMat(elem%Np,elem_intrp%Np) )
    call elem%Generate_L2ProjMat( elem_intrp, & ! (in)
      GPMat ) ! (out)

    allocate( IntrpVm1Mat(elem%Np,elem%Np) )
    call elem%Generate_ModalTruncationMat( elem%PolyOrder_h, elem%PolyOrder_v-1, & ! (in)
      IntrpVm1Mat ) ! (out)
    !---

    NeX = lcmesh%NeX; NeY = lcmesh%NeY; NeZ = lcmesh%NeZ; Ne = lcmesh%Ne
    Np  = elem%Np
    Np_intrp        = elem_intrp%Np
    Nnode_h1D_intrp = elem_intrp%Nnode_h1D
    Nnode_v_intrp   = elem_intrp%Nnode_v

    allocate( x1_ref(Np_intrp), x2_ref(Np_intrp), x3_ref(Np_intrp) )
    x1_ref(:) = elem_intrp%x1(:)
    x2_ref(:) = elem_intrp%x2(:)
    x3_ref(:) = elem_intrp%x3(:)

    allocate( pres_z(Nnode_v_intrp,NeZ) )
    allocate( temp_z(Nnode_v_intrp,NeZ) )
    allocate( pres_yz(Nnode_h1D_intrp,Nnode_v_intrp,NeY,NeZ) )
    allocate( temp_yz(Nnode_h1D_intrp,Nnode_v_intrp,NeY,NeZ) )
    allocate( itr_info(Nnode_h1D_intrp,Nnode_v_intrp,NeY,NeZ) )
    allocate( del_eta_yz(Nnode_h1D_intrp,Nnode_v_intrp,NeY,NeZ) )
    allocate( dens_tmp(Np,Ne) )

    Ly = dom_ymax - dom_ymin
    y0 = 0.5_RP * ( dom_ymax + dom_ymin )

    ! Set coriolis parameters
    f0 = 2.0_RP * OHM * sin( phi0Deg * PI / 180.0_RP )
    beta0 = ( 2.0_RP * OHM / RPlanet ) * cos( phi0Deg * PI / 180.0_RP )

    y0_ = y0; f0_ = f0; beta0_ = beta0

    !$acc data copyin( GPMat, IntrpVm1Mat, x1_ref, x2_ref, x3_ref )             &
    !$acc      create( pres_z, temp_z, pres_yz, temp_yz, itr_info, del_eta_yz, dens_tmp )

    ! Calculate eta(=p/p_s) level corresponding to z level of each (y,z) grid point
    ! using Newton's iteration method
    !
    err_flag = 0
    !$omp parallel do collapse(4) private( ke, ke2D, p2D_, p_, y_, z_, geopot_hvari ) &
    !$omp   reduction(max:err_flag)
    !$acc parallel loop gang vector collapse(4) private( ke, ke2D, p2D_, p_, y_, z_, geopot_hvari ) &
    !$acc   present( lcmesh ) reduction(max:err_flag)
    do k=1, NeZ
    do j=1, NeY
    do p3=1, Nnode_v_intrp
    do p2=1, Nnode_h1D_intrp

      ke2D = 1 + (j-1)*NeX
      ke   = ke2D + (k-1)*NeX*NeY
      p2D_ = 1 + (p2-1)*Nnode_h1D_intrp
      p_   = p2D_ + (p3-1)*Nnode_h1D_intrp**2

      y_ = lcmesh%pos_ev(lcmesh%EToV(ke2D,1),2) &
         + 0.5_RP*(x2_ref(p2D_) + 1.0_RP)*( lcmesh%pos_ev(lcmesh%EToV(ke2D,4),2) - lcmesh%pos_ev(lcmesh%EToV(ke2D,1),2) )
      z_ = lcmesh%pos_ev(lcmesh%EToV(ke,1),3) &
         + 0.5_RP*(x3_ref(p_) + 1.0_RP)*( lcmesh%pos_ev(lcmesh%EToV(ke,5),3) - lcmesh%pos_ev(lcmesh%EToV(ke,1),3) )

      call get_thermal_wind_balance_1point_geopot_hvari( geopot_hvari, & ! (out)
        y_, y0_, Ly, f0_, beta0_, U0 )                                   ! (in)

      call get_thermal_wind_balance_1point_itr( &
        pres_yz(p2,p3,j,k), temp_yz(p2,p3,j,k),          & ! (out)
        geopot_hvari, b, REF_TEMP, REF_PRES, LAPSE_RATE, & ! (in)
        p_, ke, y_, z_,                                  & ! (in)
        itr_info(p2,p3,j,k), del_eta_yz(p2,p3,j,k)       ) ! (out)
      err_flag = max( err_flag, itr_info(p2,p3,j,k) )

      if (j==1 .and. p2==1) then
        temp_z(p3,k) = REF_TEMP - LAPSE_RATE * z_
        pres_z(p3,k) = REF_PRES * (temp_z(p3,k) / REF_TEMP)**(Grav / (Rdry * LAPSE_RATE))
      end if

    end do ! for p2
    end do ! for p3
    end do ! for j
    end do ! for k

    ! Report the points where the Newton iteration did not converge (on the host)
    if ( err_flag > 0 ) then
      !$acc update host(itr_info, del_eta_yz, pres_yz, temp_yz)
      LOG_ERROR("BAROCLINIC_WAVE_setup",*) "Fail the convergence of iteration. Check!"
      do k=1, NeZ
      do j=1, NeY
      do p3=1, Nnode_v_intrp
      do p2=1, Nnode_h1D_intrp
        if ( itr_info(p2,p3,j,k) /= 0 ) then
          ke2D = 1 + (j-1)*NeX
          ke   = ke2D + (k-1)*NeX*NeY
          p2D_ = 1 + (p2-1)*Nnode_h1D_intrp
          p_   = p2D_ + (p3-1)*Nnode_h1D_intrp**2

          vy(:) = lcmesh%pos_ev(lcmesh%EToV(ke2D,:),2)
          vz(:) = lcmesh%pos_ev(lcmesh%EToV(ke,:),3)
          y_ = vy(1) + 0.5_RP*(x2_ref(p2D_) + 1.0_RP)*(vy(4) - vy(1))
          z_ = vz(1) + 0.5_RP*(x3_ref(p_) + 1.0_RP)*(vz(5) - vz(1))
          LOG_ERROR_CONT(*) "* (Y,Z)=", y_, z_, " (j,k,p2,p3)=", j, k, p2, p3
          ! Note: pres_yz and temp_yz hold the values of eta*REF_PRES and temp at the time the iteration stopped.
          LOG_ERROR_CONT(*) "itr=", itr_info(p2,p3,j,k), "del_eta=", del_eta_yz(p2,p3,j,k), &
                            "eta=", pres_yz(p2,p3,j,k) / REF_PRES, "temp=", temp_yz(p2,p3,j,k)
        end if
      end do
      end do
      end do
      end do
      call PRC_abort
    end if

    Gamm = CpDry/CvDry
    RGamma = CvDry/CpDry

    ! Project the fields evaluated at the interpolation nodes onto the DG nodes
    !   PRES_hyd = GPMat * pres,  dens_tmp = GPMat * dens,  MOMX = GPMat * ( dens * u )
    
    !$omp parallel do collapse(3) private( &
    !$omp   ke, p, p_intrp, p1, p2, p3, vx1, vx2, vy1, vy4, x_intrp, y_intrp, &
    !$omp   pres_, temp_, dens_, ln_eta_, gmat, sum_pres, sum_dens, sum_momx  )
    !$acc parallel loop gang collapse(3) private( ke ) &
    !$acc   present( lcmesh, DENS_hyd, PRES_hyd, DDENS, MOMX, DRHOT )
    do k = 1, NeZ
    do j = 1, NeY
    do i = 1, NeX
      ke = i + (j-1)*NeX + (k-1)*NeX*NeY

      !$acc loop vector private( p_intrp, p1, p2, p3, vx1, vx2, vy1, vy4, x_intrp, y_intrp, &
      !$acc   pres_, temp_, dens_, ln_eta_, gmat, sum_pres, sum_dens, sum_momx            )
      do p = 1, Np
        vx1 = lcmesh%pos_ev(lcmesh%EToV(ke,1),1)
        vx2 = lcmesh%pos_ev(lcmesh%EToV(ke,2),1)
        vy1 = lcmesh%pos_ev(lcmesh%EToV(ke,1),2)
        vy4 = lcmesh%pos_ev(lcmesh%EToV(ke,4),2)

        sum_pres = 0.0_RP
        sum_dens = 0.0_RP
        sum_momx = 0.0_RP
        !$acc loop seq
        do p_intrp = 1, Np_intrp
          p1 = mod( p_intrp-1, Nnode_h1D_intrp ) + 1
          p2 = mod( (p_intrp-1) / Nnode_h1D_intrp, Nnode_h1D_intrp ) + 1
          p3 = (p_intrp-1) / Nnode_h1D_intrp**2 + 1

          pres_   = pres_yz(p2,p3,j,k)
          temp_   = temp_yz(p2,p3,j,k)
          dens_   = pres_ / ( Rdry * temp_ )
          ln_eta_ = log( pres_ / REF_PRES )

          x_intrp = vx1 + 0.5_RP*(x1_ref(p_intrp) + 1.0_RP)*(vx2 - vx1)
          y_intrp = vy1 + 0.5_RP*(x2_ref(p_intrp) + 1.0_RP)*(vy4 - vy1)

          gmat = GPMat(p,p_intrp)
          sum_pres = sum_pres + gmat * pres_
          sum_dens = sum_dens + gmat * dens_
          sum_momx = sum_momx + gmat * dens_ * (                                          &
              - U0 * sin(PI * y_intrp / Ly)**2 * ln_eta_ * exp(- (ln_eta_ / b)**2)         &
              + Up * exp(- ( (x_intrp - Xc)**2 + (y_intrp - Yc)**2 ) / Lp**2 )             )
        end do

        PRES_hyd(p,ke) = sum_pres
        dens_tmp(p,ke) = sum_dens
        MOMX    (p,ke) = sum_momx
        DDENS   (p,ke) = 0.0_RP
        DRHOT   (p,ke) = 0.0_RP
      end do
    end do
    end do
    end do

    ! Apply the modal truncation to the hydrostatic density: DENS_hyd = IntrpVm1Mat * dens_tmp
    !$omp parallel do collapse(2) private( ke, p, p_, sum_dens )
    !$acc parallel loop gang vector collapse(2) private( sum_dens ) present( DENS_hyd )
    do ke = 1, Ne
    do p = 1, Np
      sum_dens = 0.0_RP
      !$acc loop seq
      do p_ = 1, Np
        sum_dens = sum_dens + IntrpVm1Mat(p,p_) * dens_tmp(p_,ke)
      end do
      DENS_hyd(p,ke) = sum_dens
    end do
    end do

    !$acc end data

    !------
    call elem_intrp%Final()

    return
  end subroutine exp_SetInitCond_baroclinicwave

  !> Calculate horizontal variation of geopotential height
  subroutine get_thermal_wind_balance_1point_geopot_hvari( geopot_hvari, &
    y_, y0, Ly, f0, beta0, U0 )
    implicit none

    real(RP), intent(out) :: geopot_hvari
    real(RP), intent(in) :: y_
    real(RP), intent(in) :: y0
    real(RP), intent(in) :: Ly
    real(RP), intent(in) :: f0
    real(RP), intent(in) :: beta0
    real(RP), intent(in) :: U0

    real(RP) :: yphase
    !-------------------------------------------

    !$acc routine seq
  
    yphase = 2.0_RP * PI * y_ / Ly

    geopot_hvari = 0.5_RP * U0 * (                                                  &
      ( f0 - beta0 * y0 ) * ( y_ - 0.5_RP * Ly * ( 1.0_RP + sin(yphase) / PI ) )    &
      + 0.5_RP * beta0 * ( y_**2 - Ly * y_ / PI * sin(yphase)                       &
                           - 0.5_RP * ( Ly / PI )**2 * ( cos(yphase) + 1.0_RP )     &
                           - Ly**2/3.0_RP                                        )  )

    return
  end subroutine get_thermal_wind_balance_1point_geopot_hvari

  subroutine get_thermal_wind_balance_1point_itr( &
    pres_yz, temp_yz,                                &
    geopot_hvari, b, REF_TEMP, REF_PRES, LAPSE_RATE, &
    p_, ke, y, z,                                    &
    info, del_eta_out                                )

    implicit none

    real(RP), intent(out) :: pres_yz
    real(RP), intent(out) :: temp_yz
    real(RP), intent(in) :: geopot_hvari
    real(RP), intent(in) :: b, REF_TEMP, REF_PRES, LAPSE_RATE
    integer, intent(in) :: p_, ke
    real(RP), intent(in) :: y, z
    integer,  intent(out) :: info         !< 0: converged, >0: not converged within ITRMAX iterations (the value is the number of iterations when stopped)
    real(RP), intent(out) :: del_eta_out  !< Last increment of eta (for error reporting)

    integer :: itr
    real(RP) :: eta, del_eta
    real(RP) :: ln_eta
    real(RP) :: temp_vfunc
    real(RP) :: temp_
    real(RP) :: geopot

    integer,  parameter :: ITRMAX = 1000
    real(RP), parameter :: CONV_EPS = 1E-15_RP    
    !------------------------------------------------

    !$acc routine seq

    info    = 0
    del_eta = 1.0_RP

    !-- The loop for iteration
    itr = 0
    eta = 1.0E-8_RP ! Set first guess of eta
    do while( abs(del_eta) > CONV_EPS ) 
      ln_eta = log(eta)
      temp_vfunc = eta**( Rdry * LAPSE_RATE / Grav )
      temp_  = REF_TEMP * temp_vfunc &
              + geopot_hvari / Rdry * ( 2.0_RP * (ln_eta / b)**2 - 1.0_RP) * exp(- (ln_eta / b)**2) 
      geopot = REF_TEMP * GRAV / LAPSE_RATE*(1.0_RP - temp_vfunc)  &
              + geopot_hvari * ln_eta * exp(-(ln_eta/b)**2)
      del_eta = -  ( - Grav * z + geopot )         & ! <- F
                 * ( - eta / ( Rdry * temp_ ) )      ! <- (dF/deta)^-1

      eta = eta + del_eta
      itr = itr + 1

      if ( itr > ITRMAX ) then
        ! Logging and abort are not allowed on the device.
        ! The caller reports the error on the host.
        info = itr
        exit
      end if
    end do  !- End of loop for iteration ----------------------------

    pres_yz = eta*REF_PRES
    temp_yz = temp_
    del_eta_out = del_eta

    return
  end subroutine get_thermal_wind_balance_1point_itr

  subroutine exp_geostrophic_balance_correction( this,                              &
    DENS_hyd, PRES_hyd, DDENS, MOMX, MOMY, MOMZ, DRHOT,                  &
    lcmesh, elem )
    
    implicit none

    class(Experiment), intent(inout) :: this
    type(LocalMesh3D), intent(in) :: lcmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(inout) :: DENS_hyd(elem%Np,lcmesh%NeA)
    real(RP), intent(in) :: PRES_hyd(elem%Np,lcmesh%NeA)
    real(RP), intent(inout) :: DDENS(elem%Np,lcmesh%NeA)
    real(RP), intent(inout) :: MOMX(elem%Np,lcmesh%NeA)
    real(RP), intent(inout) :: MOMY(elem%Np,lcmesh%NeA)    
    real(RP), intent(inout) :: MOMZ(elem%Np,lcmesh%NeA)
    real(RP), intent(inout) :: DRHOT(elem%Np,lcmesh%NeA)

    integer :: ke
    real(RP) :: LiftDelFlx(elem%Np)
    real(RP) :: del_flux(elem%NfpTot,lcmesh%Ne,5)
    !---------------------------------------------------
    return
    call cal_del_flux_dyn( del_flux, &
      PRES_hyd, lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3), &
      lcmesh%pos_en(:,:,1), lcmesh%pos_en(:,:,2), lcmesh%pos_en(:,:,3), &
      lcmesh%VMapM, lcmesh%VMapP, lcmesh, elem )

    do ke=lcmesh%NeS, lcmesh%NeE
      LiftDelFlx(:) = matmul(elem%Lift, lcmesh%Fscale(:,ke)*del_flux(:,ke,2))    
      MOMX(:,ke) = MOMX(:,ke) - LiftDelFlx(:) / (f0 + beta0*(lcmesh%pos_en(:,ke,2) - y0))


      LiftDelFlx(:) = matmul(elem%Lift, lcmesh%Fscale(:,ke)*del_flux(:,ke,3))     
      DENS_hyd(:,ke) = DENS_hyd(:,ke) - LiftDelFlx(:)/Grav
    end do

    return
  end subroutine exp_geostrophic_balance_correction

  subroutine cal_del_flux_dyn( del_flux, &
    PRES_hyd,  ny, nz, x, y, z, vmapM, vmapP, lmesh, elem )

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(elementbase3D), intent(in) :: elem  
    real(RP), intent(out) ::  del_flux(elem%NfpTot*lmesh%Ne,5) 
    real(RP), intent(in) ::  PRES_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: ny(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: x(elem%Np*lmesh%Ne), y(elem%Np*lmesh%Ne), z(elem%Np*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)
    
    integer :: i, iP, iM
    !------------------------------------------------------------------------

    do i=1, elem%NfpTot*lmesh%Ne
      iM = vmapM(i); iP = vmapP(i) 
      del_flux(i,2) = 0.5_RP*( PRES_hyd(iP) - PRES_hyd(iM) )*ny(i)
      del_flux(i,3) = 0.5_RP*( PRES_hyd(iP) - PRES_hyd(iM) )*nz(i)
    end do

    return
  end subroutine cal_del_flux_dyn


end module mod_user
