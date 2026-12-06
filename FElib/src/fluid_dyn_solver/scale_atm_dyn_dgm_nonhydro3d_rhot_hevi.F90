!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Regional nonhydrostatic model / HEVI
!!
!! @par Description
!!      HEVI DGM scheme for Atmospheric dynamical process
!!      The governing equations is a fully compressible nonhydrostatic equations, 
!!      which consist of mass, momentum, and thermodynamics (density * potential temperature conservation) equations. 
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_io
  use scale_prc
  use scale_prof
  use scale_const, only: &
    GRAV => CONST_GRAV,  &
    Rdry => CONST_Rdry,  &
    CPdry => CONST_CPdry, &
    CVdry => CONST_CVdry, &
    PRES00 => CONST_PRE00

  use scale_sparsemat  
  use scale_element_base, only: &
    ElementBase2D, ElementBase3D
  use scale_element_modalfilter, only: ModalFilter
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_localmesh_2d, only: LocalMesh2D  
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmeshfield_base, only: LocalMeshField3D
  use scale_meshfield_base, only: MeshField3D

  use scale_atm_dyn_dgm_hevi_vi_store, only: &
    AtmDynDGM_HEVI_vi_store, vi_geom_lc, vi_step_store_lc

  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    atm_dyn_dgm_nonhydro3d_common_Init,                       &
    atm_dyn_dgm_nonhydro3d_common_Final,                      &
    DENS_VID => PRGVAR_DDENS_ID, RHOT_VID => PRGVAR_DRHOT_ID, &
    MOMX_VID => PRGVAR_MOMX_ID, MOMY_VID => PRGVAR_MOMY_ID,   &
    MOMZ_VID => PRGVAR_MOMZ_ID,                               &
    PRGVAR_NUM, IntrpMat_VPOrdM1

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_Init
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_Final
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  
  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  private :: get_vi_geom

contains
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_Init( mesh )
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_2, only: &
      vi_solver_Init => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init
    implicit none
    class(MeshBase3D), intent(in) :: mesh
    !--------------------------------------------

    call atm_dyn_dgm_nonhydro3d_common_Init( mesh )
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init()
    call vi_solver_Init()

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_Init


  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_Final()
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_2, only: &
      vi_solver_Final => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final
    implicit none
    !--------------------------------------------

    call vi_solver_Final()
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final()
    call atm_dyn_dgm_nonhydro3d_common_Final()

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_Final  

  !-------------------------------

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc
    use scale_const, only: &
      OHM => CONST_OHM
    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    class(ElementOperationBase3D), intent(in) :: element3D_operation
    type(SparseMat), intent(in) :: Dx, Dy, Dz, Sx, Sy, Sz, Lift
    real(RP), intent(out) :: DENS_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMX_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMY_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMZ_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: RHOT_dt(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DDENS_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMX_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMY_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMZ_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DRHOT_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DPRES_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DENS_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: PRES_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: PRES_hyd_ref(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: THERM_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CORIOLIS(elem2D%Np,lmesh2D%NeA)
    real(RP), intent(in) ::  Rtot (elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  CVtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  CPtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DPhydDx(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DPhydDy(elem%Np,lmesh%NeA)
    
    real(RP) :: Flux(elem%Np,3,5), DFlux(elem%Np,4,5)
    real(RP) :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: RHOT_(elem%Np)
    real(RP) :: RDENS_(elem%Np), GsqrtV(elem%Np), RGsqrtV(elem%Np), RGsqrt(elem%Np)
    real(RP) :: Gsqrt_, GsqrtDPRES_, E11, E22, E33
    real(RP) :: cor

    integer :: ke, ke2d
    integer :: p

    real(RP) :: gamm, rgamm    
    real(RP) :: rP0
    real(RP) :: RovP0, P0ovR
    !------------------------------------------------------------------------

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      del_flux,                                                               & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,                            & ! (in)
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot,                      & ! (in)
      lmesh%Gsqrt, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),                        & ! (in)    
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3), & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                               & ! (in)
      lmesh, elem, lmesh2D, elem2D )                                            ! (in)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)
    
    !-----
    call PROF_rapstart('cal_dyn_tend_interior', 3)
    gamm  = CPDry / CvDry
    rgamm = CvDry / CpDry
    rP0   = 1.0_RP / PRES00
    RovP0 = Rdry * rP0
    P0ovR = PRES00 / Rdry

    !$omp parallel private( ke, ke2d, p,           &
    !$omp u_, v_, w_, pt_,                         &
    !$omp cor, GsqrtDPRES_,                        &
    !$omp RDENS_, RGsqrt, GsqrtV, RGsqrtV, Gsqrt_, &
    !$omp E11, E22, E33, DFlux, Flux    )

    !$omp do
    do ke = lmesh%NeS, lmesh%NeE
      !--
      ke2d = lmesh%EMap3Dto2D(ke)

      do p=1, elem%Np
        GsqrtV(p)  = lmesh%Gsqrt(p,ke) / lmesh%GsqrtH(elem%IndexH2Dto3D(p),ke2d)
        RGsqrtV(p) = 1.0_RP / GsqrtV(p)
        RGsqrt(p) = 1.0_RP / lmesh%Gsqrt(p,ke)
        RDENS_(p) = 1.0_RP / ( DDENS_(p,ke) + DENS_hyd(p,ke) )
      end do

      !--
      do p=1, elem%Np
        Gsqrt_ = lmesh%Gsqrt(p,ke)
        Flux(p,1,DENS_VID) = Gsqrt_ * MOMX_(p,ke)
        Flux(p,2,DENS_VID) = Gsqrt_ * MOMY_(p,ke)
        Flux(p,3,DENS_VID) = Gsqrt_ * ( &
            MOMZ_(p,ke) * RGsqrtV(p)        &
          + lmesh%GI3(p,ke,1) * MOMX_(p,ke) &
          + lmesh%GI3(p,ke,2) * MOMY_(p,ke) )
      end do
      do p=1, elem%Np
        pt_ = ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) * RDENS_(p)
        Flux(p,1,RHOT_VID) = Flux(p,1,DENS_VID) * pt_
        Flux(p,2,RHOT_VID) = Flux(p,2,DENS_VID) * pt_
!        Flux(p,3,RHOT_VID) = 0.0_RP ! for HEVI

        w_ = MOMZ_(p,ke) * RDENS_(p)
        Flux(p,1,MOMZ_VID) = Flux(p,1,DENS_VID) * w_
        Flux(p,2,MOMZ_VID) = Flux(p,2,DENS_VID) * w_
        Flux(p,3,MOMZ_VID) = Flux(p,3,DENS_VID) * w_
      end do

      do p=1, elem%Np
        GsqrtDPRES_ = lmesh%Gsqrt(p,ke) * DPRES_(p,ke)
        u_ = MOMX_(p,ke) * RDENS_(p)
        v_ = MOMY_(p,ke) * RDENS_(p)

        Flux(p,1,MOMX_VID) = Flux(p,1,DENS_VID) * u_ + GsqrtDPRES_
        Flux(p,2,MOMX_VID) = Flux(p,2,DENS_VID) * u_
        Flux(p,3,MOMX_VID) = Flux(p,3,DENS_VID) * u_ + GsqrtDPRES_ * lmesh%GI3(p,ke,1)

        Flux(p,1,MOMY_VID) = Flux(p,1,DENS_VID) * v_
        Flux(p,2,MOMY_VID) = Flux(p,2,DENS_VID) * v_ + GsqrtDPRES_ 
        Flux(p,3,MOMY_VID) = Flux(p,3,DENS_VID) * v_ + GsqrtDPRES_ * lmesh%GI3(p,ke,2)
      end do

      call element3D_operation%Div_var5( &
        Flux, del_flux(:,:,ke), & ! (in)
        DFlux                   ) ! (out)

      do p=1, elem%Np
        E11 = lmesh%Escale(p,ke,1,1)
        E22 = lmesh%Escale(p,ke,2,2)
        E33 = lmesh%Escale(p,ke,3,3)

        DENS_dt(p,ke) = - ( &
              E11 * DFlux(p,1,DENS_VID)    &
            + E22 * DFlux(p,2,DENS_VID)    &
            + DFlux(p,4,DENS_VID) ) * RGsqrt(p)
          
        RHOT_dt(p,ke) = - ( &
              E11 * DFlux(p,1,RHOT_VID)    &
            + E22 * DFlux(p,2,RHOT_VID)    &
            + DFlux(p,4,RHOT_VID) ) * RGsqrt(p)
      end do

      do p=1, elem%Np
        E11 = lmesh%Escale(p,ke,1,1)
        E22 = lmesh%Escale(p,ke,2,2)
        E33 = lmesh%Escale(p,ke,3,3)
            
        MOMZ_dt(p,ke) = - ( &
              E11 * DFlux(p,1,MOMZ_VID)     &
            + E22 * DFlux(p,2,MOMZ_VID)     &
            + E33 * DFlux(p,3,MOMZ_VID)     &
            + DFlux(p,4,MOMZ_VID) ) * RGsqrt(p)
      end do

      !--
      do p=1, elem%Np
        cor = CORIOLIS(elem%IndexH2Dto3D(p),ke2d)
        MOMX_dt(p,ke) = - DPhydDx(p,ke) &
                        + cor * MOMY_(p,ke)
        MOMY_dt(p,ke) = - DPhydDy(p,ke) &
                        - cor * MOMX_(p,ke)
      end do

      do p=1, elem%Np
        E11 = lmesh%Escale(p,ke,1,1)
        E22 = lmesh%Escale(p,ke,2,2)
        E33 = lmesh%Escale(p,ke,3,3)
  
        MOMX_dt(p,ke) = MOMX_dt(p,ke) - ( &
              E11 * DFlux(p,1,MOMX_VID)    &
            + E22 * DFlux(p,2,MOMX_VID)    &
            + E33 * DFlux(p,3,MOMX_VID)    &
            + DFlux(p,4,MOMX_VID) ) * RGsqrt(p)
        
        MOMY_dt(p,ke) = MOMY_dt(p,ke) - ( &
              E11 * DFlux(p,1,MOMY_VID)    &
            + E22 * DFlux(p,2,MOMY_VID)    &
            + E33 * DFlux(p,3,MOMY_VID)    &
            + DFlux(p,4,MOMY_VID) ) * RGsqrt(p)
      end do
    end do
    !$omp end parallel
    call PROF_rapend('cal_dyn_tend_interior', 3)
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend

  !------
!OCL SERIAL  
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,             & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DENS_hyd, PRES_hyd, THERM_hyd, & ! (in)
    DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_,                & ! (in)
    Rtot, CVtot, CPtot,                                      & ! (in)
    element3D_operation, Dz, Lift,                           & ! (in)
    vi_store,                                                & ! (inout)
    impl_fac, dt,                                            & ! (in)
    lmesh, elem, lmesh2D, elem2D                             ) ! (in)

    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      atm_dyn_dgm_hevi_common_linalgebra_get_param
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_2, only: &
      vi_eval_Ax => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax,       &
      vi_eval_Ax_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv, &
      vi_solve => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve,           &
      vi_solve_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv,     &
      vi_lu_reusable => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_lu_reusable

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    real(RP), intent(out) :: DENS_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMX_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMY_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMZ_dt(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: RHOT_dt(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DDENS_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMX_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMY_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMZ_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DRHOT_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DENS_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: PRES_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: THERM_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DDENS0_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMX0_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMY0_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMZ0_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DRHOT0_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: Rtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CVtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CPtot(elem%Np,lmesh%NeA)
    class(ElementOperationBase3D), intent(in) :: element3D_operation
    class(SparseMat), intent(in) :: Dz, Lift
    class(AtmDynDGM_HEVI_vi_store), intent(inout), target :: vi_store
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt

    real(RP) :: PROG_VARS(elem%Np,lmesh%NeX*lmesh%NeY,lmesh%NeZ,PRGVAR_NUM)
    real(RP) :: alph(elem%NfpTot,lmesh%Ne)

    type(vi_geom_lc), pointer :: geom
    real(RP), pointer, contiguous :: GsqrtV(:,:)
    integer, pointer, contiguous :: vmapM(:,:)
    integer, pointer, contiguous :: vmapP(:,:)
    type(vi_step_store_lc), pointer :: store
    integer :: ke_xy, ke_z, ke
    integer :: itr_nlin
    integer :: im, jm

    real(RP), allocatable :: b_uv(:,:,:,:)
    real(RP), allocatable :: b   (:,:,:)

    real(RP) :: WT(elem%Np,lmesh%Ne)
    real(RP) :: POT(elem%Np,lmesh%Ne)
    real(RP) :: DPDRHOT(elem%Np,lmesh%Ne)
    !------------------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_prep', 3)

    ! vmapM, vmapP and GsqrtV do not depend on time: computed at the first call only
    geom => get_vi_geom( vi_store, lmesh, elem )
    vmapM  => geom%vmapM
    vmapP  => geom%vmapP
    GsqrtV => geom%GsqrtV

    ! quantities stored within a step for the reuse in the later calls (see VI_reuse_lu_flag)
    store => vi_store%Get_store_lc( lmesh%lcdomID )

    call atm_dyn_dgm_hevi_common_linalgebra_get_param( im, jm, & ! (out)
      elem%Nnode_h1D ) ! (in)
    
    !-
    ! Note: PROG_VARS is q^n until the first update in vi_solve_uv. The values of q^n
    ! (PROG_VARS0 in vi_eval_Ax_uv) are used before the update, so that PROG_VARS is
    ! passed for them (no copy of q^n is made).
    !$omp parallel do collapse(2) private( ke_xy, ke_z, ke )
    do ke_z =1, lmesh%NeZ
    do ke_xy=1, lmesh%NeX * lmesh%NeY
      ke = ke_xy + (ke_z-1)*lmesh%NeX*lmesh%NeY
      PROG_VARS(:,ke_xy,ke_z,DENS_VID) = DDENS0_(:,ke)
      PROG_VARS(:,ke_xy,ke_z,MOMX_VID) = MOMX0_ (:,ke)
      PROG_VARS(:,ke_xy,ke_z,MOMY_VID) = MOMY0_ (:,ke)
      PROG_VARS(:,ke_xy,ke_z,MOMZ_VID) = MOMZ0_ (:,ke)
      PROG_VARS(:,ke_xy,ke_z,RHOT_VID) = DRHOT0_(:,ke)
    end do
    end do
    call PROF_rapend( 'hevi_cal_vi_prep', 3)

    !--

    if ( abs(impl_fac) > 0.0_RP ) then
      call PROF_rapstart( 'hevi_cal_vi_itr', 3)

      allocate( b_uv(im*elem%Nnode_v,2,jm,lmesh%Ne) )
      allocate( b(im*3*elem%Nnode_v,jm,lmesh%Ne) )

      ! G = (q^n+1 - q^n*) + impl_fac * A(q^n+1) = 0
      ! dG/dq^n+1 del[q] = - G(q^n*)
      do itr_nlin = 1, 1
        call PROF_rapstart( 'hevi_cal_vi_ax_uv', 3)
        call vi_eval_Ax_uv( &
          MOMX_dt(:,:), MOMY_dt(:,:), alph(:,:),        & ! (out)
          PROG_VARS, PROG_VARS,                         & ! (in)
          MOMX_, MOMY_,                                 & ! (in)
          DENS_hyd, THERM_hyd,                          & ! (in)
          Rtot, CPtot, CVtot, GsqrtV,                   & ! (in)
          impl_fac, store%alph,                         & ! (in), (inout)
          lmesh, elem, vmapM, vmapP,                    & ! (in)
          element3D_operation,                          & ! (in)
          im, jm,                                       & ! (in)
          b_uv                                          ) ! (out)
        call PROF_rapend( 'hevi_cal_vi_ax_uv', 3)

        call vi_solve_uv( PROG_VARS,        & ! (inout)
          b_uv, alph,                       & ! (in)
          GsqrtV,                           & ! (in)
          impl_fac, store%uv,               & ! (in), (inout)
          lmesh, elem, im, jm               ) ! (in)

        !----

        call PROF_rapstart( 'hevi_cal_vi_ax', 3)
        if ( vi_lu_reusable( store%var3, elem, im, impl_fac ) ) then
          ! The stored LU factors are used in vi_solve: the matrix inputs are not needed
          call vi_eval_Ax( &
            DENS_dt(:,:), MOMZ_dt(:,:), RHOT_dt(:,:),                    & ! (out) 
            alph(:,:),                                                   & ! (in)
            PROG_VARS, DDENS_, MOMZ_, DRHOT_,                            & ! (in)
            DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot, GsqrtV,   & ! (in)
            impl_fac, lmesh, elem, vmapM, vmapP,                         & ! (in)
            element3D_operation,                                         & ! (in)
            im, jm,                                                      & ! (in)
            b                                                            ) ! (out)
        else
          call vi_eval_Ax( &
            DENS_dt(:,:), MOMZ_dt(:,:), RHOT_dt(:,:),                    & ! (out) 
            alph(:,:),                                                   & ! (in)
            PROG_VARS, DDENS_, MOMZ_, DRHOT_,                            & ! (in)
            DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot, GsqrtV,   & ! (in)
            impl_fac, lmesh, elem, vmapM, vmapP,                         & ! (in)
            element3D_operation,                                         & ! (in)
            im, jm,                                                      & ! (in)
            b, WT, POT, DPDRHOT                                          ) ! (out)
        end if
        call PROF_rapend( 'hevi_cal_vi_ax', 3)

        call vi_solve( PROG_VARS,                                      & ! (inout)
          b, WT, POT, DPDRHOT, alph,                                   & ! (in)
          GsqrtV, IntrpMat_VPOrdM1,                                    & ! (in)
          impl_fac, store%var3,                                        & ! (in), (inout)
          lmesh, elem, im, jm                                          ) ! (in)
      end do ! itr nlin

      call PROF_rapend( 'hevi_cal_vi_itr', 3)
    end if

    call PROF_rapstart( 'hevi_cal_vi_retrun_var', 3)
    if ( abs(impl_fac) > 0.0_RP) then
      !$omp parallel do collapse(2) private(ke_xy, ke_z, ke)
      do ke_z=1, lmesh%NeZ
      do ke_xy=1, lmesh%NeX * lmesh%NeY
        ke = ke_xy + (ke_z-1)*lmesh%NeX*lmesh%NeY
        DENS_dt(:,ke) = ( PROG_VARS(:,ke_xy,ke_z,DENS_VID) - DDENS_(:,ke) ) / impl_fac
        MOMX_dt(:,ke) = ( PROG_VARS(:,ke_xy,ke_z,MOMX_VID) - MOMX_ (:,ke) ) / impl_fac
        MOMY_dt(:,ke) = ( PROG_VARS(:,ke_xy,ke_z,MOMY_VID) - MOMY_ (:,ke) ) / impl_fac
        MOMZ_dt(:,ke) = ( PROG_VARS(:,ke_xy,ke_z,MOMZ_VID) - MOMZ_ (:,ke) ) / impl_fac
        RHOT_dt(:,ke) = ( PROG_VARS(:,ke_xy,ke_z,RHOT_VID) - DRHOT_(:,ke) ) / impl_fac
      end do
      end do
    else
      call vi_eval_Ax_uv( &
        MOMX_dt(:,:), MOMY_dt(:,:), alph(:,:),        & ! (out)
        PROG_VARS, PROG_VARS,                         & ! (in)
        MOMX_, MOMY_,                                 & ! (in)
        DENS_hyd, THERM_hyd,                          & ! (in)
        Rtot, CPtot, CVtot, GsqrtV,                   & ! (in)
        impl_fac, store%alph,                         & ! (in), (inout)
        lmesh, elem, vmapM, vmapP,                    & ! (in)
        element3D_operation, im, jm                   ) ! (in)

      call vi_eval_Ax( &
        DENS_dt(:,:), MOMZ_dt(:,:), RHOT_dt(:,:),                    & ! (out, dummy) 
        alph(:,:),                                                   & ! (in)
        PROG_VARS, DDENS_, MOMZ_, DRHOT_,                            & ! (in)
        DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot, GsqrtV,   & ! (in)
        impl_fac, lmesh, elem, vmapM, vmapP,                         & ! (in)
        element3D_operation, im, jm                                  ) ! (in)
    end if
    call PROF_rapend( 'hevi_cal_vi_retrun_var', 3)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi  

  !> Time-independent geometric quantities for cal_vi of the local mesh lmesh
  !! (computed at the first call; GsqrtV = Gsqrt / GsqrtH in the regional model)
  function get_vi_geom( vi_store, lmesh, elem ) result(geom)
    implicit none
    class(AtmDynDGM_HEVI_vi_store), intent(inout), target :: vi_store
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    type(vi_geom_lc), pointer :: geom

    integer :: ke, ke2D, p
    !-----------------------------------------------------------------
    ! the arrays and vmapM, vmapP are set in vi_store%Init; GsqrtV is computed here
    ! at the first call, after the metrics of the mesh are set
    geom => vi_store%Get_geom_lc( lmesh%lcdomID )

    if ( .not. geom%initialized ) then
      !$omp parallel do private( ke, ke2D, p )
      do ke=lmesh%NeS, lmesh%NeE
        ke2D = lmesh%EMap3Dto2D(ke)
        do p=1, elem%Np
          geom%GsqrtV(p,ke) = lmesh%Gsqrt(p,ke) / lmesh%GsqrtH(elem%IndexH2Dto3D(p),ke2D)
        end do
      end do
      geom%initialized = .true.
    end if
    return
  end function get_vi_geom

end module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi
