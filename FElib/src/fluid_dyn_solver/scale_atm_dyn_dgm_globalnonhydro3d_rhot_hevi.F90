!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Global nonhydrostatic model / HEVI
!!
!! @par Description
!!      HEVI DGM scheme for Global Atmospheric Dynamical process. 
!!      The governing equations is a fully compressible nonhydrostatic equations, 
!!      which consist of mass, momentum, and thermodynamics (density * potential temperature conservation) equations. 
!!
!! @author Yuta Kawai, Xuanzhengbo Ren, and Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_globalnonhydro3d_rhot_hevi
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
  use scale_mesh_base2d, only: MeshBase2D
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
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Init
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Final
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_asis
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi_asis
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi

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
!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Init( mesh )
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init
    implicit none
    class(MeshBase3D), intent(in) :: mesh
    !--------------------------------------------

    call atm_dyn_dgm_nonhydro3d_common_Init( mesh )
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init()

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Init

!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Final()
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final
    implicit none
    !--------------------------------------------
    
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final()
    call atm_dyn_dgm_nonhydro3d_common_Final()    

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Final  

  !-------------------------------

!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_asis( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalhvc_asis
    use scale_const, only: &
      OHM => CONST_OHM
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      add_phytend => atm_dyn_dgm_nonhydro3d_common_add_phytend_rhot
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
    real(RP), intent(in) :: DENS_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMX_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMY_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMZ_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOT_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOH_p (elem%Np,lmesh%NeA)
    
    real(RP) :: Fx(elem%Np), Fy(elem%Np), Fz(elem%Np), LiftDelFlx(elem%Np)
    real(RP) :: DPRES_hyd(elem%Np), GradPhyd_x(elem%Np), GradPhyd_y(elem%Np)
    real(RP) :: del_flux(elem%NfpTot,lmesh%Ne,PRGVAR_NUM)
    real(RP) :: del_flux_hyd(elem%NfpTot,lmesh%Ne,2)
    real(RP) :: RHOT_(elem%Np)
    real(RP) :: rdens_(elem%Np), u_(elem%Np), v_(elem%Np), w_(elem%Np), wt_(elem%Np)

    real(RP) :: G11(elem%Np), G12(elem%Np), G22(elem%Np), Rgam2(elem%Np)
    real(RP) :: GsqrtV(elem%Np), RGsqrtV(elem%Np)
    real(RP) :: X2D(elem2D%Np,lmesh2D%Ne), Y2D(elem2D%Np,lmesh2D%Ne)
    real(RP) :: X(elem%Np), Y(elem%Np), twoOVdel2(elem%Np)
    real(RP) :: CORI(elem%Np,2)
    logical :: is_panel1to4
    real(RP) :: s

    integer :: ke, ke2d

    real(RP) :: gamm, rgamm    
    real(RP) :: rP0
    real(RP) :: RovP0, P0ovR
    !------------------------------------------------------------------------

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      del_flux, del_flux_hyd,                                                  & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, DENS_hyd, PRES_hyd,         & ! (in)
      Rtot, CVtot, CPtot,                                                      & ! (in)
      lmesh%Gsqrt, lmesh%GIJ(:,:,1,1), lmesh%GIJ(:,:,1,2), lmesh%GIJ(:,:,2,2), & ! (in)
      lmesh%GsqrtH, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),                        & ! (in)    
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),  & ! (in)
      lmesh%vmapM, lmesh%vmapP, elem%IndexH2Dto3D_bnd,                         & ! (in)
      lmesh, elem, lmesh2D, elem2D                                             ) ! (in)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)
    
    !-----
    call PROF_rapstart('cal_dyn_tend_interior', 3)
    gamm  = CPDry / CvDry
    rgamm = CvDry / CpDry
    rP0   = 1.0_RP / PRES00
    RovP0 = Rdry * rP0
    P0ovR = PRES00 / Rdry

    s = 1.0_RP 
    is_panel1to4 = .true.
    if ( lmesh%panelID == 5 ) then
      is_panel1to4 = .false.
    else if ( lmesh%panelID == 6 ) then
      is_panel1to4 = .false.
      s = - 1.0_RP
    end if

    !$omp parallel private(                        &
    !$omp RHOT_, rdens_, u_, v_, w_, wt_,          &
    !$omp Fx, Fy, Fz, LiftDelFlx,                  &
    !$omp DPRES_hyd, GradPhyd_x, GradPhyd_y,       &
    !$omp G11, G12, G22, Rgam2, GsqrtV, RGsqrtV,   &
    !$omp X, Y, twoOVdel2,                         &
    !$omp CORI, ke, ke2D                           )

    !$omp do
    do ke2D = lmesh2D%NeS, lmesh2D%NeE
      X2D(:,ke2d) = tan(lmesh2D%pos_en(:,ke2d,1))
      Y2D(:,ke2d) = tan(lmesh2D%pos_en(:,ke2d,2))
    end do

    !$omp do
    do ke = lmesh%NeS, lmesh%NeE
      !--
      ke2d = lmesh%EMap3Dto2D(ke)
      Rgam2(:) = 1.0_RP / lmesh%gam(:,ke)**2
      G11(:) = lmesh%GIJ(elem%IndexH2Dto3D,ke2d,1,1) * Rgam2(:)
      G12(:) = lmesh%GIJ(elem%IndexH2Dto3D,ke2d,1,2) * Rgam2(:)
      G22(:) = lmesh%GIJ(elem%IndexH2Dto3D,ke2d,2,2) * Rgam2(:)
      GsqrtV(:)  = lmesh%Gsqrt(:,ke) * Rgam2(:) / lmesh%GsqrtH(elem%IndexH2Dto3D,ke2d)
      RGsqrtV(:) = 1.0_RP / GsqrtV(:)

      !--
      RHOT_(:) = P0ovR * ( PRES_hyd(:,ke) * rP0 )**rgamm + DRHOT_(:,ke)
      ! DPRES_(:) = PRES00 * ( Rtot(:,ke) * rP0 * RHOT_(:) )**( CPtot(:,ke) / CVtot(:,ke) ) &
      !           - PRES_hyd(:,ke)
      
      rdens_(:) = 1.0_RP / ( DDENS_(:,ke) + DENS_hyd(:,ke) )
      u_ (:) = MOMX_(:,ke) * rdens_(:)
      v_ (:) = MOMY_(:,ke) * rdens_(:)
      w_ (:) = MOMZ_(:,ke) * rdens_(:)
      wt_(:) = w_(:) * RGsqrtV(:) + lmesh%GI3(:,ke,1) * u_(:) + lmesh%GI3(:,ke,2) * v_(:) 

      X(:) = X2D(elem%IndexH2Dto3D,ke2d)
      Y(:) = Y2D(elem%IndexH2Dto3D,ke2d)
      twoOVdel2(:) = 2.0_RP / ( 1.0_RP + X(:)**2 + Y(:)**2 )

      CORI(:,1) = s * OHM * twoOVdel2(:) * ( - X(:) * Y(:)        * MOMX_(:,ke) + (1.0_RP + Y(:)**2) * MOMY_(:,ke) )
      CORI(:,2) = s * OHM * twoOVdel2(:) * ( - (1.0_RP + X(:)**2) * MOMX_(:,ke) +  X(:) * Y(:)       * MOMY_(:,ke) )
      if ( is_panel1to4 ) then
        CORI(:,1) = s * Y(:) * CORI(:,1)
        CORI(:,2) = s * Y(:) * CORI(:,2)
      end if
      
      !-- Gradient hydrostatic pressure

      DPRES_hyd(:) = PRES_hyd(:,ke) - PRES_hyd_ref(:,ke)

      call sparsemat_matmul(Dx, GsqrtV(:) * DPRES_hyd(:), Fx)
      call sparsemat_matmul(Dz, GsqrtV(:) * lmesh%GI3(:,ke,1) * DPRES_hyd(:), Fz)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux_hyd(:,ke,1), LiftDelFlx)
      GradPhyd_x(:) = lmesh%Escale(:,ke,1,1) * Fx(:) &
                    + lmesh%Escale(:,ke,3,3) * Fz(:) &
                    + LiftDelFlx(:)

      call sparsemat_matmul(Dy, GsqrtV(:) * DPRES_hyd(:), Fy)
      call sparsemat_matmul(Dz, GsqrtV(:) * lmesh%GI3(:,ke,2) * DPRES_hyd(:), Fz)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux_hyd(:,ke,2), LiftDelFlx)
      GradPhyd_y(:) = lmesh%Escale(:,ke,2,2) * Fy(:) &
                    + lmesh%Escale(:,ke,3,3) * Fz(:) &
                    + LiftDelFlx(:)
      
      !-- DENS
      call sparsemat_matmul(Dx, lmesh%Gsqrt(:,ke) * MOMX_(:,ke), Fx)
      call sparsemat_matmul(Dy, lmesh%Gsqrt(:,ke) * MOMY_(:,ke), Fy)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux(:,ke,DENS_VID), LiftDelFlx)

      DENS_dt(:,ke) = - ( &
            lmesh%Escale(:,ke,1,1) * Fx(:)     &
          + lmesh%Escale(:,ke,2,2) * Fy(:)     &
          + LiftDelFlx(:) ) / lmesh%Gsqrt(:,ke)
      
      !-- MOMX
      call sparsemat_matmul(Dx, lmesh%Gsqrt(:,ke) * ( u_ (:) * MOMX_(:,ke) + G11(:) * DPRES_(:,ke) ), Fx)
      call sparsemat_matmul(Dy, lmesh%Gsqrt(:,ke) * ( v_ (:) * MOMX_(:,ke) + G12(:) * DPRES_(:,ke) ), Fy)
      call sparsemat_matmul(Dz, lmesh%Gsqrt(:,ke) * ( wt_(:) * MOMX_(:,ke)                              &
                                                    + ( lmesh%GI3(:,ke,1) * G11(:) + lmesh%GI3(:,ke,2) * G12(:) ) * DPRES_(:,ke) ), Fz)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux(:,ke,MOMX_VID), LiftDelFlx)

      MOMX_dt(:,ke) = &
          - ( lmesh%Escale(:,ke,1,1) * Fx(:)                                     &
            + lmesh%Escale(:,ke,2,2) * Fy(:)                                     &
            + lmesh%Escale(:,ke,3,3) * Fz(:)                                     &
            + LiftDelFlx(:)                   ) / lmesh%Gsqrt(:,ke)              &
          + twoOVdel2(:) * Y(:) *                                                &
            ( - X(:) * Y(:) * u_(:) + (1.0_RP + Y(:)**2) * v_(:) ) * MOMX_(:,ke) &
          - ( G11(:) * GradPhyd_x(:) + G12(:) * GradPhyd_y(:) ) * RGsqrtV(:)     &
          + CORI(:,1)              
      
      !-- MOMY
      call sparsemat_matmul(Dx, lmesh%Gsqrt(:,ke) * ( u_ (:) * MOMY_(:,ke) + G12(:) * DPRES_(:,ke) ), Fx)
      call sparsemat_matmul(Dy, lmesh%Gsqrt(:,ke) * ( v_ (:) * MOMY_(:,ke) + G22(:) * DPRES_(:,ke) ), Fy)
      call sparsemat_matmul(Dz, lmesh%Gsqrt(:,ke) * ( wt_(:) * MOMY_(:,ke)                              &
                                                    + ( lmesh%GI3(:,ke,1) * G12(:) + lmesh%GI3(:,ke,2) * G22(:) ) * DPRES_(:,ke) ), Fz)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux(:,ke,MOMY_VID), LiftDelFlx)

      MOMY_dt(:,ke) = &
            - ( lmesh%Escale(:,ke,1,1) * Fx(:)                                   &
              + lmesh%Escale(:,ke,2,2) * Fy(:)                                   &
              + lmesh%Escale(:,ke,3,3) * Fz(:)                                   &
              + LiftDelFlx(:)                  ) / lmesh%Gsqrt(:,ke)             &
            + twoOVdel2(:) * X(:) *                                              &
              ( (1.0_RP + X(:)**2) * u_(:) - X(:) * Y(:) * v_(:) ) * MOMY_(:,ke) &
            - ( G12(:) * GradPhyd_x(:) + G22(:) * GradPhyd_y(:) ) * RGsqrtV(:)   &
            + CORI(:,2) 
      
      !-- MOMZ
      call sparsemat_matmul(Dx, lmesh%Gsqrt(:,ke) * u_ (:) * MOMZ_(:,ke), Fx)
      call sparsemat_matmul(Dy, lmesh%Gsqrt(:,ke) * v_ (:) * MOMZ_(:,ke), Fy)
      call sparsemat_matmul(Dz, lmesh%Gsqrt(:,ke) * wt_(:) * MOMZ_(:,ke), Fz)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux(:,ke,MOMZ_VID), LiftDelFlx)
      
      MOMZ_dt(:,ke) = &
          - ( lmesh%Escale(:,ke,1,1) * Fx(:)       &
            + lmesh%Escale(:,ke,2,2) * Fy(:)       &
            + lmesh%Escale(:,ke,3,3) * Fz(:)       &
            + LiftDelFlx(:) ) / lmesh%Gsqrt(:,ke)  

      !-- RHOT
      call sparsemat_matmul(Dx, lmesh%Gsqrt(:,ke) * u_(:) * RHOT_(:), Fx)
      call sparsemat_matmul(Dy, lmesh%Gsqrt(:,ke) * v_(:) * RHOT_(:), Fy)
      call sparsemat_matmul(Lift, lmesh%Fscale(:,ke) * del_flux(:,ke,RHOT_VID), LiftDelFlx)
      
      RHOT_dt(:,ke) = &
          - ( lmesh%Escale(:,ke,1,1) * Fx(:)      &
            + lmesh%Escale(:,ke,2,2) * Fy(:)      &
            + LiftDelFlx(:) ) / lmesh%Gsqrt(:,ke)
    end do
    !$omp end parallel
    call PROF_rapend('cal_dyn_tend_interior', 3)

    !- Add the tendencies due to physical processes
    call add_phytend( &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (inout)
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
      DPRES_, PRES_hyd, Rtot, CPtot, lmesh, elem           ) ! (in)

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_asis

!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalhvc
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
    real(RP), intent(in) :: DENS_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMX_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMY_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMZ_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOT_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOH_p (elem%Np,lmesh%NeA)
    
    real(RP) :: Flux(elem%Np,3,5), DFlux(elem%Np,4,5)
    real(RP) :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: RHOT_(elem%Np)
    real(RP) :: RDENS_(elem%Np), GsqrtV(elem%Np), RGsqrtV(elem%Np), RGsqrt(elem%Np)
    real(RP) :: RHOT_tp_(elem%Np)
    real(RP) :: Gsqrt_, GsqrtDPRES_, E11, E22, E33

    real(RP) :: G11(elem%Np), G12(elem%Np), G22(elem%Np), Rgam2(elem%Np)
    real(RP) :: X2D(elem2D%Np,lmesh2D%Ne), Y2D(elem2D%Np,lmesh2D%Ne)
    real(RP) :: X(elem%Np), Y(elem%Np), twoOVdel2(elem%Np)
    real(RP) :: CORI(elem%Np,2)
    logical :: is_panel1to4
    real(RP) :: s

    integer :: ke, ke2d
    integer :: p

    real(RP) :: gamm, rgamm    
    real(RP) :: rP0
    real(RP) :: RovP0, P0ovR
    !------------------------------------------------------------------------

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      del_flux,                                                                & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,                                     & ! (in)
      DPRES_, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot,               & ! (in)
      lmesh%Gsqrt, lmesh%GIJ(:,:,1,1), lmesh%GIJ(:,:,1,2), lmesh%GIJ(:,:,2,2), & ! (in)
      lmesh%GsqrtH, lmesh%gam, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),             & ! (in)    
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),  & ! (in)
      lmesh%vmapM, lmesh%vmapP, elem%IndexH2Dto3D_bnd,                         & ! (in)
      lmesh, elem, lmesh2D, elem2D                                             ) ! (in)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)
    
    !-----
    call PROF_rapstart('cal_dyn_tend_interior', 3)
    gamm  = CPDry / CvDry
    rgamm = CvDry / CpDry
    rP0   = 1.0_RP / PRES00
    RovP0 = Rdry * rP0
    P0ovR = PRES00 / Rdry

    s = 1.0_RP 
    is_panel1to4 = .true.
    if ( lmesh%panelID == 5 ) then
      is_panel1to4 = .false.
    else if ( lmesh%panelID == 6 ) then
      is_panel1to4 = .false.
      s = - 1.0_RP
    end if

    !$omp parallel private( ke, ke2d, p,                  &
    !$omp u_, v_, w_, pt_,                                &
    !$omp CORI, GsqrtDPRES_,                              &
    !$omp RDENS_, RGsqrt, GsqrtV, RGsqrtV, Gsqrt_, Rgam2, &
    !$omp RHOT_tp_,                                       &
    !$omp G11, G12, G22, X, Y, twoOVdel2,                 &
    !$omp E11, E22, E33, DFlux, Flux    )

    !$omp do
    do ke2D = lmesh2D%NeS, lmesh2D%NeE
      X2D(:,ke2d) = tan(lmesh2D%pos_en(:,ke2d,1))
      Y2D(:,ke2d) = tan(lmesh2D%pos_en(:,ke2d,2))
    end do

    !$omp do
    do ke = lmesh%NeS, lmesh%NeE
      !--
      ke2d = lmesh%EMap3Dto2D(ke)
      do p=1, elem%Np
        Rgam2(p) = 1.0_RP / lmesh%gam(p,ke)**2
        G11(p) = lmesh%GIJ(elem%IndexH2Dto3D(p),ke2d,1,1) * Rgam2(p)
        G12(p) = lmesh%GIJ(elem%IndexH2Dto3D(p),ke2d,1,2) * Rgam2(p)
        G22(p) = lmesh%GIJ(elem%IndexH2Dto3D(p),ke2d,2,2) * Rgam2(p)
      end do
      do p=1, elem%Np
        GsqrtV(p)  = lmesh%Gsqrt(p,ke) * Rgam2(p) / lmesh%GsqrtH(elem%IndexH2Dto3D(p),ke2d)
        RGsqrtV(p) = 1.0_RP / GsqrtV(p)
        RGsqrt(p) = 1.0_RP / lmesh%Gsqrt(p,ke)
        RDENS_(p) = 1.0_RP / ( DDENS_(p,ke) + DENS_hyd(p,ke) )
      end do

      ! Tendency of RHOT due to physical processes: RHOT_tp + RHOH_p / (CPtot * EXNER),
      ! where EXNER = PRES / (Rtot * RHOT) (because CPtot - CVtot = Rtot).
      ! It is computed in a separate loop so that the loops are software-pipelined.
      do p=1, elem%Np
        RHOT_tp_(p) = RHOT_tp(p,ke) &
          + RHOH_p(p,ke) * Rtot(p,ke) * ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) &
            / ( CPtot(p,ke) * ( PRES_hyd(p,ke) + DPRES_(p,ke) ) )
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

        Flux(p,1,MOMX_VID) = Flux(p,1,DENS_VID) * u_ + G11(p) * GsqrtDPRES_
        Flux(p,2,MOMX_VID) = Flux(p,2,DENS_VID) * u_ + G12(p) * GsqrtDPRES_
        Flux(p,3,MOMX_VID) = Flux(p,3,DENS_VID) * u_ + GsqrtDPRES_ * ( G11(p) * lmesh%GI3(p,ke,1) + G12(p) * lmesh%GI3(p,ke,2) ) 

        Flux(p,1,MOMY_VID) = Flux(p,1,DENS_VID) * v_ + G12(p) * GsqrtDPRES_
        Flux(p,2,MOMY_VID) = Flux(p,2,DENS_VID) * v_ + G22(p) * GsqrtDPRES_ 
        Flux(p,3,MOMY_VID) = Flux(p,3,DENS_VID) * v_ + GsqrtDPRES_ * ( G12(p) * lmesh%GI3(p,ke,1) + G22(p) * lmesh%GI3(p,ke,2) ) 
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
            + DFlux(p,4,DENS_VID) ) * RGsqrt(p) &
            + DENS_tp(p,ke)
          
        RHOT_dt(p,ke) = - ( &
              E11 * DFlux(p,1,RHOT_VID)    &
            + E22 * DFlux(p,2,RHOT_VID)    &
            + DFlux(p,4,RHOT_VID) ) * RGsqrt(p) &
            + RHOT_tp_(p)
      end do

      do p=1, elem%Np
        E11 = lmesh%Escale(p,ke,1,1)
        E22 = lmesh%Escale(p,ke,2,2)
        E33 = lmesh%Escale(p,ke,3,3)
            
        MOMZ_dt(p,ke) = - ( &
              E11 * DFlux(p,1,MOMZ_VID)     &
            + E22 * DFlux(p,2,MOMZ_VID)     &
            + E33 * DFlux(p,3,MOMZ_VID)     &
            + DFlux(p,4,MOMZ_VID) ) * RGsqrt(p) &
            + MOMZ_tp(p,ke)
      end do

      !--
      do p=1, elem%Np
        X(p) = X2D(elem%IndexH2Dto3D(p),ke2d)
        Y(p) = Y2D(elem%IndexH2Dto3D(p),ke2d)
        twoOVdel2(p) = 2.0_RP / ( 1.0_RP + X(p)**2 + Y(p)**2 )
      end do

      do p=1, elem%Np
        CORI(p,1) = s * OHM * twoOVdel2(p) * ( - X(p) * Y(p)          * MOMX_(p,ke) + ( 1.0_RP + Y(p)**2 ) * MOMY_(p,ke) )
        CORI(p,2) = s * OHM * twoOVdel2(p) * ( - ( 1.0_RP + X(p)**2 ) * MOMX_(p,ke) +  X(p) * Y(p)         * MOMY_(p,ke) )
      end do
      if ( is_panel1to4 ) then
        do p=1, elem%Np
          CORI(p,1) = s * Y(p) * CORI(p,1)
          CORI(p,2) = s * Y(p) * CORI(p,2)
        end do
      end if

      do p=1, elem%Np
        u_ = MOMX_(p,ke) * RDENS_(p)
        v_ = MOMY_(p,ke) * RDENS_(p)

        MOMX_dt(p,ke) = - ( G11(p) * DPhydDx(p,ke) + G12(p) * DPhydDy(p,ke) ) &
                        - twoOVdel2(p) * Y(p) *                                            &
                          ( X(p) * Y(p) * u_ - (1.0_RP + Y(p)**2) * v_ ) * MOMX_(p,ke)     &    
                        + CORI(p,1)
        
        MOMY_dt(p,ke) = - ( G12(p) * DPhydDx(p,ke) + G22(p) * DPhydDy(p,ke) ) &
                        - twoOVdel2(p) * X(p) *                                            &
                          ( - (1.0_RP + X(p)**2) * u_ + X(p) * Y(p) * v_ ) * MOMY_(p,ke)   &
                        + CORI(p,2)
      end do

      do p=1, elem%Np
        E11 = lmesh%Escale(p,ke,1,1)
        E22 = lmesh%Escale(p,ke,2,2)
        E33 = lmesh%Escale(p,ke,3,3)
  
        MOMX_dt(p,ke) = MOMX_dt(p,ke) - ( &
              E11 * DFlux(p,1,MOMX_VID)    &
            + E22 * DFlux(p,2,MOMX_VID)    &
            + E33 * DFlux(p,3,MOMX_VID)    &
            + DFlux(p,4,MOMX_VID) ) * RGsqrt(p) &
            + MOMX_tp(p,ke)
        
        MOMY_dt(p,ke) = MOMY_dt(p,ke) - ( &
              E11 * DFlux(p,1,MOMY_VID)    &
            + E22 * DFlux(p,2,MOMY_VID)    &
            + E33 * DFlux(p,3,MOMY_VID)    &
            + DFlux(p,4,MOMY_VID) ) * RGsqrt(p) &
            + MOMY_tp(p,ke)
      end do
    end do
    !$omp end parallel
    call PROF_rapend('cal_dyn_tend_interior', 3)

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend

!OCL SERIAL  
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi_asis( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,             & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DENS_hyd, PRES_hyd, THERM_hyd, & ! (in)
    DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_,                & ! (in)
    Rtot, CVtot, CPtot,                                      & ! (in)
    element3D_operation, Dz, Lift,                           & ! (in)
    vi_store,                                                & ! (inout)
    impl_fac, dt,                                            & ! (in)
    lmesh, elem, lmesh2D, elem2D                             ) ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      vi_eval_Ax => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax,                         &
      vi_eval_Ax_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv,                   &
      vi_construct_matbnd => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd,       &
      vi_construct_matbnd_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd_uv, &
      VI_use_lapack_flag
    use scale_linalgebra, only: linalgebra_SolveLinEq_BndMat
  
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

    real(RP) :: PROG_VARS (elem%Np,lmesh%NeZ,PRGVAR_NUM,lmesh%NeX*lmesh%NeY)
    real(RP) :: PROG_VARS0(elem%Np,lmesh%NeZ,PRGVAR_NUM,lmesh%NeX*lmesh%NeY)
    real(RP) :: b1D(3,elem%Nnode_v,lmesh%NeZ,elem%Nnode_h1D**2,lmesh%NeX*lmesh%NeY)
    integer :: ipiv(elem%Nnode_v*3*lmesh%NeZ,elem%Nnode_h1D**2)
    real(RP) :: b1D_uv(elem%Nnode_v,lmesh%NeZ,2,elem%Nnode_h1D**2,lmesh%NeX*lmesh%NeY)
    integer :: ipiv_uv(elem%Nnode_v*1*lmesh%NeZ,elem%Nnode_h1D**2)
    real(RP) :: alph(elem%NfpTot,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: Rtot_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: CPtot_ov_CVtot(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: DENS_hyd_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: PRES_hyd_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: GnnM_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: G13_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: G23_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: GsqrtV_z(elem%Np,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    real(RP) :: nz(elem%NfpTot,lmesh%NeZ,lmesh%NeX*lmesh%NeY)
    integer :: vmapM(elem%NfpTot,lmesh%NeZ)
    integer :: vmapP(elem%NfpTot,lmesh%NeZ)
    integer :: ColMask(elem%Nnode_v)
    integer :: ke_xy, ke_z, ke, ke2D, v
    integer :: itr_nlin
    integer :: kl, ku, nz_1D
    integer :: kl_uv, ku_uv, nz_1D_uv
    integer :: ij
    logical :: is_converged

    real(RP), allocatable :: PmatBnd(:,:,:)
    real(RP), allocatable :: PmatBnd_uv(:,:,:)
    integer :: info, info_uv
    !------------------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_prep', 3)

    nz_1D = elem%Nnode_v * 3 * lmesh%NeZ
    kl = ( elem%Nnode_v + 1 ) * 3 - 1
    ku = kl
    nz_1D_uv = elem%Nnode_v * 1 * lmesh%NeZ
    kl_uv = elem%Nnode_v
    ku_uv = kl_uv
    allocate( PmatBnd   (2*kl+ku+1,nz_1D,elem%Nnode_h1D**2) )
    allocate( PmatBnd_uv(2*kl_uv+ku_uv+1,nz_1D_uv,elem%Nnode_h1D**2) )

    call lmesh%GetVmapZ1D( vmapM, vmapP ) ! (out)

    !-
    
    !$omp parallel private( ke_xy, ke_z, ke, ke2D )
    !$omp do collapse(2)
    do ke_xy=1, lmesh%NeX*lmesh%NeY
    do ke_z=1, lmesh%NeZ
      ke = ke_xy + (ke_z-1)*lmesh%NeX*lmesh%NeY
      ke2D = lmesh%EMap3Dto2D(ke)

      PROG_VARS(:,ke_z,DENS_VID,ke_xy) = DDENS0_(:,ke)
      PROG_VARS(:,ke_z,MOMX_VID,ke_xy) = MOMX0_ (:,ke)
      PROG_VARS(:,ke_z,MOMY_VID,ke_xy) = MOMY0_ (:,ke)
      PROG_VARS(:,ke_z,MOMZ_VID,ke_xy) = MOMZ0_ (:,ke)
      PROG_VARS(:,ke_z,RHOT_VID,ke_xy) = DRHOT0_(:,ke)

      DENS_hyd_z(:,ke_z,ke_xy) = DENS_hyd(:,ke)
      PRES_hyd_z(:,ke_z,ke_xy) = PRES_hyd(:,ke)

      Rtot_z(:,ke_z,ke_xy) = Rtot(:,ke)
      CPtot_ov_CVtot(:,ke_z,ke_xy) = CPtot(:,ke) / CVtot(:,ke)
      
      nz(:,ke_z,ke_xy) = lmesh%normal_fn(:,ke,3)
      G13_z   (:,ke_z,ke_xy) = lmesh%GI3(:,ke,1)
      G23_z   (:,ke_z,ke_xy) = lmesh%GI3(:,ke,2)
      GsqrtV_z(:,ke_z,ke_xy) = lmesh%Gsqrt(:,ke) / lmesh%GsqrtH(elem%IndexH2Dto3D,ke2D)

      GnnM_z(:,ke_z,ke_xy) = ( &
          1.0_RP / GsqrtV_z(:,ke_z,ke_xy)**2                                                    &
        + G13_z(:,ke_z,ke_xy) * ( lmesh%GIJ(elem%IndexH2Dto3D,ke2D,1,1) * G13_z(:,ke_z,ke_xy)   &
                                + lmesh%GIJ(elem%IndexH2Dto3D,ke2D,1,2) * G23_z(:,ke_z,ke_xy) ) &
        + G23_z(:,ke_z,ke_xy) * ( lmesh%GIJ(elem%IndexH2Dto3D,ke2D,1,2) * G13_z(:,ke_z,ke_xy)   &
                                + lmesh%GIJ(elem%IndexH2Dto3D,ke2D,2,2) * G23_z(:,ke_z,ke_xy) ) )
    end do
    end do
    !$omp end do
    !$omp workshare
    PROG_VARS0 (:,:,:,:) = PROG_VARS(:,:,:,:)
    !$omp end workshare
    !$omp end parallel
      
    call PROF_rapend( 'hevi_cal_vi_prep', 3)

    !--

    if ( abs(impl_fac) > 0.0_RP ) then
      call PROF_rapstart( 'hevi_cal_vi_itr', 3)

      ! G = (q^n+1 - q^n*) + impl_fac * A(q^n+1) = 0
      ! dG/dq^n+1 del[q] = - G(q^n*)
      do itr_nlin = 1, 1
        call PROF_rapstart( 'hevi_cal_vi_ax_uv', 3)

        call vi_eval_Ax_uv( &
          MOMX_dt(:,:), MOMY_dt(:,:), alph(:,:,:),        & ! (out)
          PROG_VARS, PROG_VARS0,                          & ! (in)
          DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,            & ! (in)
          DENS_hyd_z, PRES_hyd_z,                         & ! (in)
          Rtot_z, CPtot_ov_CVtot,                         & ! (in)
          Dz, Lift, IntrpMat_VPOrdM1,                     & ! (in)
          GnnM_z, G13_z, G23_z, GsqrtV_z,                 & ! (in)
          impl_fac, dt,                                   & ! (in) 
          lmesh, elem, nz, vmapM, vmapP,                  & ! (in)
          b1D_uv(:,:,:,:,:)                               ) ! (out)

        call PROF_rapend( 'hevi_cal_vi_ax_uv', 3)

        do ke_xy=1, lmesh%NeX * lmesh%NeY
          call PROF_rapstart( 'hevi_cal_vi_matbnd_uv', 3)

          call vi_construct_matbnd_uv( PmatBnd_uv(:,:,:),              & ! (out)
            kl_uv, ku_uv, nz_1D_uv,                                    & ! (in)
            PROG_VARS(:,:,:,ke_xy),                                    & ! (in)
            DENS_hyd_z(:,:,ke_xy), PRES_hyd_z(:,:,ke_xy),              & ! (in)
            G13_z(:,:,ke_xy), G23_z(:,:,ke_xy), GsqrtV_z(:,:,ke_xy),   & ! (in)
            alph(:,:,ke_xy),                                           & ! (in)
            Rtot_z(:,:,ke_xy), CPtot_ov_CVtot(:,:,ke_xy),              & ! (in)
            Dz, Lift, IntrpMat_VPOrdM1,                                & ! (in)
            impl_fac, dt,                                              & ! (in)
            lmesh, elem, nz(:,:,ke_xy), vmapM, vmapP, ke_xy, 1         ) ! (in)

          call PROF_rapend( 'hevi_cal_vi_matbnd_uv', 3)
          
          call PROF_rapstart( 'hevi_cal_vi_lin_uv', 3)
          !$omp parallel private(ij, v, ke_z, info_uv, ColMask)
          !$omp do
          do ij=1, elem%Nnode_h1D**2
            call linalgebra_SolveLinEq_BndMat( PmatBnd_uv(:,:,ij), b1D_uv(:,:,:,ij,ke_xy), ipiv_uv(:,ij), nz_1D_uv, kl_uv, ku_uv, 2, VI_use_lapack_flag )

            ColMask(:) = elem%Colmask(:,ij)
            do ke_z=1, lmesh%NeZ
              PROG_VARS(ColMask(:),ke_z,MOMX_VID,ke_xy) = PROG_VARS(Colmask(:),ke_z,MOMX_VID,ke_xy) + b1D_uv(:,ke_z,1,ij,ke_xy)
              PROG_VARS(ColMask(:),ke_z,MOMY_VID,ke_xy) = PROG_VARS(Colmask(:),ke_z,MOMY_VID,ke_xy) + b1D_uv(:,ke_z,2,ij,ke_xy)
            end do
          end do ! for ij
         !$omp end do
         !$omp end parallel
          call PROF_rapend( 'hevi_cal_vi_lin_uv', 3)
        end do ! for ke_xy

        call PROF_rapstart( 'hevi_cal_vi_ax', 3)
        call vi_eval_Ax( &
          DENS_dt(:,:), MOMZ_dt(:,:), RHOT_dt(:,:),                             & ! (out, dummy) 
          alph(:,:,:),                                                          & ! (in)
          PROG_VARS, PROG_VARS0,                                                & ! (in)
          DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,                                  & ! (in)
          DENS_hyd_z, PRES_hyd_z,                                               & ! (in)
          Rtot_z, CPtot_ov_CVtot,                                               & ! (in)
          Dz, Lift, IntrpMat_VPOrdM1,                                           & ! (in)
          GnnM_z, G13_z, G23_z, GsqrtV_z,                                       & ! (in)
          impl_fac, dt,                                                         & ! (in) 
          lmesh, elem, nz, vmapM, vmapP,                                        & ! (in)
          b1D(:,:,:,:,:)                                                        ) ! (out)
        call PROF_rapend( 'hevi_cal_vi_ax', 3)

        do ke_xy=1, lmesh%NeX * lmesh%NeY
          call PROF_rapstart( 'hevi_cal_vi_matbnd', 3)
          call vi_construct_matbnd( PmatBnd(:,:,:),                    & ! (out)
            kl, ku, nz_1D,                                             & ! (in)
            PROG_VARS(:,:,:,ke_xy),                                    & ! (in)
            DENS_hyd_z(:,:,ke_xy), PRES_hyd_z(:,:,ke_xy),              & ! (in)
            G13_z(:,:,ke_xy), G23_z(:,:,ke_xy), GsqrtV_z(:,:,ke_xy),   & ! (in)
            alph(:,:,ke_xy),                                           & ! (in)
            Rtot_z(:,:,ke_xy), CPtot_ov_CVtot(:,:,ke_xy),              & ! (in)
            Dz, Lift, IntrpMat_VPOrdM1,                                & ! (in)
            impl_fac, dt,                                              & ! (in)
            lmesh, elem, nz(:,:,ke_xy), vmapM, vmapP, ke_xy, 1         ) ! (in)

          call PROF_rapend( 'hevi_cal_vi_matbnd', 3)
          
          call PROF_rapstart( 'hevi_cal_vi_lin', 3)
          !$omp parallel private(ij, v, ke_z, info, ColMask)
          !$omp do
          do ij=1, elem%Nnode_h1D**2
            call linalgebra_SolveLinEq_BndMat( PmatBnd(:,:,ij), b1D(:,:,:,ij,ke_xy), ipiv(:,ij), nz_1D, kl, ku, 1, VI_use_lapack_flag )

            ColMask(:) = elem%Colmask(:,ij)
            do ke_z=1, lmesh%NeZ
              PROG_VARS(ColMask(:),ke_z,DENS_VID,ke_xy) = PROG_VARS(Colmask(:),ke_z,DENS_VID,ke_xy) + b1D(1,:,ke_z,ij,ke_xy)
              PROG_VARS(ColMask(:),ke_z,MOMZ_VID,ke_xy) = PROG_VARS(Colmask(:),ke_z,MOMZ_VID,ke_xy) + b1D(2,:,ke_z,ij,ke_xy)
              PROG_VARS(ColMask(:),ke_z,RHOT_VID,ke_xy) = PROG_VARS(Colmask(:),ke_z,RHOT_VID,ke_xy) + b1D(3,:,ke_z,ij,ke_xy)
            end do
          end do ! for ij
         !$omp end do
         !$omp end parallel          
        call PROF_rapend( 'hevi_cal_vi_lin', 3)

        end do ! for ke_xy
      end do ! itr nlin

      call PROF_rapend( 'hevi_cal_vi_itr', 3)
    end if

    call PROF_rapstart( 'hevi_cal_vi_retrun_var', 3)
    if ( abs(impl_fac) > 0.0_RP) then
      !$omp parallel do collapse(2) private(ke_xy, ke_z, ke)
      do ke_xy=1, lmesh%NeX * lmesh%NeY
      do ke_z=1, lmesh%NeZ
        ke = ke_xy + (ke_z-1)*lmesh%NeX*lmesh%NeY
        DENS_dt(:,ke) = ( PROG_VARS(:,ke_z,DENS_VID,ke_xy) - DDENS_(:,ke) ) / impl_fac
        MOMX_dt(:,ke) = ( PROG_VARS(:,ke_z,MOMX_VID,ke_xy) - MOMX_ (:,ke) ) / impl_fac
        MOMY_dt(:,ke) = ( PROG_VARS(:,ke_z,MOMY_VID,ke_xy) - MOMY_ (:,ke) ) / impl_fac
        MOMZ_dt(:,ke) = ( PROG_VARS(:,ke_z,MOMZ_VID,ke_xy) - MOMZ_ (:,ke) ) / impl_fac
        RHOT_dt(:,ke) = ( PROG_VARS(:,ke_z,RHOT_VID,ke_xy) - DRHOT_(:,ke) ) / impl_fac
      end do
      end do
    else
      call vi_eval_ax_uv( & 
        MOMX_dt(:,:), MOMY_dt(:,:),                                           & ! (out) 
        alph(:,:,:),                                                          & ! (out, dummy)
        PROG_VARS, PROG_VARS0,                                                & ! (in)
        DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,                                  & ! (in)
        DENS_hyd_z, PRES_hyd_z,                                               & ! (in)
        Rtot_z, CPtot_ov_CVtot,                                               & ! (in)
        Dz, Lift, IntrpMat_VPOrdM1,                                           & ! (in)
        GnnM_z, G13_z, G23_z, GsqrtV_z,                                       & ! (in)
        impl_fac, dt,                                                         & ! (in) 
        lmesh, elem, nz, vmapM, vmapP                                         ) ! (in)

      call vi_eval_Ax( & 
        DENS_dt(:,:), MOMZ_dt(:,:), RHOT_dt(:,:), & ! (out) 
        alph(:,:,:),                                                          & ! (in, dummy)
        PROG_VARS, PROG_VARS0,                                                & ! (in)
        DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,                                  & ! (in)
        DENS_hyd_z, PRES_hyd_z,                                               & ! (in)
        Rtot_z, CPtot_ov_CVtot,                                               & ! (in)
        Dz, Lift, IntrpMat_VPOrdM1,                                           & ! (in)
        GnnM_z, G13_z, G23_z, GsqrtV_z,                                       & ! (in)
        impl_fac, dt,                                                         & ! (in) 
        lmesh, elem, nz, vmapM, vmapP                                         ) ! (in)
    end if
    call PROF_rapend( 'hevi_cal_vi_retrun_var', 3)
    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi_asis

!OCL SERIAL  
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi( &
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
      vi_solve_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv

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

    real(RP) :: PROG_VARS (elem%Np,lmesh%NeX*lmesh%NeY,lmesh%NeZ,PRGVAR_NUM)
    real(RP) :: PROG_VARS0(elem%Np,lmesh%NeX*lmesh%NeY,lmesh%NeZ,PRGVAR_NUM)
    real(RP), pointer, contiguous :: alph(:,:)  ! penalty coefficient of the vertical flux (in the store)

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

    ! quantities stored within a step for the reuse in the later calls (if VI_reuse_lu_flag)
    store => vi_store%Get_store_lc( lmesh%lcdomID )
    alph  => store%alph%alph  ! computed (or reused) in vi_eval_Ax_uv

    call atm_dyn_dgm_hevi_common_linalgebra_get_param( im, jm, & ! (out)
      elem%Nnode_h1D ) ! (in)
    
    !-
    !$omp parallel private( ke_xy, ke_z, ke )
    !$omp do collapse(2)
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
    !$omp end do
    !$omp workshare
    PROG_VARS0 (:,:,:,:) = PROG_VARS(:,:,:,:)
    !$omp end workshare
    !$omp end parallel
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
          MOMX_dt(:,:), MOMY_dt(:,:),                   & ! (out)
          PROG_VARS, PROG_VARS0,                        & ! (in)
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
        ! If the stored LU factors are used in vi_solve, the matrix inputs are not needed
        call vi_eval_Ax( &
          DENS_dt(:,:), MOMZ_dt(:,:), RHOT_dt(:,:),                    & ! (out) 
          alph(:,:),                                                   & ! (in)
          PROG_VARS, DDENS_, MOMZ_, DRHOT_,                            & ! (in)
          DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot, GsqrtV,   & ! (in)
          impl_fac, lmesh, elem, vmapM, vmapP,                         & ! (in)
          element3D_operation,                                         & ! (in)
          im, jm,                                                      & ! (in)
          b, WT, POT, DPDRHOT,                                         & ! (out)
          cal_mat=.not. store%var3%reusable( impl_fac )                ) ! (in)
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
        MOMX_dt(:,:), MOMY_dt(:,:),                   & ! (out)
        PROG_VARS, PROG_VARS0,                        & ! (in)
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
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi  

  !> Time-independent geometric quantities for cal_vi of the local mesh lmesh
  !! (computed at the first call; GsqrtV = Gsqrt / ( gam**2 * GsqrtH ) in the global model)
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
          geom%GsqrtV(p,ke) = lmesh%Gsqrt(p,ke) / ( lmesh%gam(p,ke)**2 * lmesh%GsqrtH(elem%IndexH2Dto3D(p),ke2D) )
        end do
      end do
      geom%initialized = .true.
    end if
    return
  end function get_vi_geom
end module scale_atm_dyn_dgm_globalnonhydro3d_rhot_hevi
