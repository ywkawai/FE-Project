!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Global nonhydrostatic model / HEVI
!!
!! @par Description
!!      HEVI DGM scheme for Global Atmospheric Dynamical process (GPU version).
!!      The governing equations is a fully compressible nonhydrostatic equations,
!!      which consist of mass, momentum, and thermodynamics (density * potential temperature conservation) equations.
!!      Only the shallow atmosphere is supported.
!!
!!      This module provides the explicit part. The implicit part is the same as that of the regional model,
!!      and atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi_gpu is used.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_prof

  use scale_sparsemat
  use scale_element_base, only: &
    ElementBase2D, ElementBase3D
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_localmesh_2d, only: LocalMesh2D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D

  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    DENS_VID => PRGVAR_DDENS_ID, RHOT_VID => PRGVAR_DRHOT_ID, &
    MOMX_VID => PRGVAR_MOMX_ID, MOMY_VID => PRGVAR_MOMY_ID,   &
    MOMZ_VID => PRGVAR_MOMZ_ID,                               &
    PRGVAR_NUM

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu_Init
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu_Final
  public :: atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_gpu

contains
  !> Initialize the module. The quantities of the implicit solver on the device are managed by the module of the regional model.
!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu_Init( mesh )
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init
    implicit none
    class(MeshBase3D), intent(in) :: mesh
    !--------------------------------------------

    call atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init( mesh )

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu_Init

!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu_Final()
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Final
    implicit none
    !--------------------------------------------

    call atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Final()

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu_Final

  !-------------------------------

  !> Calculate the tendencies with the explicit part (shallow atmosphere)
!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_gpu, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalhvc_gpu
    use scale_element_operation_gpu_driver, only: &
      ElementOperationGPUDriver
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
    real(RP), intent(in)  :: Rtot (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CVtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CPtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DPhydDx(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DPhydDy(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DENS_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMX_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMY_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMZ_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOT_tp(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOH_p (elem%Np,lmesh%NeA)

    type(ElementOperationGPUDriver) :: element3D_operation_driver
    real(RP) :: tend_tmp(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP) :: Flux2D(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne,2)
    real(RP) :: FluxZ_store(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP) :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    !------------------------------------------------------------------------

    call element3D_operation_driver%Init( element3D_operation )

    !$acc data present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,    &
    !$acc              DENS_hyd,PRES_hyd,THERM_hyd,               &
    !$acc              CORIOLIS,Rtot,CVtot,CPtot,DPhydDx,DPhydDy, &
    !$acc              DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, lmesh,elem) &
    !$acc      create(del_flux,Flux2D,FluxZ_store,tend_tmp)

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      del_flux,                                                                & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,                             & ! (in)
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot,                       & ! (in)
      lmesh%Gsqrt, lmesh%GIJ(:,:,1,1), lmesh%GIJ(:,:,1,2), lmesh%GIJ(:,:,2,2), & ! (in)
      lmesh%GsqrtH, lmesh%gam, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),             & ! (in)
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),  & ! (in)
      lmesh%vmapM, lmesh%vmapP, elem%IndexH2Dto3D_bnd,                         & ! (in)
      lmesh, elem, lmesh2D, elem2D                                             ) ! (in)
    !$acc wait(1)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)

    !-----
    call PROF_rapstart('cal_dyn_tend_interior', 3)
    call atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_interior_gpu( &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                         & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,               & ! (in)
      DENS_hyd, THERM_hyd, DPhydDx, DPhydDy,                               & ! (in)
      lmesh%Gsqrt,lmesh%GsqrtH,lmesh%GI3(:,:,1),lmesh%GI3(:,:,2),          & ! (in)
      lmesh%Escale(:,:,1,1), lmesh%Escale(:,:,2,2), lmesh%Escale(:,:,3,3), & ! (in)
      lmesh2D%pos_en(:,:,1), lmesh2D%pos_en(:,:,2),                        & ! (in)
      Flux2D, FluxZ_store, tend_tmp,                                       & ! (out)
      element3D_operation_driver, lmesh%EMap3Dto2D, lmesh, elem,           & ! (in)
      lmesh%NeS, lmesh%NeE, lmesh%NeA, elem%Nnode_h1D, elem%Nnode_v        ) ! (in)
    !$acc wait(1)
    call PROF_rapend('cal_dyn_tend_interior', 3)

    !$acc end data

    call element3D_operation_driver%Final()

    !- Add the tendencies due to physical processes
    call add_phytend( &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (inout)
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
      DPRES_, PRES_hyd, Rtot, CPtot, lmesh, elem           ) ! (in)

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_gpu

!-- private ------------------------------

!OCL SERIAL
  subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_interior_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,           & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux, & ! (in)
    DENS_hyd, THERM_hyd, DPhydDx, DPhydDy,                 & ! (in)
    Gsqrt, GsqrtH, G13, G23, E11, E22, E33,                & ! (in)
    alph2D, beta2D,                                        & ! (in)
    Flux2D, FluxZ_store, tend_tmp,                         & ! (out)
    element3D_operation_driver, EMap3Dto2D, lmesh, elem,   & ! (in)
    NeS, NeE, NeA, Nnode_h1D, Nnode_v                      ) ! (in)
    use scale_const, only: &
      OHM => CONST_OHM
    use scale_element_operation_gpu_driver, only: &
      ElementOperationGPUDriver, &
      DivVar5 => ElementOperationGPU_DivVar5
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: NeS, NeE, NeA
    integer, intent(in) :: Nnode_h1D, Nnode_v
    real(RP), intent(out) :: DENS_dt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(out) :: MOMX_dt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(out) :: MOMY_dt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(out) :: MOMZ_dt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(out) :: RHOT_dt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DDENS_(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: MOMX_(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: MOMY_(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: MOMZ_(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DRHOT_(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DPRES_(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    real(RP), intent(in)  :: DENS_hyd(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: THERM_hyd(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DPhydDx(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DPhydDy(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: Gsqrt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: GsqrtH(Nnode_h1D**2,lmesh%Ne2D)
    real(RP), intent(in) :: G13(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in) :: G23(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: E11(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    real(RP), intent(in)  :: E22(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    real(RP), intent(in)  :: E33(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    real(RP), intent(in)  :: alph2D(Nnode_h1D**2,lmesh%Ne2D)
    real(RP), intent(in)  :: beta2D(Nnode_h1D**2,lmesh%Ne2D)
    real(RP), intent(out) :: Flux2D(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne,2)
    real(RP), intent(out) :: FluxZ_store(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP), intent(out) :: tend_tmp(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    type(ElementOperationGPUDriver), intent(in) :: element3D_operation_driver
    integer, intent(in) :: EMap3Dto2D(lmesh%Ne)

    integer :: ke, ke2D
    integer :: ph, pz

    real(RP) :: mflxX, mflxY, mflxZ
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: cor_x, cor_y
    real(RP) :: RDENS_, RGsqrtV
    real(RP) :: Gsqrt_, GsqrtDPRES_

    real(RP) :: G11, G12, G22
    real(RP) :: X, Y
    real(RP) :: twoOVdel2

    real(RP) :: s
    logical :: is_panel1to4
    !----------------------------

    s = 1.0_RP
    is_panel1to4 = .true.
    if ( lmesh%panelID == 5 ) then
      is_panel1to4 = .false.
    else if ( lmesh%panelID == 6 ) then
      is_panel1to4 = .false.
      s = - 1.0_RP
    end if

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,DENS_hyd,THERM_hyd,Flux2D,FluxZ_store, EMap3Dto2D) async(1)
    do ke = NeS, NeE
    do pz=1, Nnode_v
      ke2d = EMap3Dto2D(ke)

      !$acc loop vector
      do ph=1, Nnode_h1D**2
        Gsqrt_ = Gsqrt(ph,pz,ke)
        RGsqrtV = GsqrtH(ph,ke2d) / Gsqrt_
        RDENS_  = 1.0_RP / ( DDENS_(ph,pz,ke) + DENS_hyd(ph,pz,ke) )

        G11 = lmesh%GIJ(ph,ke2d,1,1)
        G12 = lmesh%GIJ(ph,ke2d,1,2)
        G22 = lmesh%GIJ(ph,ke2d,2,2)

        !-
        mflxX = Gsqrt_ * MOMX_(ph,pz,ke)
        mflxY = Gsqrt_ * MOMY_(ph,pz,ke)
        mflxZ = Gsqrt_ * ( &
            MOMZ_(ph,pz,ke) * RGsqrtV        &
          + G13(ph,pz,ke) * MOMX_(ph,pz,ke) &
          + G23(ph,pz,ke) * MOMY_(ph,pz,ke) )

        Flux2D(ph,DENS_VID,pz,ke,1) = mflxX
        Flux2D(ph,DENS_VID,pz,ke,2) = mflxY
        FluxZ_store(ph,DENS_VID,pz,ke) = 0.0_RP ! treated implicitly

        !-
        pt_ = ( THERM_hyd(ph,pz,ke) + DRHOT_(ph,pz,ke) ) * RDENS_

        Flux2D(ph,RHOT_VID,pz,ke,1) = mflxX * pt_
        Flux2D(ph,RHOT_VID,pz,ke,2) = mflxY * pt_
        FluxZ_store(ph,RHOT_VID,pz,ke) = 0.0_RP ! treated implicitly

        !-
        GsqrtDPRES_ = Gsqrt_ * DPRES_(ph,pz,ke)
        w_ = MOMZ_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMZ_VID,pz,ke,1) = mflxX * w_
        Flux2D(ph,MOMZ_VID,pz,ke,2) = mflxY * w_
        FluxZ_store(ph,MOMZ_VID,pz,ke) = mflxZ * w_ ! the pressure term is treated implicitly

        !-
        u_ = MOMX_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMX_VID,pz,ke,1) = mflxX * u_ + G11 * GsqrtDPRES_
        Flux2D(ph,MOMX_VID,pz,ke,2) = mflxY * u_ + G12 * GsqrtDPRES_
        FluxZ_store(ph,MOMX_VID,pz,ke) = mflxZ * u_ + GsqrtDPRES_ * ( G11 * G13(ph,pz,ke) + G12 * G23(ph,pz,ke) )

        v_ = MOMY_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMY_VID,pz,ke,1) = mflxX * v_ + G12 * GsqrtDPRES_
        Flux2D(ph,MOMY_VID,pz,ke,2) = mflxY * v_ + G22 * GsqrtDPRES_
        FluxZ_store(ph,MOMY_VID,pz,ke) = mflxZ * v_ + GsqrtDPRES_ * ( G12 * G13(ph,pz,ke) + G22 * G23(ph,pz,ke) )
      end do
    end do
    end do

    call DivVar5( element3D_operation_driver, Flux2D(:,:,:,:,1), Flux2D(:,:,:,:,2), FluxZ_store, del_flux, &
      E11, E22, E33, Gsqrt, lmesh%Ne, tend_tmp )

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, DPhydDx,DPhydDy, tend_tmp, EMap3Dto2D) async(1)
    do ke = NeS, NeE
    do pz=1, Nnode_v
      ke2d = EMap3Dto2D(ke)
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        DENS_dt(ph,pz,ke) = - tend_tmp(ph,DENS_VID,pz,ke)
        RHOT_dt(ph,pz,ke) = - tend_tmp(ph,RHOT_VID,pz,ke)
        MOMZ_dt(ph,pz,ke) = - tend_tmp(ph,MOMZ_VID,pz,ke) ! the buoyancy term is treated implicitly
      end do
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        !-
        X = tan(alph2D(ph,ke2d))
        Y = tan(beta2D(ph,ke2d))
        twoOVdel2 = 2.0_RP / ( 1.0_RP + X**2 + Y**2 )

        cor_x = s * OHM * twoOVdel2 * ( - X * Y             * MOMX_(ph,pz,ke) + ( 1.0_RP + Y**2 ) * MOMY_(ph,pz,ke) )
        cor_y = s * OHM * twoOVdel2 * ( - ( 1.0_RP + X**2 ) * MOMX_(ph,pz,ke) + X * Y             * MOMY_(ph,pz,ke) )
        if ( is_panel1to4 ) then
          cor_x = s * Y * cor_x
          cor_y = s * Y * cor_y
        end if

        G11 = lmesh%GIJ(ph,ke2d,1,1)
        G12 = lmesh%GIJ(ph,ke2d,1,2)
        G22 = lmesh%GIJ(ph,ke2d,2,2)

        RDENS_  = 1.0_RP / ( DDENS_(ph,pz,ke) + DENS_hyd(ph,pz,ke) )
        u_ = MOMX_(ph,pz,ke) * RDENS_
        v_ = MOMY_(ph,pz,ke) * RDENS_

        MOMX_dt(ph,pz,ke) = - tend_tmp(ph,MOMX_VID,pz,ke) &
                          - ( G11 * DPhydDx(ph,pz,ke) + G12 * DPhydDy(ph,pz,ke) )     &
                          - twoOVdel2 * Y *                                           &
                            ( X * Y * u_ - ( 1.0_RP + Y**2 ) * v_ ) * MOMX_(ph,pz,ke) &
                          + cor_x
        MOMY_dt(ph,pz,ke) = - tend_tmp(ph,MOMY_VID,pz,ke) &
                          - ( G12 * DPhydDx(ph,pz,ke) + G22 * DPhydDy(ph,pz,ke) )       &
                          - twoOVdel2 * X *                                             &
                            ( - ( 1.0_RP + X**2 ) * u_ + X * Y * v_ ) * MOMY_(ph,pz,ke) &
                          + cor_y
      end do
    end do
    end do

    return
  end subroutine atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend_interior_gpu

end module scale_atm_dyn_dgm_globalnonhydro3d_rhot_hevi_gpu
