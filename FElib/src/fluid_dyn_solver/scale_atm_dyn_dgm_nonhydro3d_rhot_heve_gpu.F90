!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Regional nonhydrostatic model / HEVE
!!
!! @par Description
!!      HEVE DGM scheme for Atmospheric dynamical process which runs on GPU. 
!!      The governing equations is a fully compressible nonhydrostatic equations, 
!!      which consist of mass, momentum, and thermodynamics (density * potential temperature conservation) equations. 
!!
!! @author Yuta Kawai, Xuanzhengbo Ren, and Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_nonhydro3d_rhot_heve_gpu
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
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_localmesh_2d, only: LocalMesh2D  
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmeshfield_base, only: LocalMeshField3D
  use scale_meshfield_base, only: MeshField3D
  use scale_element_operation_gpu_driver, only: &
    ElementOperationGPUDriver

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
  public :: atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_Init
  public :: atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_Final
  public :: atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_gpu
  public :: atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_gpu2
  public :: atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_release_work

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  
  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  !> GPU driver for element operations used by cal_tend_gpu2.
  !! It is initialized at the first call of cal_tend_gpu2 and kept until the module is finalized,
  !! so that the device data of the driver are not created and updated at every call.
  !! It is assumed that cal_tend_gpu2 is always called with the same element3D_operation object,
  !! because the driver keeps a pointer to the object given at the first call.
  type(ElementOperationGPUDriver), save :: elemop_drv
  logical, save :: elemop_drv_ready = .false.

  !> Work arrays used by cal_tend_gpu2 for a local mesh
  type :: heve_gpu2_work_lc
    real(RP), allocatable :: tend_tmp(:,:,:,:)     !< (Nnode_h1D**2,5,Nnode_v,Ne)
    real(RP), allocatable :: Flux2D(:,:,:,:,:)     !< (Nnode_h1D**2,5,Nnode_v,Ne,2)
    real(RP), allocatable :: FluxZ_store(:,:,:,:)  !< (Nnode_h1D**2,5,Nnode_v,Ne)
    real(RP), allocatable :: del_flux(:,:,:)       !< (NfpTot,PRGVAR_NUM,Ne)
    real(RP), allocatable :: drho(:,:)             !< (Np,Ne)
  end type heve_gpu2_work_lc

  !> Work arrays of cal_tend_gpu2 for each local mesh (indexed by lcdomID).
  !! They are allocated on the host and the device at the first call of cal_tend_gpu2 in a time step
  !! of the dynamics, kept within the step, and deallocated at the end of the step
  !! (atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_release_work, called by the dynamical core driver).
  type(heve_gpu2_work_lc), allocatable, save :: work_list(:)

contains
  !> Initialize the module for HEVE scheme on GPU
  subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_Init( mesh )
    implicit none
    class(MeshBase3D), intent(in) :: mesh
    !--------------------------------------------

    call atm_dyn_dgm_nonhydro3d_common_Init( mesh )
    allocate( work_list(mesh%LOCAL_MESH_NUM) )
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_Init

  !> Finalize the module for HEVE scheme on GPU
  subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_Final()
    implicit none
    !--------------------------------------------

    if ( elemop_drv_ready ) then
      !$acc wait
      call elemop_drv%Final()
      elemop_drv_ready = .false.
    end if
    if ( allocated(work_list) ) then
      call atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_release_work()
      deallocate( work_list )
    end if

    call atm_dyn_dgm_nonhydro3d_common_Final()
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_Final

  !> Deallocate the work arrays of cal_tend_gpu2 kept within a time step of the dynamics
  subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_release_work()
    implicit none

    integer :: n
    !--------------------------------------------

    if ( .not. allocated(work_list) ) return

    ! Wait for the kernels which may still use the work arrays
    !$acc wait
    do n=1, size(work_list)
      if ( .not. allocated(work_list(n)%tend_tmp) ) cycle
      !$acc exit data delete(work_list(n)%tend_tmp, work_list(n)%Flux2D, work_list(n)%FluxZ_store, &
      !$acc                  work_list(n)%del_flux, work_list(n)%drho)
      deallocate( work_list(n)%tend_tmp, work_list(n)%Flux2D, work_list(n)%FluxZ_store, &
                  work_list(n)%del_flux, work_list(n)%drho )
    end do
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_gpu_release_work

  !-------------------------------

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_gpu, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc_gpu
    use scale_element_operation_gpu_driver, only: &
      ElementOperationGPUDriver, &
      Div_kplane => ElementOperationGPU_Div_kplane, &
      DivVar5_kplane => ElementOperationGPU_DivVar5_kplane, &
      DivVar5_z_lift => ElementOperationGPU_DivVar5_z_lift, &
      VFilterPM1 => ElementOperationGPU_VFilterPM1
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
    real(RP), intent(in)  :: Rtot(elem%Np,lmesh%NeA)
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

    real(RP) :: Flux2D(elem%Nnode_h1D**2,5,2,lmesh%Ne)
    real(RP) :: Flux2D_(elem%Nnode_h1D**2,2,elem%Nnode_v,lmesh%Ne)   
    real(RP) :: mflxX, mflxY, mflxZ
    real(RP) :: FluxZ_store(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP) :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: cor
    real(RP) :: drho(elem%Np,lmesh%Ne)
    real(RP) :: RDENS_, GsqrtH, GsqrtV, RGsqrtV, RGsqrt
    real(RP) :: Gsqrt_, GsqrtDPRES_, E11, E22, E33

    integer :: ke, ke2d
    integer :: p, ph, pz
    integer :: iv
    
    integer :: IndexH2Dto3D(elem%Np)
    integer :: EMap3Dto2D(lmesh%Ne)

    type(ElementOperationGPUDriver) :: element3D_operation_driver
    real(RP) :: tend_tmp(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)

    integer :: NeS, NeE, Nnode_h1D, Nnode_v
    !------------------------------------------------------------------------

    IndexH2Dto3D(:) = elem%IndexH2Dto3D(:)
    call element3D_operation_driver%Init( element3D_operation )
    NeS = lmesh%NeS
    NeE = lmesh%NeE
    Nnode_h1D = elem%Nnode_h1D
    Nnode_v = elem%Nnode_v

    !$acc data present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,    &
    !$acc              DENS_hyd,PRES_hyd,THERM_hyd,               &
    !$acc              CORIOLIS,Rtot,CVtot,CPtot,DPhydDx,DPhydDy, &
    !$acc              DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, lmesh,elem) &
    !$acc      create(del_flux,Flux2D,Flux2D_,FluxZ_store,tend_tmp,drho) copyin(IndexH2Dto3D)

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      del_flux,                                                                   & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, DENS_hyd, PRES_hyd, THERM_hyd, & ! (in)
      Rtot, CVtot, CPtot,                                                         & ! (in)
      lmesh%Gsqrt, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),                            & ! (in)    
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),     & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                                   & ! (in)
      lmesh, elem, lmesh2D, elem2D )                                                ! (in)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)

    call PROF_rapstart('cal_dyn_tend_interior', 3)
    !$acc parallel loop gang collapse(2) present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,DENS_hyd,THERM_hyd,lmesh%Gsqrt,lmesh%GsqrtH,lmesh%Escale)
    do ke = NeS, NeE
      do pz=1, Nnode_v
        ke2d = lmesh%EMap3Dto2D(ke)

        !$acc loop vector
        do ph=1, Nnode_h1D**2
          p = ph + (pz-1) * Nnode_h1D**2

          Gsqrt_ = lmesh%Gsqrt(p,ke)
          GsqrtV  = Gsqrt_ / lmesh%GsqrtH(IndexH2Dto3D(p),ke2d)
          RGsqrtV = 1.0_RP / GsqrtV
          RGsqrt  = 1.0_RP / Gsqrt_
          
          Flux2D_(ph,1,pz,ke) = Gsqrt_ * MOMX_(p,ke)
          Flux2D_(ph,2,pz,ke) = Gsqrt_ * MOMY_(p,ke)
          FluxZ_store(ph,DENS_VID,pz,ke) = Gsqrt_ * ( &
              MOMZ_(p,ke) * RGsqrtV        &
            + lmesh%GI3(p,ke,1) * MOMX_(p,ke) &
            + lmesh%GI3(p,ke,2) * MOMY_(p,ke) )
        end do
        call Div_kplane( element3D_operation_driver, Flux2D_(:,:,pz,ke), lmesh%Escale(:,ke,1,1), lmesh%Escale(:,ke,2,2), pz, &
          tend_tmp(:,DENS_VID,pz,ke) )
  
        !$acc loop vector
        do ph=1, Nnode_h1D**2
          p = ph + (pz-1) * Nnode_h1D**2

          Gsqrt_ = lmesh%Gsqrt(p,ke)
          RDENS_  = 1.0_RP / (DDENS_(p,ke) + DENS_hyd(p,ke))
          pt_ = ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) * RDENS_

          Flux2D_(ph,1,pz,ke) = Gsqrt_ * MOMX_(p,ke) * pt_
          Flux2D_(ph,2,pz,ke) = Gsqrt_ * MOMY_(p,ke) * pt_
          FluxZ_store(ph,RHOT_VID,pz,ke)  = FluxZ_store(ph,DENS_VID,pz,ke) * pt_
        end do
        call Div_kplane( element3D_operation_driver, Flux2D_(:,:,pz,ke), lmesh%Escale(:,ke,1,1), lmesh%Escale(:,ke,2,2), pz, &
          tend_tmp(:,RHOT_VID,pz,ke) )
        
        !$acc loop vector
        do ph=1, Nnode_h1D**2
          p = ph + (pz-1) * Nnode_h1D**2

          Gsqrt_ = lmesh%Gsqrt(p,ke)
          GsqrtH  = lmesh%GsqrtH(IndexH2Dto3D(p),ke2d)
          RDENS_  = 1.0_RP / (DDENS_(p,ke) + DENS_hyd(p,ke))
          w_ = MOMZ_(p,ke) * RDENS_

          Flux2D_(ph,1,pz,ke) = Gsqrt_ * MOMX_(p,ke) * w_
          Flux2D_(ph,2,pz,ke) = Gsqrt_ * MOMY_(p,ke) * w_
          FluxZ_store(ph,MOMZ_VID,pz,ke) = FluxZ_store(ph,DENS_VID,pz,ke) * w_ + GsqrtH * DPRES_(p,ke)
        end do
        call Div_kplane( element3D_operation_driver, Flux2D_(:,:,pz,ke), lmesh%Escale(:,ke,1,1), lmesh%Escale(:,ke,2,2), pz, &
          tend_tmp(:,MOMZ_VID,pz,ke) )  

        !$acc loop vector
        do ph=1, Nnode_h1D**2
          p = ph + (pz-1) * Nnode_h1D**2

          Gsqrt_ = lmesh%Gsqrt(p,ke)
          GsqrtH  = lmesh%GsqrtH(IndexH2Dto3D(p),ke2d)
          RDENS_  = 1.0_RP / (DDENS_(p,ke) + DENS_hyd(p,ke))

          u_ = MOMX_(p,ke) * RDENS_
          GsqrtDPRES_ = Gsqrt_ * DPRES_(p,ke)

          Flux2D_(ph,1,pz,ke) = Gsqrt_ * MOMX_(p,ke) * u_ + GsqrtDPRES_
          Flux2D_(ph,2,pz,ke) = Gsqrt_ * MOMY_(p,ke) * u_
          FluxZ_store(ph,MOMX_VID,pz,ke) = FluxZ_store(ph,DENS_VID,pz,ke) * u_ + GsqrtDPRES_ * lmesh%GI3(p,ke,1)
        end do
        call Div_kplane( element3D_operation_driver, Flux2D_(:,:,pz,ke), lmesh%Escale(:,ke,1,1), lmesh%Escale(:,ke,2,2), pz, &
          tend_tmp(:,MOMX_VID,pz,ke) )  


        !$acc loop vector
        do ph=1, Nnode_h1D**2
          p = ph + (pz-1) * Nnode_h1D**2

          Gsqrt_ = lmesh%Gsqrt(p,ke)
          GsqrtH  = lmesh%GsqrtH(IndexH2Dto3D(p),ke2d)
          RDENS_  = 1.0_RP / (DDENS_(p,ke) + DENS_hyd(p,ke))
          
          v_ = MOMY_(p,ke) * RDENS_
          GsqrtDPRES_ = Gsqrt_ * DPRES_(p,ke)

          Flux2D_(ph,1,pz,ke) = Gsqrt_ * MOMX_(p,ke) * v_
          Flux2D_(ph,2,pz,ke) = Gsqrt_ * MOMY_(p,ke) * v_ + GsqrtDPRES_
          FluxZ_store(ph,MOMY_VID,pz,ke) = FluxZ_store(ph,DENS_VID,pz,ke) * v_ + GsqrtDPRES_ * lmesh%GI3(p,ke,2)
        end do
        call Div_kplane( element3D_operation_driver, Flux2D_(:,:,pz,ke), lmesh%Escale(:,ke,1,1), lmesh%Escale(:,ke,2,2), pz, &
          tend_tmp(:,MOMY_VID,pz,ke) )  

        ! !$acc loop vector
        ! do ph=1, Nnode_h1D**2
        !   p = ph + (pz-1) * Nnode_h1D**2

        !   Gsqrt_ = lmesh%Gsqrt(p,ke)
        !   GsqrtV  = Gsqrt_ / lmesh%GsqrtH(IndexH2Dto3D(p),ke2d)
        !   RGsqrtV = 1.0_RP / GsqrtV
        !   RGsqrt  = 1.0_RP / Gsqrt_
        !   RDENS_  = 1.0_RP / (DDENS_(p,ke) + DENS_hyd(p,ke))

        !   !-
        !   mflxX = Gsqrt_ * MOMX_(p,ke)
        !   mflxY = Gsqrt_ * MOMY_(p,ke)
        !   mflxZ = Gsqrt_ * ( &
        !       MOMZ_(p,ke) * RGsqrtV        &
        !     + lmesh%GI3(p,ke,1) * MOMX_(p,ke) &
        !     + lmesh%GI3(p,ke,2) * MOMY_(p,ke) )

        !   Flux2D(ph,DENS_VID,1,ke) = mflxX
        !   Flux2D(ph,DENS_VID,2,ke) = mflxY
        !   FluxZ_store(ph,DENS_VID,pz,ke) = mflxZ
          
        !   !-
        !   pt_ = ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) * RDENS_

        !   Flux2D(ph,RHOT_VID,1,ke) = mflxX * pt_
        !   Flux2D(ph,RHOT_VID,2,ke) = mflxY * pt_
        !   FluxZ_store(ph,RHOT_VID,pz,ke) = mflxZ * pt_

        !   !-
        !   GsqrtDPRES_ = Gsqrt_ * DPRES_(p,ke)
        !   w_ = MOMZ_(p,ke) * RDENS_
        !   Flux2D(ph,MOMZ_VID,1,ke) = mflxX * w_
        !   Flux2D(ph,MOMZ_VID,2,ke) = mflxY * w_
        !   FluxZ_store(ph,MOMZ_VID,pz,ke) = mflxZ * w_ + GsqrtDPRES_ * RGsqrtV

        !   !-
        !   u_ = MOMX_(p,ke) * RDENS_

        !   Flux2D(ph,MOMX_VID,1,ke) = mflxX * u_ + GsqrtDPRES_
        !   Flux2D(ph,MOMX_VID,2,ke) = mflxY * u_ 
        !   FluxZ_store(ph,MOMX_VID,pz,ke) = mflxZ * u_ + GsqrtDPRES_ * lmesh%GI3(p,ke,1)

        !   v_ = MOMY_(p,ke) * RDENS_
        !   Flux2D(ph,MOMY_VID,1,ke) = mflxX * v_
        !   Flux2D(ph,MOMY_VID,2,ke) = mflxY * v_ + GsqrtDPRES_ 
        !   FluxZ_store(ph,MOMY_VID,pz,ke) = mflxZ * v_ + GsqrtDPRES_ * lmesh%GI3(p,ke,2)
        ! end do
        ! call DivVar5_kplane( element3D_operation_driver,              &
        !   Flux2D(:,:,:,ke), lmesh%Escale(:,ke,1,1), lmesh%Escale(:,ke,2,2), pz, &
        !   tend_tmp(:,:,pz,ke) )
      end do
    end do
    !$acc parallel loop gang
    do ke = NeS, NeE
      call DivVar5_z_lift( element3D_operation_driver, &
        FluxZ_store(:,:,:,ke),  del_flux(:,:,ke), lmesh%Escale(:,ke,3,3), lmesh%Gsqrt(:,ke), &
        tend_tmp(:,:,:,ke) )
    end do

    call VFilterPM1( element3D_operation_driver, DDENS_, lmesh%NeA, lmesh%Ne, &
      drho )
    ! VFilterPM1 is executed in the async queue 1, while the following kernel is synchronous.
    !$acc wait(1)

    ! The tendencies due to physical processes are also added here, as in the CPU version (cal_tend).
    ! The RHOT tendency is RHOT_tp + RHOH_p / (CPtot * EXNER) = RHOT_tp + RHOH_p * Rtot * RHOT / (CPtot * PRES),
    ! so that no power function is needed.
    !$acc parallel loop gang collapse(2) &
    !$acc   present(DENS_tp,MOMX_tp,MOMY_tp,MOMZ_tp,RHOT_tp,RHOH_p,PRES_hyd,THERM_hyd,DRHOT_,DPRES_,Rtot,CPtot)
    do ke = NeS, NeE
      !--
      do pz=1, Nnode_v
         ke2d = lmesh%EMap3Dto2D(ke)

        !$acc loop vector
        do ph=1, Nnode_h1D**2
          p = ph + (pz-1) * Nnode_h1D**2

          DENS_dt(p,ke) = - tend_tmp(ph,DENS_VID,pz,ke) &
                          + DENS_tp(p,ke)
          RHOT_dt(p,ke) = - tend_tmp(ph,RHOT_VID,pz,ke) &
                          + RHOT_tp(p,ke)                                                &
                          + RHOH_p(p,ke) * Rtot(p,ke) * ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) &
                            / ( CPtot(p,ke) * ( PRES_hyd(p,ke) + DPRES_(p,ke) ) )

          MOMZ_dt(p,ke) = - tend_tmp(ph,MOMZ_VID,pz,ke) &
                          - Grav * drho(p,ke)           &
                          + MOMZ_tp(p,ke)
          
          cor = CORIOLIS(ph,ke2d)
          MOMX_dt(p,ke) = - tend_tmp(ph,MOMX_VID,pz,ke) &
                          - DPhydDx(p,ke) &
                          + cor * MOMY_(p,ke) &
                          + MOMX_tp(p,ke)
          MOMY_dt(p,ke) = - tend_tmp(ph,MOMY_VID,pz,ke) &
                          - DPhydDy(p,ke) &
                          - cor * MOMX_(p,ke) &
                          + MOMY_tp(p,ke)
        end do
      end do
    end do
    call PROF_rapend('cal_dyn_tend_interior', 3)
    !$acc end data

    call element3D_operation_driver%Final()

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_gpu

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_gpu2( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_gpu, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc_gpu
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
    real(RP), intent(in)  :: Rtot(elem%Np,lmesh%NeA)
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

    integer :: NeS, NeE, Nnode_h1D, Nnode_v
    integer :: n
    !------------------------------------------------------------------------

    if ( .not. elemop_drv_ready ) then
      call elemop_drv%Init( element3D_operation )
      elemop_drv_ready = .true.
    end if
    NeS = lmesh%NeS
    NeE = lmesh%NeE
    Nnode_h1D = elem%Nnode_h1D
    Nnode_v = elem%Nnode_v

    ! The work arrays are allocated at the first call in a time step and kept within the step.
    ! No data region is opened here: every kernel in the called routines checks the presence of its arrays,
    ! and putting the polymorphic dummies (lmesh, elem) in a data clause would upload their descriptors
    ! at every call.
    n = lmesh%lcdomID
    if ( .not. allocated(work_list(n)%tend_tmp) ) then
      allocate( work_list(n)%tend_tmp   (Nnode_h1D**2,5,Nnode_v,lmesh%Ne)   )
      allocate( work_list(n)%Flux2D     (Nnode_h1D**2,5,Nnode_v,lmesh%Ne,2) )
      allocate( work_list(n)%FluxZ_store(Nnode_h1D**2,5,Nnode_v,lmesh%Ne)   )
      allocate( work_list(n)%del_flux   (elem%NfpTot,PRGVAR_NUM,lmesh%Ne)   )
      allocate( work_list(n)%drho       (elem%Np,lmesh%Ne)                  )
      !$acc enter data create(work_list(n)%tend_tmp, work_list(n)%Flux2D, work_list(n)%FluxZ_store, &
      !$acc                   work_list(n)%del_flux, work_list(n)%drho)
    end if

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      work_list(n)%del_flux,                                                      & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, DENS_hyd, PRES_hyd, THERM_hyd, & ! (in)
      Rtot, CVtot, CPtot,                                                         & ! (in)
      lmesh%Gsqrt, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),                            & ! (in)    
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),     & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                                   & ! (in)
      lmesh, elem, lmesh2D, elem2D )
    !$acc wait(1)                                                      ! (in)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)

    call PROF_rapstart('cal_dyn_tend_interior', 3)
    call atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_interior_gpu( &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, work_list(n)%del_flux, & ! (in)
      DENS_hyd, THERM_hyd, CORIOLIS, DPhydDx, DPhydDy,              & ! (in)
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,          & ! (in)
      PRES_hyd, Rtot, CPtot,                                        & ! (in)
      lmesh%Gsqrt,lmesh%GsqrtH,lmesh%GI3(:,:,1),lmesh%GI3(:,:,2),          &
      lmesh%Escale(:,:,1,1), lmesh%Escale(:,:,2,2), lmesh%Escale(:,:,3,3), & ! (in)
      work_list(n)%Flux2D, work_list(n)%FluxZ_store, work_list(n)%tend_tmp, work_list(n)%drho, & ! (work)
      elemop_drv, & ! (in)
      lmesh%EMap3Dto2D, lmesh,elem, lmesh%NeS, lmesh%NeE, lmesh%NeA, lmesh%Ne2DA, elem%Nnode_h1D, elem%Nnode_v )                         ! (in)    
    !$acc wait(1)
    call PROF_rapend('cal_dyn_tend_interior', 3)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_gpu2

  subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_interior_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,        & ! (in)
    DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DphydDy,              & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,          & ! (in)
    PRES_hyd, Rtot, CPtot,                                        & ! (in)
    Gsqrt,GsqrtH,G13,G23, E11,E22,E33,                            & ! (in)
    Flux2D, FluxZ_store, tend_tmp, drho,                          & ! (work)
    element3D_operation_driver,                                   & ! (in)
    EMap3Dto2D, lmesh,elem, NeS, NeE, NeA, Ne2DA, Nnode_h1D, Nnode_v )                         ! (in)
    use scale_element_operation_gpu_driver, only: &
      ElementOperationGPUDriver, &
      Div_kplane => ElementOperationGPU_Div_kplane, &
      DivVar5_kplane => ElementOperationGPU_DivVar5_kplane2, &
      DivVar5_z_lift => ElementOperationGPU_DivVar5_z_lift, &
      DivVar5 => ElementOperationGPU_DivVar5, &
      VFilterPM1 => ElementOperationGPU_VFilterPM1
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: NeS, NeE, NeA, Ne2DA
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
    real(RP), intent(in)  :: Coriolis(Nnode_h1D**2,Ne2DA)
    real(RP), intent(in)  :: DPhydDx(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DPhydDy(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: DENS_tp(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: MOMX_tp(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: MOMY_tp(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: MOMZ_tp(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: RHOT_tp(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: RHOH_p (Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: PRES_hyd(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: Rtot(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: CPtot(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: Gsqrt(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: GsqrtH(Nnode_h1D**2,lmesh%Ne2D)
    real(RP), intent(in) :: G13(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in) :: G23(Nnode_h1D**2,Nnode_v,NeA)
    real(RP), intent(in)  :: E11(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    real(RP), intent(in)  :: E22(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    real(RP), intent(in)  :: E33(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    real(RP), intent(out) :: Flux2D(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne,2)
    real(RP), intent(out) :: FluxZ_store(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP), intent(out) :: tend_tmp(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP), intent(out) :: drho(Nnode_h1D**2,Nnode_v,lmesh%Ne)
    type(ElementOperationGPUDriver), intent(in) :: element3D_operation_driver
    integer, intent(in) :: EMap3Dto2D(lmesh%Ne)

    integer :: ke, ke2D, ph,pz

    real(RP) :: mflxX, mflxY, mflxZ
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: cor
    real(RP) :: RDENS_, GsqrtV, RGsqrtV, RGsqrt
    real(RP) :: Gsqrt_, GsqrtDPRES_

    !----------------------------
    !!$acc parallel present(DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt,&
    !!$acc DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,DENS_hyd,THERM_hyd,&
    !!$acc DPhydDx,DPhydDy,Coriolis, del_flux, tend_tmp,drho, Gsqrt,GsqrtH,G13,G23,E11,E22,E33,Flux2D,FluxZ_store, EMap3Dto2D)

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,DENS_hyd,THERM_hyd,Flux2D,FluxZ_store, EMap3Dto2D) async(1)
    do ke = NeS, NeE
    do pz=1, Nnode_v
      ke2d = EMap3Dto2D(ke)
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        Gsqrt_ = Gsqrt(ph,pz,ke)
        GsqrtV  = Gsqrt_ / GsqrtH(ph,ke2d)
        RGsqrtV = 1.0_RP / GsqrtV
        RGsqrt  = 1.0_RP / Gsqrt_
        RDENS_  = 1.0_RP / (DDENS_(ph,pz,ke) + DENS_hyd(ph,pz,ke))

        !-
        mflxX = Gsqrt_ * MOMX_(ph,pz,ke)
        mflxY = Gsqrt_ * MOMY_(ph,pz,ke)
        mflxZ = Gsqrt_ * ( &
            MOMZ_(ph,pz,ke) * RGsqrtV        &
          + G13(ph,pz,ke) * MOMX_(ph,pz,ke) &
          + G23(ph,pz,ke) * MOMY_(ph,pz,ke) )

        Flux2D(ph,DENS_VID,pz,ke,1) = mflxX
        Flux2D(ph,DENS_VID,pz,ke,2) = mflxY
        FluxZ_store(ph,DENS_VID,pz,ke) = mflxZ
        
        !-
        pt_ = ( THERM_hyd(ph,pz,ke) + DRHOT_(ph,pz,ke) ) * RDENS_

        Flux2D(ph,RHOT_VID,pz,ke,1) = mflxX * pt_
        Flux2D(ph,RHOT_VID,pz,ke,2) = mflxY * pt_
        FluxZ_store(ph,RHOT_VID,pz,ke) = mflxZ * pt_

        !-
        GsqrtDPRES_ = Gsqrt_ * DPRES_(ph,pz,ke)
        w_ = MOMZ_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMZ_VID,pz,ke,1) = mflxX * w_
        Flux2D(ph,MOMZ_VID,pz,ke,2) = mflxY * w_
        FluxZ_store(ph,MOMZ_VID,pz,ke) = mflxZ * w_ + GsqrtDPRES_ * RGsqrtV

        !-
        u_ = MOMX_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMX_VID,pz,ke,1) = mflxX * u_ + GsqrtDPRES_
        Flux2D(ph,MOMX_VID,pz,ke,2) = mflxY * u_ 
        FluxZ_store(ph,MOMX_VID,pz,ke) = mflxZ * u_ + GsqrtDPRES_ * G13(ph,pz,ke)

        v_ = MOMY_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMY_VID,pz,ke,1) = mflxX * v_
        Flux2D(ph,MOMY_VID,pz,ke,2) = mflxY * v_ + GsqrtDPRES_ 
        FluxZ_store(ph,MOMY_VID,pz,ke) = mflxZ * v_ + GsqrtDPRES_ * G23(ph,pz,ke)
      end do
    end do
    end do

    call DivVar5( element3D_operation_driver, Flux2D(:,:,:,:,1), Flux2D(:,:,:,:,2), FluxZ_store, del_flux, &
      E11, E22, E33, Gsqrt, lmesh%Ne, tend_tmp )
    
    call VFilterPM1( element3D_operation_driver, DDENS_, lmesh%NeA, lmesh%Ne, &
      drho )


    ! The tendencies due to physical processes are also added here, as in the CPU version (cal_tend).
    ! The RHOT tendency is RHOT_tp + RHOH_p / (CPtot * EXNER) = RHOT_tp + RHOH_p * Rtot * RHOT / (CPtot * PRES),
    ! so that no power function is needed.
    !$acc parallel loop gang collapse(2) &
    !$acc   present(DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, DPhydDx,DPhydDy,Coriolis, tend_tmp, drho, EMap3Dto2D, &
    !$acc           DENS_tp,MOMX_tp,MOMY_tp,MOMZ_tp,RHOT_tp,RHOH_p,PRES_hyd,THERM_hyd,DRHOT_,DPRES_,Rtot,CPtot) async(1)
    do ke = NeS, NeE
    do pz=1, Nnode_v
      ke2d = EMap3Dto2D(ke)
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        DENS_dt(ph,pz,ke) = - tend_tmp(ph,DENS_VID,pz,ke) &
                            + DENS_tp(ph,pz,ke)
        RHOT_dt(ph,pz,ke) = - tend_tmp(ph,RHOT_VID,pz,ke) &
                            + RHOT_tp(ph,pz,ke)                                                      &
                            + RHOH_p(ph,pz,ke) * Rtot(ph,pz,ke) * ( THERM_hyd(ph,pz,ke) + DRHOT_(ph,pz,ke) ) &
                              / ( CPtot(ph,pz,ke) * ( PRES_hyd(ph,pz,ke) + DPRES_(ph,pz,ke) ) )

        MOMZ_dt(ph,pz,ke) = - tend_tmp(ph,MOMZ_VID,pz,ke) &
                        - Grav * drho(ph,pz,ke) &
                        + MOMZ_tp(ph,pz,ke)
        
        cor = CORIOLIS(ph,ke2d)
        MOMX_dt(ph,pz,ke) = - tend_tmp(ph,MOMX_VID,pz,ke) &
                        - DPhydDx(ph,pz,ke) &
                        + cor * MOMY_(ph,pz,ke) &
                        + MOMX_tp(ph,pz,ke)
        MOMY_dt(ph,pz,ke) = - tend_tmp(ph,MOMY_VID,pz,ke) &
                        - DPhydDy(ph,pz,ke) &
                        - cor * MOMX_(ph,pz,ke) &
                        + MOMY_tp(ph,pz,ke)
      end do
    end do
    end do
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_interior_gpu

end module scale_atm_dyn_dgm_nonhydro3d_rhot_heve_gpu
