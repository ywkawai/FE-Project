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
module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_io
  use scale_prc
  use scale_prof

  use scale_sparsemat
  use scale_element_base, only: &
    ElementBase2D, ElementBase3D
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_localmesh_2d, only: LocalMesh2D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D

  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    atm_dyn_dgm_nonhydro3d_common_Init,                       &
    atm_dyn_dgm_nonhydro3d_common_Final,                      &
    DENS_VID => PRGVAR_DDENS_ID, RHOT_VID => PRGVAR_DRHOT_ID, &
    MOMX_VID => PRGVAR_MOMX_ID, MOMY_VID => PRGVAR_MOMY_ID,   &
    MOMZ_VID => PRGVAR_MOMZ_ID,                               &
    PRGVAR_NUM

  use scale_atm_dyn_dgm_hevi_vi_store, only: &
    AtmDynDGM_HEVI_vi_store

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Final
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend_gpu
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi_gpu

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !

  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  !> Quantities of the vertical implicit solver kept on the device for one local mesh.
  !! They correspond to vi_geom_lc (vmapM, vmapP, GsqrtV), vi_alph_store (alph), vi_lu_uv and vi_lu_var3
  !! of the CPU store (scale_atm_dyn_dgm_hevi_vi_store). Whether alph and the LU factors are valid is managed
  !! by the CPU store, whose arrays are not used in the GPU version.
  !! The LU factors are allocated once (not released at the end of each step). Their layout differs from the CPU store:
  !! the index of the vertical column of nodes, icol = ij + (ke_xy-1)*Nnode_h1D**2, is the fastest one.
  type :: vi_gpu_lc
    logical :: GsqrtV_initialized = .false.
    integer, allocatable :: vmapM(:,:)    !< Vertical-only vmap (GetVmapZ3D) (NfpTot,Ne)
    integer, allocatable :: vmapP(:,:)    !< Vertical-only vmap (GetVmapZ3D) (NfpTot,Ne)
    real(RP), allocatable :: GsqrtV(:,:)  !< Vertical metric factor (Np,Ne)
    real(RP), allocatable :: alph(:,:)    !< Penalty coefficient of the vertical numerical flux (NfpTot,Ne)
    real(RP), allocatable :: D_uv(:,:,:,:)   !< Two columns of the diagonal blocks of the uv system after the elimination (ncol,Nv,2,NeZ)
    real(RP), allocatable :: L_uv(:,:,:)     !< Lower blocks (ncol,Nv,NeZ)
    real(RP), allocatable :: G_uv(:,:,:)     !< D'^-1 U (ncol,Nv,NeZ)
    real(RP), allocatable :: A3(:,:,:,:)     !< LU factors of the diagonal blocks of the var3 system (ncol,3Nv,3Nv,NeZ)
    integer,  allocatable :: ipiv3(:,:,:)    !< Pivot rows (ncol,3Nv,NeZ)
    real(RP), allocatable :: L3(:,:,:,:)     !< Lower blocks (ncol,3Nv,3,NeZ)
    real(RP), allocatable :: G3(:,:,:,:)     !< D'^-1 U (ncol,3Nv,3,NeZ)
  end type vi_gpu_lc
  type(vi_gpu_lc), allocatable, target :: vi_gpu_list(:)

contains
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init( mesh )
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init
    implicit none
    class(MeshBase3D), intent(in) :: mesh

    integer :: n
    !--------------------------------------------

    call atm_dyn_dgm_nonhydro3d_common_Init( mesh )
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init()

    allocate( vi_gpu_list(mesh%LOCAL_MESH_NUM) )
    do n=1, mesh%LOCAL_MESH_NUM
      call vi_gpu_lc_setup( vi_gpu_list(n), mesh%lcmesh_list(n), mesh%refElem3D )
    end do

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init


  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Final()
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu, only: &
      atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_final
    implicit none

    integer :: n
    !--------------------------------------------

    if ( allocated(vi_gpu_list) ) then
      do n=1, size(vi_gpu_list)
        call vi_gpu_lc_release( vi_gpu_list(n) )
      end do
      deallocate( vi_gpu_list )
    end if
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_final()

    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final()
    call atm_dyn_dgm_nonhydro3d_common_Final()

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Final

  !> Allocate the quantities of the vertical implicit solver for one local mesh and put them on the device.
  !! vmapM and vmapP are computed here; GsqrtV is computed at the first use (after the metrics of the mesh are set).
  subroutine vi_gpu_lc_setup( vi_gpu, lmesh, elem )
    implicit none
    type(vi_gpu_lc), intent(inout) :: vi_gpu
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem

    integer :: ncol, Nv
    real(RP) :: mem_MB
    !--------------------------------------------

    allocate( vi_gpu%vmapM(elem%NfpTot,lmesh%Ne), vi_gpu%vmapP(elem%NfpTot,lmesh%Ne) )
    allocate( vi_gpu%GsqrtV(elem%Np,lmesh%Ne) )
    allocate( vi_gpu%alph(elem%NfpTot,lmesh%Ne) )

    call lmesh%GetVmapZ3D( vi_gpu%vmapM, vi_gpu%vmapP ) ! (out)

    !$acc enter data copyin( vi_gpu%vmapM, vi_gpu%vmapP ) create( vi_gpu%GsqrtV, vi_gpu%alph )
    vi_gpu%GsqrtV_initialized = .false.

    ! Matrices of the uv system
    ncol = elem%Nnode_h1D**2 * lmesh%Ne2D
    Nv = elem%Nnode_v
    allocate( vi_gpu%D_uv(ncol,Nv,2,lmesh%NeZ) )
    allocate( vi_gpu%L_uv(ncol,Nv,lmesh%NeZ), vi_gpu%G_uv(ncol,Nv,lmesh%NeZ) )
    !$acc enter data create( vi_gpu%D_uv, vi_gpu%L_uv, vi_gpu%G_uv )

    mem_MB = real( ncol, RP ) * real( lmesh%NeZ, RP ) &
           * real( 4*Nv, RP ) * RP / 1024.0_RP**2
    LOG_INFO("atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init",'(a,i0,a,f10.2,a)') &
      'Device memory for the matrices of the uv system (lcdomID=', lmesh%lcdomID, '): ', mem_MB, ' MiB'

    ! LU factors of the var3 system
    allocate( vi_gpu%A3(ncol,3*Nv,3*Nv,lmesh%NeZ), vi_gpu%ipiv3(ncol,3*Nv,lmesh%NeZ) )
    allocate( vi_gpu%L3(ncol,3*Nv,3,lmesh%NeZ), vi_gpu%G3(ncol,3*Nv,3,lmesh%NeZ) )
    !$acc enter data create( vi_gpu%A3, vi_gpu%ipiv3, vi_gpu%L3, vi_gpu%G3 )

    mem_MB = real( ncol, RP ) * real( lmesh%NeZ, RP ) &
           * ( real( 9*Nv*Nv + 6*3*Nv, RP ) * RP + real( 3*Nv, RP ) * 4.0_RP ) / 1024.0_RP**2
    LOG_INFO("atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu_Init",'(a,i0,a,f10.2,a)') &
      'Device memory for the LU factors of the var3 system (lcdomID=', lmesh%lcdomID, '): ', mem_MB, ' MiB'

    return
  end subroutine vi_gpu_lc_setup

  subroutine vi_gpu_lc_release( vi_gpu )
    implicit none
    type(vi_gpu_lc), intent(inout) :: vi_gpu
    !--------------------------------------------

    if ( allocated(vi_gpu%vmapM) ) then
      !$acc exit data delete( vi_gpu%vmapM, vi_gpu%vmapP, vi_gpu%GsqrtV, vi_gpu%alph )
      deallocate( vi_gpu%vmapM, vi_gpu%vmapP, vi_gpu%GsqrtV, vi_gpu%alph )
    end if
    if ( allocated(vi_gpu%D_uv) ) then
      !$acc exit data delete( vi_gpu%D_uv, vi_gpu%L_uv, vi_gpu%G_uv )
      deallocate( vi_gpu%D_uv, vi_gpu%L_uv, vi_gpu%G_uv )
    end if
    if ( allocated(vi_gpu%A3) ) then
      !$acc exit data delete( vi_gpu%A3, vi_gpu%ipiv3, vi_gpu%L3, vi_gpu%G3 )
      deallocate( vi_gpu%A3, vi_gpu%ipiv3, vi_gpu%L3, vi_gpu%G3 )
    end if
    vi_gpu%GsqrtV_initialized = .false.

    return
  end subroutine vi_gpu_lc_release

  !-------------------------------

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_,         & ! (in)
    DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
    CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
    element3D_operation, Dx, Dy, Dz, Sx, Sy, Sz, Lift,   & ! (in)
    lmesh, elem, lmesh2D, elem2D )                         ! (in)

    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_gpu, only: &
      get_ebnd_flux => atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc_gpu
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

    type(ElementOperationGPUDriver) :: element3D_operation_driver
    real(RP) :: tend_tmp(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP) :: Flux2D(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne,2)
    real(RP) :: FluxZ_store(elem%Nnode_h1D**2,5,elem%Nnode_v,lmesh%Ne)
    real(RP) :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)

    integer :: NeS, NeE, Nnode_h1D, Nnode_v
    !------------------------------------------------------------------------

    call element3D_operation_driver%Init( element3D_operation )
    NeS = lmesh%NeS
    NeE = lmesh%NeE
    Nnode_h1D = elem%Nnode_h1D
    Nnode_v = elem%Nnode_v

    !$acc data present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,    &
    !$acc              DENS_hyd,PRES_hyd,THERM_hyd,               &
    !$acc              CORIOLIS,Rtot,CVtot,CPtot,DPhydDx,DPhydDy, &
    !$acc              DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, lmesh,elem) &
    !$acc      create(del_flux,Flux2D,FluxZ_store,tend_tmp)

    call PROF_rapstart('cal_dyn_tend_bndflux', 3)
    call get_ebnd_flux( &
      del_flux,                                                                   & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, DENS_hyd, PRES_hyd, THERM_hyd, & ! (in)
      Rtot, CVtot, CPtot,                                                         & ! (in)
      lmesh%Gsqrt, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),                            & ! (in)
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),     & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                                   & ! (in)
      lmesh, elem, lmesh2D, elem2D )
    !$acc wait(1)                                                      ! (in)
    call PROF_rapend('cal_dyn_tend_bndflux', 3)

    call PROF_rapstart('cal_dyn_tend_interior', 3)
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend_interior_gpu( &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  & ! (out)
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,        & ! (in)
      DENS_hyd, THERM_hyd, CORIOLIS, DPhydDx, DPhydDy,              & ! (in)
      lmesh%Gsqrt,lmesh%GsqrtH,lmesh%GI3(:,:,1),lmesh%GI3(:,:,2),          &
      lmesh%Escale(:,:,1,1), lmesh%Escale(:,:,2,2), lmesh%Escale(:,:,3,3), & ! (in)
      Flux2D, FluxZ_store, tend_tmp, & ! (in)
      element3D_operation_driver,    & ! (in)
      lmesh%EMap3Dto2D, lmesh,elem, lmesh%NeS, lmesh%NeE, lmesh%NeA, lmesh%Ne2DA, elem%Nnode_h1D, elem%Nnode_v )                         ! (in)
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
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend_gpu


  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend_interior_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,        & ! (in)
    DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DphydDy,              & ! (in)
    Gsqrt,GsqrtH,G13,G23, E11,E22,E33,                            & ! (in)
    Flux2D, FluxZ_store, tend_tmp,                                & ! (in)
    element3D_operation_driver,                                   & ! (in)
    EMap3Dto2D, lmesh,elem, NeS, NeE, NeA, Ne2DA, Nnode_h1D, Nnode_v )                         ! (in)
    use scale_element_operation_gpu_driver, only: &
      ElementOperationGPUDriver, &
      DivVar5 => ElementOperationGPU_DivVar5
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
    type(ElementOperationGPUDriver), intent(in) :: element3D_operation_driver
    integer, intent(in) :: EMap3Dto2D(lmesh%Ne)

    integer :: ke, ke2D, ph,pz

    real(RP) :: mflxX, mflxY, mflxZ
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: cor
    real(RP) :: RDENS_, GsqrtV, RGsqrtV, RGsqrt
    real(RP) :: Gsqrt_, GsqrtDPRES_

    !----------------------------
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
        FluxZ_store(ph,DENS_VID,pz,ke) = 0.0_RP

        !-
        pt_ = ( THERM_hyd(ph,pz,ke) + DRHOT_(ph,pz,ke) ) * RDENS_

        Flux2D(ph,RHOT_VID,pz,ke,1) = mflxX * pt_
        Flux2D(ph,RHOT_VID,pz,ke,2) = mflxY * pt_
        FluxZ_store(ph,RHOT_VID,pz,ke) = 0.0_RP

        !-
        GsqrtDPRES_ = Gsqrt_ * DPRES_(ph,pz,ke)
        w_ = MOMZ_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMZ_VID,pz,ke,1) = mflxX * w_
        Flux2D(ph,MOMZ_VID,pz,ke,2) = mflxY * w_
        FluxZ_store(ph,MOMZ_VID,pz,ke) = mflxZ * w_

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

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, DPhydDx,DPhydDy,Coriolis, tend_tmp, EMap3Dto2D) async(1)
    do ke = NeS, NeE
    do pz=1, Nnode_v
      ke2d = EMap3Dto2D(ke)
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        DENS_dt(ph,pz,ke) = - tend_tmp(ph,DENS_VID,pz,ke)
        RHOT_dt(ph,pz,ke) = - tend_tmp(ph,RHOT_VID,pz,ke)


        MOMZ_dt(ph,pz,ke) = - tend_tmp(ph,MOMZ_VID,pz,ke)

        cor = CORIOLIS(ph,ke2d)
        MOMX_dt(ph,pz,ke) = - tend_tmp(ph,MOMX_VID,pz,ke) &
                        - DPhydDx(ph,pz,ke) &
                        + cor * MOMY_(ph,pz,ke)
        MOMY_dt(ph,pz,ke) = - tend_tmp(ph,MOMY_VID,pz,ke) &
                        - DPhydDy(ph,pz,ke) &
                        - cor * MOMX_(ph,pz,ke)
      end do
    end do
    end do
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend_interior_gpu

  !------

!> Calculate tendencies with vertical implicit contribution (GPU version).
!! All the computations are done on the device: the action of the system matrix and the right-hand side vectors
!! (eval_Ax and eval_Ax_uv), and the solves of the uv (MOMX, MOMY) system and the (DENS, MOMZ, RHOT) system.
!! The LU factors of the systems are kept on the device (vi_gpu_lc), and they are reused in the later calls
!! of a time step if the reuse is enabled. Whether the stored LU factors and alpha are valid is managed
!! by the CPU store (vi_store), whose arrays are not used in the GPU version.
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,             & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DENS_hyd, PRES_hyd, THERM_hyd, & ! (in)
    DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_,                & ! (in)
    Rtot, CVtot, CPtot,                                      & ! (in)
    element3D_operation, Dz, Lift,                           & ! (in)
    vi_store,                                                & ! (inout)
    impl_fac, dt,                                            & ! (in)
    lmesh, elem, lmesh2D, elem2D                             ) ! (in)

    use scale_atm_dyn_dgm_hevi_vi_store, only: &
      vi_step_store_lc
    use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu, only: &
      vi_setup_vops => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_setup_vops, &
      vi_cal_GsqrtV => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_cal_GsqrtV_gpu, &
      vi_eval_Ax_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv_gpu,  &
      vi_eval_Ax => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_gpu,        &
      vi_solve_uv => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv_gpu,     &
      vi_solve => atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_gpu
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

    type(vi_gpu_lc), pointer :: vi_gpu
    type(vi_step_store_lc), pointer :: store
    integer :: Np, Ne, Nv, Nh2
    integer :: itr_nlin
    logical :: cal_alph
    logical :: uv_construct, var3_construct

    real(RP) :: PROG_VARS(elem%Np,lmesh%Ne,PRGVAR_NUM)
    real(RP), allocatable :: b_uv(:,:)       ! (Nnode_h1D**2*Nnode_v*2, Ne)
    real(RP), allocatable :: b(:,:)          ! (Nnode_h1D**2*3*Nnode_v, Ne)
    real(RP), allocatable :: WT(:,:), POT(:,:), DPDRHOT(:,:)  ! (Np, Ne)
    real(RP) :: Flux(elem%Np,3,lmesh%Ne)
    real(RP) :: del_flux(elem%Nfp_v*2,3,lmesh%Ne)
    !------------------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_prep', 3)

    Np = elem%Np; Ne = lmesh%Ne; Nv = elem%Nnode_v; Nh2 = elem%Nnode_h1D**2

    call vi_setup_vops( element3D_operation, elem )

    vi_gpu => vi_gpu_list(lmesh%lcdomID)
    store => vi_store%Get_store_lc( lmesh%lcdomID )

    allocate( b_uv(Nh2*Nv*2,Ne), b(Nh2*3*Nv,Ne) )
    allocate( WT(Np,Ne), POT(Np,Ne), DPDRHOT(Np,Ne) )

    !$acc data present( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,     &
    !$acc               DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,              &
    !$acc               DENS_hyd, PRES_hyd, THERM_hyd,                    &
    !$acc               DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_,         &
    !$acc               Rtot, CVtot, CPtot,                               &
    !$acc               vi_gpu%vmapM, vi_gpu%vmapP, vi_gpu%GsqrtV, vi_gpu%alph, &
    !$acc               vi_gpu%D_uv, vi_gpu%L_uv, vi_gpu%G_uv,  &
    !$acc               vi_gpu%A3, vi_gpu%ipiv3, vi_gpu%L3, vi_gpu%G3 ) &
    !$acc      create( PROG_VARS, b_uv, b, WT, POT, DPDRHOT, Flux, del_flux )

    if ( .not. vi_gpu%GsqrtV_initialized ) then
      call vi_cal_GsqrtV( vi_gpu%GsqrtV, lmesh, elem )
      vi_gpu%GsqrtV_initialized = .true.
    end if

    call vi_set_prog_vars( PROG_VARS,             & ! (out)
      DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_,   & ! (in)
      Np, Ne, lmesh%NeA                           ) ! (in)

    ! alpha depends only on q^n: if the reuse is enabled, it is computed at the first call in a step.
    cal_alph = .not. store%alph%reusable()
    call PROF_rapend( 'hevi_cal_vi_prep', 3)

    if ( abs(impl_fac) > 0.0_RP ) then
      call PROF_rapstart( 'hevi_cal_vi_itr', 3)

      ! G = (q^n+1 - q^n*) + impl_fac * A(q^n+1) = 0
      ! dG/dq^n+1 del[q] = - G(q^n*)
      do itr_nlin = 1, 1
        !- uv (MOMX, MOMY) system
        call PROF_rapstart( 'hevi_cal_vi_ax_uv', 3)
        call vi_eval_Ax_uv( MOMX_dt, MOMY_dt, vi_gpu%alph, b_uv, del_flux, & ! (out), (inout), (out), (work)
          PROG_VARS, MOMX_, MOMY_,                                         & ! (in)
          DENS_hyd, THERM_hyd, Rtot, CPtot, CVtot, vi_gpu%GsqrtV,          & ! (in)
          vi_gpu%vmapM, vi_gpu%vmapP,                                      & ! (in)
          impl_fac, cal_alph, .true.,                                      & ! (in)
          lmesh, elem                                                      ) ! (in)
        !$acc wait(1)
        call PROF_rapend( 'hevi_cal_vi_ax_uv', 3)
        if ( cal_alph .and. store%alph%reuse_enabled ) call store%alph%set_valid()
        cal_alph = .false. ! alpha of q^n is kept in the later iterations

        ! The LU factors are constructed at the first solve in a step and reused in the later solves
        ! (if the reuse is enabled).
        uv_construct = .not. store%uv%reusable( impl_fac )
        if ( uv_construct ) then
          call PROF_rapstart( 'hevi_cal_vi_lin_uv', 3)
        else
          call PROF_rapstart( 'hevi_cal_vi_reuse_uv', 3)
        end if
        call vi_solve_uv( PROG_VARS, b_uv,                                 & ! (inout)
          vi_gpu%D_uv, vi_gpu%L_uv, vi_gpu%G_uv,                           & ! (inout)
          vi_gpu%alph, vi_gpu%GsqrtV, impl_fac, uv_construct,              & ! (in)
          lmesh, elem                                                      ) ! (in)
        !$acc wait(1)
        if ( uv_construct ) then
          if ( store%uv%reuse_enabled ) call store%uv%set_valid( impl_fac )
          call PROF_rapend( 'hevi_cal_vi_lin_uv', 3)
        else
          call PROF_rapend( 'hevi_cal_vi_reuse_uv', 3)
        end if

        !- (DENS, MOMZ, RHOT) system
        var3_construct = .not. store%var3%reusable( impl_fac )

        call PROF_rapstart( 'hevi_cal_vi_ax', 3)
        call vi_eval_Ax( DENS_dt, MOMZ_dt, RHOT_dt, b, WT, POT, DPDRHOT,   & ! (out)
          Flux, del_flux,                                                  & ! (work)
          vi_gpu%alph, PROG_VARS, DDENS_, MOMZ_, DRHOT_,                   & ! (in)
          DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,               & ! (in)
          vi_gpu%GsqrtV, vi_gpu%vmapM, vi_gpu%vmapP,                       & ! (in)
          impl_fac, .true., var3_construct,                                & ! (in)
          lmesh, elem                                                      ) ! (in)
        !$acc wait(1)
        call PROF_rapend( 'hevi_cal_vi_ax', 3)

        if ( var3_construct ) then
          call PROF_rapstart( 'hevi_cal_vi_fused', 3)
        else
          call PROF_rapstart( 'hevi_cal_vi_reuse', 3)
        end if
        call vi_solve( PROG_VARS, b,                                       & ! (inout)
          vi_gpu%A3, vi_gpu%ipiv3, vi_gpu%L3, vi_gpu%G3,                   & ! (inout)
          WT, POT, DPDRHOT, vi_gpu%alph, vi_gpu%GsqrtV,                    & ! (in)
          impl_fac, var3_construct,                                        & ! (in)
          lmesh, elem                                                      ) ! (in)
        !$acc wait(1)
        if ( var3_construct ) then
          if ( store%var3%reuse_enabled ) call store%var3%set_valid( impl_fac )
          call PROF_rapend( 'hevi_cal_vi_fused', 3)
        else
          call PROF_rapend( 'hevi_cal_vi_reuse', 3)
        end if
      end do ! itr nlin

      call PROF_rapend( 'hevi_cal_vi_itr', 3)
    end if

    call PROF_rapstart( 'hevi_cal_vi_retrun_var', 3)
    if ( abs(impl_fac) > 0.0_RP ) then
      call vi_cal_tend( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, & ! (out)
        PROG_VARS, DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,              & ! (in)
        impl_fac, Np, Ne, lmesh%NeA                                  ) ! (in)
    else
      call vi_eval_Ax_uv( MOMX_dt, MOMY_dt, vi_gpu%alph, b_uv, del_flux, & ! (out), (inout), (out), (work)
        PROG_VARS, MOMX_, MOMY_,                                         & ! (in)
        DENS_hyd, THERM_hyd, Rtot, CPtot, CVtot, vi_gpu%GsqrtV,          & ! (in)
        vi_gpu%vmapM, vi_gpu%vmapP,                                      & ! (in)
        impl_fac, cal_alph, .false.,                                     & ! (in)
        lmesh, elem                                                      ) ! (in)
      if ( cal_alph .and. store%alph%reuse_enabled ) call store%alph%set_valid()

      call vi_eval_Ax( DENS_dt, MOMZ_dt, RHOT_dt, b, WT, POT, DPDRHOT,   & ! (out)
        Flux, del_flux,                                                  & ! (work)
        vi_gpu%alph, PROG_VARS, DDENS_, MOMZ_, DRHOT_,                   & ! (in)
        DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,               & ! (in)
        vi_gpu%GsqrtV, vi_gpu%vmapM, vi_gpu%vmapP,                       & ! (in)
        impl_fac, .false., .false.,                                      & ! (in)
        lmesh, elem                                                      ) ! (in)
    end if
    !$acc wait(1)
    call PROF_rapend( 'hevi_cal_vi_retrun_var', 3)

    !$acc end data

    deallocate( b_uv, b, WT, POT, DPDRHOT )

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi_gpu

  !> Set the variables of the implicit solver to q^n. The kernel is launched asynchronously (async(1)).
!OCL SERIAL
  subroutine vi_set_prog_vars( PROG_VARS,     & ! (out)
    DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_, & ! (in)
    Np, Ne, NeA                               ) ! (in)
    implicit none
    integer, intent(in) :: Np, Ne, NeA
    real(RP), intent(out) :: PROG_VARS(Np,Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DDENS0_(Np,NeA)
    real(RP), intent(in) :: MOMX0_(Np,NeA)
    real(RP), intent(in) :: MOMY0_(Np,NeA)
    real(RP), intent(in) :: MOMZ0_(Np,NeA)
    real(RP), intent(in) :: DRHOT0_(Np,NeA)

    integer :: ke, p
    !------------------------------------------------------------------------

    !$acc parallel loop gang present(PROG_VARS, DDENS0_, MOMX0_, MOMY0_, MOMZ0_, DRHOT0_) async(1)
    do ke=1, Ne
      !$acc loop vector
      do p=1, Np
        PROG_VARS(p,ke,DENS_VID) = DDENS0_(p,ke)
        PROG_VARS(p,ke,MOMX_VID) = MOMX0_ (p,ke)
        PROG_VARS(p,ke,MOMY_VID) = MOMY0_ (p,ke)
        PROG_VARS(p,ke,MOMZ_VID) = MOMZ0_ (p,ke)
        PROG_VARS(p,ke,RHOT_VID) = DRHOT0_(p,ke)
      end do
    end do

    return
  end subroutine vi_set_prog_vars

  !> Calculate the tendencies with the implicit contribution from the solution of the implicit solver.
  !! The kernel is launched asynchronously (async(1)).
!OCL SERIAL
  subroutine vi_cal_tend( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, & ! (out)
    PROG_VARS, DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_,                    & ! (in)
    impl_fac, Np, Ne, NeA                                              ) ! (in)
    implicit none
    integer, intent(in) :: Np, Ne, NeA
    real(RP), intent(out) :: DENS_dt(Np,NeA)
    real(RP), intent(out) :: MOMX_dt(Np,NeA)
    real(RP), intent(out) :: MOMY_dt(Np,NeA)
    real(RP), intent(out) :: MOMZ_dt(Np,NeA)
    real(RP), intent(out) :: RHOT_dt(Np,NeA)
    real(RP), intent(in) :: PROG_VARS(Np,Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DDENS_(Np,NeA)
    real(RP), intent(in) :: MOMX_(Np,NeA)
    real(RP), intent(in) :: MOMY_(Np,NeA)
    real(RP), intent(in) :: MOMZ_(Np,NeA)
    real(RP), intent(in) :: DRHOT_(Np,NeA)
    real(RP), intent(in) :: impl_fac

    integer :: ke, p
    !------------------------------------------------------------------------

    !$acc parallel loop gang present(PROG_VARS, DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
    !$acc   DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_) async(1)
    do ke=1, Ne
      !$acc loop vector
      do p=1, Np
        DENS_dt(p,ke) = ( PROG_VARS(p,ke,DENS_VID) - DDENS_(p,ke) ) / impl_fac
        MOMX_dt(p,ke) = ( PROG_VARS(p,ke,MOMX_VID) - MOMX_ (p,ke) ) / impl_fac
        MOMY_dt(p,ke) = ( PROG_VARS(p,ke,MOMY_VID) - MOMY_ (p,ke) ) / impl_fac
        MOMZ_dt(p,ke) = ( PROG_VARS(p,ke,MOMZ_VID) - MOMZ_ (p,ke) ) / impl_fac
        RHOT_dt(p,ke) = ( PROG_VARS(p,ke,RHOT_VID) - DRHOT_(p,ke) ) / impl_fac
      end do
    end do

    return
  end subroutine vi_cal_tend

end module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_gpu
