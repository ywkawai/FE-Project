!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Nonhydrostatic model / HEVI / Common (GPU)
!!
!! @par Description
!!      GPU (OpenACC) version of the parts of the vertical implicit solver of the HEVI DGM scheme
!!      (scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_2) that evaluate the action of the system
!!      matrix and the right-hand side vectors (eval_Ax and eval_Ax_uv), and that solve the uv system and the
!!      (DENS, MOMZ, RHOT) system (solve_uv and solve: construction of the matrix, solution with
!!      scale_atm_dyn_dgm_hevi_common_linalgebra_gpu, and update of the variables).
!!      As the thermodynamics equation, a density * potential temperature equation is used.
!!
!!      The vertical element operations (Dz, LiftV and VFilterPM1) act only within each vertical
!!      column of nodes. They are represented by small 1D matrices, which are extracted from the
!!      given element operation object (by applying it to unit vectors on the host), so that the
!!      same coefficients as the CPU version are used.
!!
!!      The arrays of the right-hand side vectors and the coefficients of the matrix are used only on the device:
!!      b_uv (Nnode_h1D**2, Nnode_v, 2, Ne), b (Nnode_h1D**2, 3*Nnode_v, Ne) (row index: var + 3*(pv-1)),
!!      and WT, POT, DPDRHOT (Np, Ne).
!!
!!      In the solvers of the uv system and the (DENS, MOMZ, RHOT) system, one thread handles one vertical column of
!!      nodes, (ij, ke_xy), and loops over the element layers (ke_z) sequentially. The stored matrices have the layout
!!      (icol, ...), where icol = ij + (ke_xy-1)*Nnode_h1D**2, so that the accesses of neighboring threads are coalesced.
!!      The solution methods are the same as the CPU version.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu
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
    CPdry => CONST_CPdry, &
    CVdry => CONST_CVdry, &
    PRES00 => CONST_PRE00

  use scale_element_base, only: ElementBase3D
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_localmesh_3d, only: LocalMesh3D

  use scale_atm_dyn_dgm_hevi_common_linalgebra_gpu, only: &
    atm_dyn_dgm_hevi_common_linalgebra_gpu_is_supported, &
    atm_dyn_dgm_hevi_common_linalgebra_gpu_solve_uv,     &
    atm_dyn_dgm_hevi_common_linalgebra_gpu_solve_var3
  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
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
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_setup_vops
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_final
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_cal_GsqrtV_gpu
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv_gpu
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_gpu
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv_gpu
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_gpu

  !-----------------------------------------------------------------------------
  !
  !++ Private variables
  !
  !> 1D matrices of the vertical element operations (on the host and the device)
  logical :: vops_initialized = .false.
  integer :: vops_Nnode_v = -1
  real(RP), allocatable :: Dz1D(:,:)     !< Dz:         out(k) = sum_kk Dz1D(k,kk) * in(kk)
  real(RP), allocatable :: IPM1_1D(:,:)  !< VFilterPM1: out(k) = sum_kk IPM1_1D(k,kk) * in(kk)
  real(RP), allocatable :: LiftV1D(:,:)  !< LiftV:      out(k) = LiftV1D(k,1) * flux(bottom face) + LiftV1D(k,2) * flux(top face)
  !> 1D matrices used in the construction of the var3 system. They are taken from the same arrays as the CPU version
  !! (elem%Dx3 and IntrpMat_VPOrdM1 at the first horizontal node; see atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve).
  real(RP), allocatable :: Dx3_1D(:,:)   !< Dx3_1D(pv,pv2) = elem%Dx3(p(pv), Colmask(pv2))
  real(RP), allocatable :: IPMv_1D(:,:)  !< IPMv_1D(pv,pv2) = IntrpMat_VPOrdM1(p(pv), Colmask(pv2))

  integer, parameter :: IVAR_DENS = 1  !< Index of DENS in the work arrays of the var3 system
  integer, parameter :: IVAR_MOMZ = 2  !< Index of MOMZ in the work arrays of the var3 system
  integer, parameter :: IVAR_RHOT = 3  !< Index of RHOT in the work arrays of the var3 system

contains
  !-----------------------------------------------------------------------------

  !> Extract the 1D matrices of the vertical element operations (Dz, VFilterPM1 and LiftV)
  !! by applying the given element operation object to unit vectors (on the host),
  !! and transfer them to the device. Called at the first call of the vertical implicit solver.
  !! The operations are assumed to act only within each vertical column of nodes (tensor-product elements).
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_setup_vops( element3D_operation, elem )
    implicit none
    class(ElementOperationBase3D), intent(in) :: element3D_operation
    class(ElementBase3D), intent(in) :: elem

    real(RP) :: vec_in(elem%Np), vec_out(elem%Np)
    real(RP) :: vec_in_f(elem%NfpTot)
    integer :: Nh2, Nv, fs
    integer :: k, kk
    !-----------------------------------------------------

    if ( vops_initialized ) then
      if ( vops_Nnode_v /= elem%Nnode_v ) then
        LOG_ERROR("atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_setup_vops",*) 'Elements with different Nnode_v are not supported. Check!'
        call PRC_abort
      end if
      return
    end if

    if ( .not. atm_dyn_dgm_hevi_common_linalgebra_gpu_is_supported( elem%Nnode_v ) ) then
      LOG_ERROR("atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_setup_vops",*) 'Unsupported Nnode_v: ', elem%Nnode_v
      call PRC_abort
    end if

    Nh2 = elem%Nnode_h1D**2
    Nv  = elem%Nnode_v
    fs  = elem%Nfp_h * elem%Nfaces_h  ! offset of the face nodes of the bottom face

    allocate( Dz1D(Nv,Nv), IPM1_1D(Nv,Nv), LiftV1D(Nv,2) )
    allocate( Dx3_1D(Nv,Nv), IPMv_1D(Nv,Nv) )

    ! The first horizontal node (ij=1) is used. The coefficients do not depend on ij.
    do kk=1, Nv
      vec_in(:) = 0.0_RP
      vec_in(1+(kk-1)*Nh2) = 1.0_RP

      call element3D_operation%Dz( vec_in, vec_out )
      do k=1, Nv
        Dz1D(k,kk) = vec_out(1+(k-1)*Nh2)
      end do

      call element3D_operation%VFilterPM1( vec_in, vec_out )
      do k=1, Nv
        IPM1_1D(k,kk) = vec_out(1+(k-1)*Nh2)
      end do
    end do

    ! LiftV: the bottom face (face 5) and the top face (face 6)
    do kk=1, 2
      vec_in_f(:) = 0.0_RP
      vec_in_f(fs + 1 + (kk-1)*Nh2) = 1.0_RP
      call element3D_operation%LiftV( vec_in_f, vec_out )
      do k=1, Nv
        LiftV1D(k,kk) = vec_out(1+(k-1)*Nh2)
      end do
    end do

    ! The matrices for the construction of the var3 system (the same as the CPU version)
    do kk=1, Nv
    do k=1, Nv
      Dx3_1D(k,kk) = elem%Dx3(1+(k-1)*Nh2,elem%Colmask(kk,1))
      IPMv_1D(k,kk) = IntrpMat_VPOrdM1(1+(k-1)*Nh2,elem%Colmask(kk,1))
    end do
    end do

    !$acc enter data copyin( Dz1D, IPM1_1D, LiftV1D, Dx3_1D, IPMv_1D )

    vops_Nnode_v = Nv
    vops_initialized = .true.

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_setup_vops

  !> Finalize
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_final()
    implicit none
    !-----------------------------------------------------
    if ( vops_initialized ) then
      !$acc exit data delete( Dz1D, IPM1_1D, LiftV1D, Dx3_1D, IPMv_1D )
      deallocate( Dz1D, IPM1_1D, LiftV1D, Dx3_1D, IPMv_1D )
      vops_initialized = .false.
      vops_Nnode_v = -1
    end if
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu_final

  !-----------------------------------------------------------------------------

  !> Calculate the vertical metric factor GsqrtV (= Gsqrt / (gam^2 * GsqrtH)) on the device
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_cal_GsqrtV_gpu( GsqrtV, &
    lmesh, elem )
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(out) :: GsqrtV(elem%Np,lmesh%Ne)
    !-----------------------------------------------------

    call cal_GsqrtV_kernel( GsqrtV, &
      lmesh%Gsqrt, lmesh%GsqrtH, lmesh%gam, elem%IndexH2Dto3D, lmesh%EMap3Dto2D, &
      elem%Np, elem%Nnode_h1D**2, lmesh%Ne, lmesh%NeA, lmesh%Ne2D                )

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_cal_GsqrtV_gpu

!OCL SERIAL
  subroutine cal_GsqrtV_kernel( GsqrtV, &
    Gsqrt, GsqrtH, gam, IndexH2Dto3D, EMap3Dto2D, Np, Nh2, Ne, NeA, Ne2D )
    implicit none
    integer, intent(in) :: Np, Nh2, Ne, NeA, Ne2D
    real(RP), intent(out) :: GsqrtV(Np,Ne)
    real(RP), intent(in) :: Gsqrt(Np,NeA)
    real(RP), intent(in) :: GsqrtH(Nh2,Ne2D)
    real(RP), intent(in) :: gam(Np,NeA)
    integer, intent(in) :: IndexH2Dto3D(Np)
    integer, intent(in) :: EMap3Dto2D(Ne)

    integer :: ke, ke2D, p
    !-----------------------------------------------------

    !$acc parallel loop gang present(GsqrtV, Gsqrt, GsqrtH, gam, IndexH2Dto3D, EMap3Dto2D) async(1)
    do ke=1, Ne
      ke2D = EMap3Dto2D(ke)
      !$acc loop vector
      do p=1, Np
        GsqrtV(p,ke) = Gsqrt(p,ke) / ( gam(p,ke)**2 * GsqrtH(IndexH2Dto3D(p),ke2D) )
      end do
    end do
    return
  end subroutine cal_GsqrtV_kernel

  !-----------------------------------------------------------------------------

  !> Evaluate the action of the system matrix for the uv (MOMX, MOMY) system (GPU version of
  !! atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv).
  !! If cal_alph, the penalty coefficient alpha of the vertical numerical flux is computed from PROG_VARS;
  !! otherwise, the given alpha is used. If cal_b, the right-hand side vectors b_uv are also computed.
  !! All the arrays should be present on the device. The kernels are launched asynchronously (async(1)).
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv_gpu( &
    MOMX_t, MOMY_t,                                          & ! (out)
    alph,                                                    & ! (inout)
    b_uv,                                                    & ! (out)
    del_flux,                                                & ! (work)
    PROG_VARS, MOMX00, MOMY00,                               & ! (in)
    DENS_hyd, THERM_hyd, Rtot, CPtot, CVtot, GsqrtV,         & ! (in)
    vmapM, vmapP,                                            & ! (in)
    impl_fac, cal_alph, cal_b,                               & ! (in)
    lmesh, elem                                              ) ! (in)
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(out) :: MOMX_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMY_t(elem%Np,lmesh%NeA)
    real(RP), intent(inout) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) :: b_uv(elem%Nnode_h1D**2,elem%Nnode_v,2,lmesh%Ne)
    real(RP), intent(out) :: del_flux(elem%Nfp_v*2,2,lmesh%Ne)
    real(RP), intent(in) :: PROG_VARS(elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in) :: MOMX00(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMY00(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: THERM_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: Rtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: CPtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: CVtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: GsqrtV(elem%Np*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    logical, intent(in) :: cal_alph
    logical, intent(in) :: cal_b
    !-----------------------------------------------------

    call vi_cal_del_flux_dyn_uv_gpu( del_flux, alph,                     & ! (out), (inout)
      cal_alph, PROG_VARS,                                               & ! (in)
      DENS_hyd, THERM_hyd, Rtot, CPtot, CVtot,                           & ! (in)
      lmesh%GIJ(:,:,1,1), lmesh%GIJ(:,:,1,2), lmesh%GIJ(:,:,2,2),        & ! (in)
      lmesh%gam, GsqrtV, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),             & ! (in)
      lmesh%normal_fn(:,:,3), lmesh%Fscale, vmapM, vmapP,                & ! (in)
      elem%IndexH2Dto3D_bnd, lmesh%EMap3Dto2D,                           & ! (in)
      elem%Np, elem%NfpTot, elem%Nfp_v, elem%Nfp_h * elem%Nfaces_h,      & ! (in)
      lmesh%Ne, lmesh%NeA, lmesh%Ne2D                                    ) ! (in)

    call eval_Ax_uv_kernel( MOMX_t, MOMY_t, b_uv,         & ! (out)
      del_flux, PROG_VARS, MOMX00, MOMY00, GsqrtV,        & ! (in)
      LiftV1D, impl_fac, cal_b,                           & ! (in)
      elem%Nnode_h1D**2, elem%Nnode_v, elem%Np,           & ! (in)
      lmesh%Ne, lmesh%NeA                                 ) ! (in)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv_gpu

!OCL SERIAL
  subroutine eval_Ax_uv_kernel( MOMX_t, MOMY_t, b_uv, &
    del_flux, PROG_VARS, MOMX00, MOMY00, GsqrtV,      &
    LiftV1D_, impl_fac, cal_b,                        &
    Nh2, Nv, Np, Ne, NeA                              )
    implicit none
    integer, intent(in) :: Nh2, Nv, Np, Ne, NeA
    real(RP), intent(out) :: MOMX_t(Nh2,Nv,NeA)
    real(RP), intent(out) :: MOMY_t(Nh2,Nv,NeA)
    real(RP), intent(out) :: b_uv(Nh2,Nv,2,Ne)
    real(RP), intent(in) :: del_flux(Nh2,2,2,Ne)   ! (ij, bottom/top face, var, ke)
    real(RP), intent(in) :: PROG_VARS(Nh2,Nv,Ne,PRGVAR_NUM)
    real(RP), intent(in) :: MOMX00(Nh2,Nv,NeA)
    real(RP), intent(in) :: MOMY00(Nh2,Nv,NeA)
    real(RP), intent(in) :: GsqrtV(Nh2,Nv,Ne)
    real(RP), intent(in) :: LiftV1D_(Nv,2)
    real(RP), intent(in) :: impl_fac
    logical, intent(in) :: cal_b

    integer :: ke, pv, ph
    real(RP) :: RGsqrtV, lift_x, lift_y
    real(RP) :: momx_t_, momy_t_
    !-----------------------------------------------------

    !$acc parallel loop gang collapse(2) &
    !$acc   present(MOMX_t, MOMY_t, b_uv, del_flux, PROG_VARS, MOMX00, MOMY00, GsqrtV, LiftV1D_) async(1)
    do ke=1, Ne
    do pv=1, Nv
      !$acc loop vector
      do ph=1, Nh2
        lift_x = LiftV1D_(pv,1) * del_flux(ph,1,1,ke) &
               + LiftV1D_(pv,2) * del_flux(ph,2,1,ke)
        lift_y = LiftV1D_(pv,1) * del_flux(ph,1,2,ke) &
               + LiftV1D_(pv,2) * del_flux(ph,2,2,ke)

        RGsqrtV = 1.0_RP / GsqrtV(ph,pv,ke)
        momx_t_ = - lift_x * RGsqrtV
        momy_t_ = - lift_y * RGsqrtV
        MOMX_t(ph,pv,ke) = momx_t_
        MOMY_t(ph,pv,ke) = momy_t_

        if ( cal_b ) then
          b_uv(ph,pv,1,ke) = impl_fac * momx_t_              &
                            - PROG_VARS(ph,pv,ke,MOMX_VID)    &
                            + MOMX00(ph,pv,ke)
          b_uv(ph,pv,2,ke) = impl_fac * momy_t_              &
                            - PROG_VARS(ph,pv,ke,MOMY_VID)    &
                            + MOMY00(ph,pv,ke)
        end if
      end do
    end do
    end do

    return
  end subroutine eval_Ax_uv_kernel

  !> Calculate the element boundary fluxes of the uv system at the vertical faces (GPU version of vi_cal_del_flux_dyn_uv).
  !! del_flux(fpv,var,ke): fpv = 1..Nfp_v (bottom face), Nfp_v+1..2*Nfp_v (top face).
!OCL SERIAL
  subroutine vi_cal_del_flux_dyn_uv_gpu( del_flux, alph,  & ! (out), (inout)
    cal_alph, PVARS_,                                     & ! (in)
    DENS_hyd, THERM_hyd, Rtot, CPtot, CVtot,              & ! (in)
    G11, G12, G22, gam, GsqrtV, G13, G23,                 & ! (in)
    nz, Fscale, vmapM, vmapP, iM2Dto3D, EMap3Dto2D,       & ! (in)
    Np, NfpTot, Nfp_v, fs0, Ne, NeA, Ne2D                 ) ! (in)
    implicit none
    integer, intent(in) :: Np, NfpTot, Nfp_v, fs0, Ne, NeA, Ne2D
    real(RP), intent(out) :: del_flux(Nfp_v*2,2,Ne)
    real(RP), intent(inout) :: alph(NfpTot,Ne)
    logical, intent(in) :: cal_alph
    real(RP), intent(in) :: PVARS_(Np*Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DENS_hyd(Np*NeA)
    real(RP), intent(in) :: THERM_hyd(Np*NeA)
    real(RP), intent(in) :: Rtot(Np*NeA)
    real(RP), intent(in) :: CPtot(Np*NeA)
    real(RP), intent(in) :: CVtot(Np*NeA)
    real(RP), intent(in) :: G11(Nfp_v,Ne2D)
    real(RP), intent(in) :: G12(Nfp_v,Ne2D)
    real(RP), intent(in) :: G22(Nfp_v,Ne2D)
    real(RP), intent(in) :: gam(Np*NeA)
    real(RP), intent(in) :: GsqrtV(Np*Ne)
    real(RP), intent(in) :: G13(Np*NeA)
    real(RP), intent(in) :: G23(Np*NeA)
    real(RP), intent(in) :: nz(NfpTot,Ne)
    real(RP), intent(in) :: Fscale(NfpTot,Ne)
    integer, intent(in) :: vmapM(NfpTot,Ne)
    integer, intent(in) :: vmapP(NfpTot,Ne)
    integer, intent(in) :: iM2Dto3D(NfpTot)
    integer, intent(in) :: EMap3Dto2D(Ne)

    integer :: ke, ke2D, fp, fpv, iM, iP, ij2D
    real(RP) :: gamm, rP0
    real(RP) :: rgam2_M, rgam2_P
    real(RP) :: RGsqrtV_M, RGsqrtV_P
    real(RP) :: G13_M, G13_P, G23_M, G23_P
    real(RP) :: MOMX0_M, MOMX0_P, MOMY0_M, MOMY0_P
    real(RP) :: rdens0_M, rdens0_P
    real(RP) :: wt0_M, wt0_P
    real(RP) :: pres0_M, pres0_P
    real(RP) :: G11_, G12_, G22_
    real(RP) :: Gxz_M, Gxz_P, Gyz_M, Gyz_P
    real(RP) :: Gnn_M, Gnn_P
    real(RP) :: nz_, tmp1
    !-----------------------------------------------------

    gamm = CpDry / CvDry
    rP0  = 1.0_RP / PRES00

    !$acc parallel loop gang &
    !$acc   present(del_flux, alph, PVARS_, DENS_hyd, THERM_hyd, Rtot, CPtot, CVtot, &
    !$acc           G11, G12, G22, gam, GsqrtV, G13, G23, nz, Fscale, vmapM, vmapP,  &
    !$acc           iM2Dto3D, EMap3Dto2D) async(1)
    do ke=1, Ne
      ke2D = EMap3Dto2D(ke)

      if ( cal_alph ) then
        !$acc loop vector
        do fp=1, fs0
          alph(fp,ke) = 0.0_RP
        end do
      end if

      !$acc loop vector
      do fpv=1, Nfp_v*2
        fp = fs0 + fpv
        iM = vmapM(fp,ke); iP = vmapP(fp,ke)

        if ( cal_alph ) then
          nz_ = nz(fp,ke)
          rgam2_M = 1.0_RP / gam(iM)**2
          rgam2_P = 1.0_RP / gam(iP)**2
          RGsqrtV_M = 1.0_RP / GsqrtV(iM)
          RGsqrtV_P = 1.0_RP / GsqrtV(iP)

          G13_M = G13(iM); G13_P = G13(iP)
          G23_M = G23(iM); G23_P = G23(iP)

          MOMX0_M = PVARS_(iM,MOMX_VID); MOMX0_P = PVARS_(iP,MOMX_VID)
          MOMY0_M = PVARS_(iM,MOMY_VID); MOMY0_P = PVARS_(iP,MOMY_VID)

          rdens0_M = 1.0_RP / ( DENS_hyd(iM) + PVARS_(iM,DENS_VID) )
          rdens0_P = 1.0_RP / ( DENS_hyd(iP) + PVARS_(iP,DENS_VID) )

          wt0_M = ( PVARS_(iM,MOMZ_VID) * RGsqrtV_M + G13_M * MOMX0_M + G23_M * MOMY0_M ) * rdens0_M
          wt0_P = ( PVARS_(iP,MOMZ_VID) * RGsqrtV_P + G13_P * MOMX0_P + G23_P * MOMY0_P ) * rdens0_P

          pres0_M = PRES00 * ( Rtot(iM) * rP0 * ( THERM_hyd(iM) + PVARS_(iM,RHOT_VID) ) )**( CPtot(iM) / CVtot(iM) )
          pres0_P = PRES00 * ( Rtot(iP) * rP0 * ( THERM_hyd(iP) + PVARS_(iP,RHOT_VID) ) )**( CPtot(iP) / CVtot(iP) )

          ij2D = iM2Dto3D(fp)
          G11_ = G11(ij2D,ke2D); G12_ = G12(ij2D,ke2D); G22_ = G22(ij2D,ke2D)

          Gxz_M = rgam2_M * ( G11_ * G13_M + G12_ * G23_M )
          Gxz_P = rgam2_P * ( G11_ * G13_P + G12_ * G23_P )
          Gyz_M = rgam2_M * ( G12_ * G13_M + G22_ * G23_M )
          Gyz_P = rgam2_P * ( G12_ * G13_P + G22_ * G23_P )

          Gnn_M = ( 1.0_RP * RGsqrtV_M**2 + G13_M * Gxz_M + G23_M * Gyz_M ) * abs( nz_ )
          Gnn_P = ( 1.0_RP * RGsqrtV_P**2 + G13_P * Gxz_P + G23_P * Gyz_P ) * abs( nz_ )

          alph(fp,ke) = nz_**2 * max( abs( wt0_M ) + sqrt( Gnn_M * gamm * pres0_M * rdens0_M ), &
                                      abs( wt0_P ) + sqrt( Gnn_P * gamm * pres0_P * rdens0_P )  )
        end if

        tmp1 = - 0.5_RP * Fscale(fp,ke) * alph(fp,ke)
        del_flux(fpv,1,ke) = tmp1 * ( GsqrtV(iP) * PVARS_(iP,MOMX_VID) - GsqrtV(iM) * PVARS_(iM,MOMX_VID) )
        del_flux(fpv,2,ke) = tmp1 * ( GsqrtV(iP) * PVARS_(iP,MOMY_VID) - GsqrtV(iM) * PVARS_(iM,MOMY_VID) )
      end do
    end do

    return
  end subroutine vi_cal_del_flux_dyn_uv_gpu

  !-----------------------------------------------------------------------------

  !> Evaluate the action of the system matrix for the (DENS, MOMZ, RHOT) system (GPU version of
  !! atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax).
  !! If cal_b, the right-hand side vectors b are also computed. If cal_mat, the inputs of
  !! the matrix construction (WT, POT, DPDRHOT) are also computed.
  !! All the arrays should be present on the device. The kernels are launched asynchronously (async(1)).
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_gpu( &
    DENS_t, MOMZ_t, RHOT_t,                                  & ! (out)
    b, WT, POT, DPDRHOT,                                     & ! (out)
    Flux, del_flux,                                          & ! (work)
    alph, PROG_VARS, DDENS00, MOMZ00, DRHOT00,               & ! (in)
    DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,       & ! (in)
    GsqrtV, vmapM, vmapP,                                    & ! (in)
    impl_fac, cal_b, cal_mat,                                & ! (in)
    lmesh, elem                                              ) ! (in)
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(out) :: DENS_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMZ_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: RHOT_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: b(elem%Nnode_h1D**2,3,elem%Nnode_v,lmesh%Ne)
    real(RP), intent(out) :: WT(elem%Np,lmesh%Ne)
    real(RP), intent(out) :: POT(elem%Np,lmesh%Ne)
    real(RP), intent(out) :: DPDRHOT(elem%Np,lmesh%Ne)
    real(RP), intent(out) :: Flux(elem%Np,3,lmesh%Ne)
    real(RP), intent(out) :: del_flux(elem%Nfp_v*2,3,lmesh%Ne)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: PROG_VARS(elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DDENS00(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMZ00(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DRHOT00(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: PRES_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: THERM_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: Rtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: CPtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: CVtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: GsqrtV(elem%Np*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    logical, intent(in) :: cal_b
    logical, intent(in) :: cal_mat
    !-----------------------------------------------------

    call vi_cal_del_flux_dyn_gpu( del_flux,                             & ! (out)
      alph, PROG_VARS,                                                  & ! (in)
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,                & ! (in)
      GsqrtV, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),                       & ! (in)
      lmesh%normal_fn(:,:,3), lmesh%Fscale, vmapM, vmapP,               & ! (in)
      elem%Np, elem%NfpTot, elem%Nfp_v, elem%Nfp_h * elem%Nfaces_h,     & ! (in)
      lmesh%Ne, lmesh%NeA, lmesh%Ne2D, lmesh%NeZ                        ) ! (in)

    call eval_Ax_flux_kernel( Flux, WT, POT, DPDRHOT,     & ! (out)
      PROG_VARS, DENS_hyd, PRES_hyd, THERM_hyd,           & ! (in)
      Rtot, CPtot, CVtot, GsqrtV,                         & ! (in)
      lmesh%GI3(:,:,1), lmesh%GI3(:,:,2), cal_mat,        & ! (in)
      elem%Nnode_h1D**2, elem%Nnode_v, elem%Np,           & ! (in)
      lmesh%Ne, lmesh%NeA                                 ) ! (in)

    call eval_Ax_tend_kernel( DENS_t, MOMZ_t, RHOT_t, b,  & ! (out)
      Flux, del_flux, PROG_VARS,                          & ! (in)
      DDENS00, MOMZ00, DRHOT00, GsqrtV,                   & ! (in)
      lmesh%Escale(:,:,3,3),                              & ! (in)
      Dz1D, IPM1_1D, LiftV1D, impl_fac, cal_b,            & ! (in)
      elem%Nnode_h1D**2, elem%Nnode_v, elem%Np,           & ! (in)
      lmesh%Ne, lmesh%NeA                                 ) ! (in)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_gpu

  !> Calculate the vertical fluxes (and the inputs of the matrix construction if cal_mat)
!OCL SERIAL
  subroutine eval_Ax_flux_kernel( Flux, WT, POT, DPDRHOT, &
    PROG_VARS, DENS_hyd, PRES_hyd, THERM_hyd,             &
    Rtot, CPtot, CVtot, GsqrtV, G13, G23, cal_mat,        &
    Nh2, Nv, Np, Ne, NeA                                  )
    implicit none
    integer, intent(in) :: Nh2, Nv, Np, Ne, NeA
    real(RP), intent(out) :: Flux(Nh2,Nv,3,Ne)
    real(RP), intent(out) :: WT(Nh2,Nv,Ne)
    real(RP), intent(out) :: POT(Nh2,Nv,Ne)
    real(RP), intent(out) :: DPDRHOT(Nh2,Nv,Ne)
    real(RP), intent(in) :: PROG_VARS(Nh2,Nv,Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DENS_hyd(Nh2,Nv,NeA)
    real(RP), intent(in) :: PRES_hyd(Nh2,Nv,NeA)
    real(RP), intent(in) :: THERM_hyd(Nh2,Nv,NeA)
    real(RP), intent(in) :: Rtot(Nh2,Nv,NeA)
    real(RP), intent(in) :: CPtot(Nh2,Nv,NeA)
    real(RP), intent(in) :: CVtot(Nh2,Nv,NeA)
    real(RP), intent(in) :: GsqrtV(Nh2,Nv,Ne)
    real(RP), intent(in) :: G13(Nh2,Nv,NeA)
    real(RP), intent(in) :: G23(Nh2,Nv,NeA)
    logical, intent(in) :: cal_mat

    integer :: ke, pv, ph
    real(RP) :: rP0
    real(RP) :: GsqrtV_, flux_dens, rhot_, pt_, dens_
    real(RP) :: CPtot_ov_CVtot
    !-----------------------------------------------------

    rP0 = 1.0_RP / PRES00

    !$acc parallel loop gang collapse(2) &
    !$acc   present(Flux, WT, POT, DPDRHOT, PROG_VARS, DENS_hyd, PRES_hyd, THERM_hyd, &
    !$acc           Rtot, CPtot, CVtot, GsqrtV, G13, G23) async(1)
    do ke=1, Ne
    do pv=1, Nv
      !$acc loop vector
      do ph=1, Nh2
        GsqrtV_ = GsqrtV(ph,pv,ke)
        flux_dens = PROG_VARS(ph,pv,ke,MOMZ_VID) &
                  + GsqrtV_ * G13(ph,pv,ke) * PROG_VARS(ph,pv,ke,MOMX_VID) &
                  + GsqrtV_ * G23(ph,pv,ke) * PROG_VARS(ph,pv,ke,MOMY_VID)

        rhot_ = THERM_hyd(ph,pv,ke) + PROG_VARS(ph,pv,ke,RHOT_VID)
        pt_ = rhot_ / ( PROG_VARS(ph,pv,ke,DENS_VID) + DENS_hyd(ph,pv,ke) )

        Flux(ph,pv,IVAR_DENS,ke) = flux_dens
        Flux(ph,pv,IVAR_RHOT,ke) = pt_ * flux_dens
        Flux(ph,pv,IVAR_MOMZ,ke) = PRES00 * ( Rtot(ph,pv,ke) * rP0 * rhot_ )**( CPtot(ph,pv,ke) / CVtot(ph,pv,ke) ) &
                                 - PRES_hyd(ph,pv,ke)

        if ( cal_mat ) then
          dens_ = DENS_hyd(ph,pv,ke) + PROG_VARS(ph,pv,ke,DENS_VID)
          POT(ph,pv,ke) = rhot_ / dens_
          WT(ph,pv,ke) = flux_dens / dens_

          CPtot_ov_CVtot = CPtot(ph,pv,ke) / CVtot(ph,pv,ke)
          DPDRHOT(ph,pv,ke) = CPtot_ov_CVtot &
                             * PRES00 * ( Rtot(ph,pv,ke) / PRES00 * rhot_ )**CPtot_ov_CVtot &
                             / rhot_
        end if
      end do
    end do
    end do

    return
  end subroutine eval_Ax_flux_kernel

  !> Calculate the tendencies (and the right-hand side vectors if cal_b) of the (DENS, MOMZ, RHOT) system
!OCL SERIAL
  subroutine eval_Ax_tend_kernel( DENS_t, MOMZ_t, RHOT_t, b, &
    Flux, del_flux, PROG_VARS,                               &
    DDENS00, MOMZ00, DRHOT00, GsqrtV, E33,                   &
    Dz1D_, IPM1_1D_, LiftV1D_, impl_fac, cal_b,              &
    Nh2, Nv, Np, Ne, NeA                                     )
    implicit none
    integer, intent(in) :: Nh2, Nv, Np, Ne, NeA
    real(RP), intent(out) :: DENS_t(Nh2,Nv,NeA)
    real(RP), intent(out) :: MOMZ_t(Nh2,Nv,NeA)
    real(RP), intent(out) :: RHOT_t(Nh2,Nv,NeA)
    real(RP), intent(out) :: b(Nh2,3,Nv,Ne)
    real(RP), intent(in) :: Flux(Nh2,Nv,3,Ne)
    real(RP), intent(in) :: del_flux(Nh2,2,3,Ne)   ! (ij, bottom/top face, var, ke)
    real(RP), intent(in) :: PROG_VARS(Nh2,Nv,Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DDENS00(Nh2,Nv,NeA)
    real(RP), intent(in) :: MOMZ00(Nh2,Nv,NeA)
    real(RP), intent(in) :: DRHOT00(Nh2,Nv,NeA)
    real(RP), intent(in) :: GsqrtV(Nh2,Nv,Ne)
    real(RP), intent(in) :: E33(Nh2,Nv,Ne)
    real(RP), intent(in) :: Dz1D_(Nv,Nv)
    real(RP), intent(in) :: IPM1_1D_(Nv,Nv)
    real(RP), intent(in) :: LiftV1D_(Nv,2)
    real(RP), intent(in) :: impl_fac
    logical, intent(in) :: cal_b

    integer :: ke, pv, ph, kk
    real(RP) :: dflux_dens, dflux_momz, dflux_rhot
    real(RP) :: lift_dens, lift_momz, lift_rhot
    real(RP) :: drho
    real(RP) :: E33_, RGsqrtV
    real(RP) :: dens_t_, momz_t_, rhot_t_
    !-----------------------------------------------------

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DENS_t, MOMZ_t, RHOT_t, b, Flux, del_flux, PROG_VARS,  &
    !$acc           DDENS00, MOMZ00, DRHOT00, GsqrtV, E33, Dz1D_, IPM1_1D_, LiftV1D_) async(1)
    do ke=1, Ne
    do pv=1, Nv
      !$acc loop vector
      do ph=1, Nh2
        dflux_dens = 0.0_RP
        dflux_momz = 0.0_RP
        dflux_rhot = 0.0_RP
        drho = 0.0_RP
        !$acc loop seq
        do kk=1, Nv
          dflux_dens = dflux_dens + Flux(ph,kk,IVAR_DENS,ke) * Dz1D_(pv,kk)
          dflux_momz = dflux_momz + Flux(ph,kk,IVAR_MOMZ,ke) * Dz1D_(pv,kk)
          dflux_rhot = dflux_rhot + Flux(ph,kk,IVAR_RHOT,ke) * Dz1D_(pv,kk)
          drho = drho + PROG_VARS(ph,kk,ke,DENS_VID) * IPM1_1D_(pv,kk)
        end do

        lift_dens = LiftV1D_(pv,1) * del_flux(ph,1,IVAR_DENS,ke) &
                  + LiftV1D_(pv,2) * del_flux(ph,2,IVAR_DENS,ke)
        lift_momz = LiftV1D_(pv,1) * del_flux(ph,1,IVAR_MOMZ,ke) &
                  + LiftV1D_(pv,2) * del_flux(ph,2,IVAR_MOMZ,ke)
        lift_rhot = LiftV1D_(pv,1) * del_flux(ph,1,IVAR_RHOT,ke) &
                  + LiftV1D_(pv,2) * del_flux(ph,2,IVAR_RHOT,ke)

        E33_ = E33(ph,pv,ke)
        RGsqrtV = 1.0_RP / GsqrtV(ph,pv,ke)

        dens_t_ = - ( E33_ * dflux_dens + lift_dens ) * RGsqrtV
        rhot_t_ = - ( E33_ * dflux_rhot + lift_rhot ) * RGsqrtV
        momz_t_ = - ( E33_ * dflux_momz + lift_momz ) * RGsqrtV &
                  - Grav * drho

        DENS_t(ph,pv,ke) = dens_t_
        MOMZ_t(ph,pv,ke) = momz_t_
        RHOT_t(ph,pv,ke) = rhot_t_

        if ( cal_b ) then
          b(ph,1,pv,ke) = impl_fac * dens_t_                 &
                         - PROG_VARS(ph,pv,ke,DENS_VID)       &
                         + DDENS00(ph,pv,ke)
          b(ph,2,pv,ke) = impl_fac * momz_t_                 &
                         - PROG_VARS(ph,pv,ke,MOMZ_VID)       &
                         + MOMZ00(ph,pv,ke)
          b(ph,3,pv,ke) = impl_fac * rhot_t_                 &
                         - PROG_VARS(ph,pv,ke,RHOT_VID)       &
                         + DRHOT00(ph,pv,ke)
        end if
      end do
    end do
    end do

    return
  end subroutine eval_Ax_tend_kernel

  !> Calculate the element boundary fluxes of the (DENS, MOMZ, RHOT) system at the vertical faces (GPU version of vi_cal_del_flux_dyn).
  !! del_flux(fpv,var,ke): fpv = 1..Nfp_v (bottom face), Nfp_v+1..2*Nfp_v (top face); var = IVAR_DENS, IVAR_MOMZ, IVAR_RHOT.
!OCL SERIAL
  subroutine vi_cal_del_flux_dyn_gpu( del_flux,         & ! (out)
    alph, PVARS_,                                       & ! (in)
    DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,  & ! (in)
    GsqrtV, G13, G23,                                   & ! (in)
    nz, Fscale, vmapM, vmapP,                           & ! (in)
    Np, NfpTot, Nfp_v, fs0, Ne, NeA, Ne2D, NeZ          ) ! (in)
    implicit none
    integer, intent(in) :: Np, NfpTot, Nfp_v, fs0, Ne, NeA, Ne2D, NeZ
    real(RP), intent(out) :: del_flux(Nfp_v*2,3,Ne)
    real(RP), intent(in) :: alph(NfpTot,Ne)
    real(RP), intent(in) :: PVARS_(Np*Ne,PRGVAR_NUM)
    real(RP), intent(in) :: DENS_hyd(Np*NeA)
    real(RP), intent(in) :: PRES_hyd(Np*NeA)
    real(RP), intent(in) :: THERM_hyd(Np*NeA)
    real(RP), intent(in) :: Rtot(Np*NeA)
    real(RP), intent(in) :: CPtot(Np*NeA)
    real(RP), intent(in) :: CVtot(Np*NeA)
    real(RP), intent(in) :: GsqrtV(Np*Ne)
    real(RP), intent(in) :: G13(Np*NeA)
    real(RP), intent(in) :: G23(Np*NeA)
    real(RP), intent(in) :: nz(NfpTot,Ne)
    real(RP), intent(in) :: Fscale(NfpTot,Ne)
    integer, intent(in) :: vmapM(NfpTot,Ne)
    integer, intent(in) :: vmapP(NfpTot,Ne)

    integer :: ke, ke_z, fp, fpv, iM, iP
    real(RP) :: rP0
    real(RP) :: GsqrtV_M, GsqrtV_P, G13_M, G13_P, G23_M, G23_P
    real(RP) :: DDENS_M, DDENS_P, MOMZ_M, MOMZ_P, DRHOT_M, DRHOT_P
    real(RP) :: MOMX_M, MOMX_P, MOMY_M, MOMY_P
    real(RP) :: dens_M, dens_P, pott_M, pott_P, dpres_M, dpres_P
    real(RP) :: MOMW_M, MOMW_P
    real(RP) :: nz_, alph_, tmp1
    !-----------------------------------------------------

    rP0 = 1.0_RP / PRES00

    !$acc parallel loop gang &
    !$acc   present(del_flux, alph, PVARS_, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot, &
    !$acc           GsqrtV, G13, G23, nz, Fscale, vmapM, vmapP) async(1)
    do ke=1, Ne
      ke_z = (ke - 1) / Ne2D + 1
      !$acc loop vector
      do fpv=1, Nfp_v*2
        fp = fs0 + fpv
        iM = vmapM(fp,ke); iP = vmapP(fp,ke)

        GsqrtV_M = GsqrtV(iM); GsqrtV_P = GsqrtV(iP)
        G13_M = G13(iM); G13_P = G13(iP)
        G23_M = G23(iM); G23_P = G23(iP)

        DDENS_M = PVARS_(iM,DENS_VID); DDENS_P = PVARS_(iP,DENS_VID)
        MOMZ_M  = PVARS_(iM,MOMZ_VID); MOMZ_P  = PVARS_(iP,MOMZ_VID)
        DRHOT_M = PVARS_(iM,RHOT_VID); DRHOT_P = PVARS_(iP,RHOT_VID)
        MOMX_M  = PVARS_(iM,MOMX_VID); MOMX_P  = PVARS_(iP,MOMX_VID)
        MOMY_M  = PVARS_(iM,MOMY_VID); MOMY_P  = PVARS_(iP,MOMY_VID)

        dens_M = DENS_hyd(iM) + DDENS_M
        dens_P = DENS_hyd(iP) + DDENS_P
        pott_M = ( THERM_hyd(iM) + DRHOT_M ) / dens_M
        pott_P = ( THERM_hyd(iP) + DRHOT_P ) / dens_P

        dpres_M = PRES00 * ( Rtot(iM) * rP0 * dens_M * pott_M )**( CPtot(iM) / CVtot(iM) ) - PRES_hyd(iM)
        dpres_P = PRES00 * ( Rtot(iP) * rP0 * dens_P * pott_P )**( CPtot(iP) / CVtot(iP) ) - PRES_hyd(iP)

        MOMW_M = MOMZ_M + GsqrtV_M * G13_M * MOMX_M + GsqrtV_M * G23_M * MOMY_M
        MOMW_P = MOMZ_P + GsqrtV_P * G13_P * MOMX_P + GsqrtV_P * G23_P * MOMY_P

        ! Boundary condition at the bottom and top of the domain
        if ( ( ke_z == 1 .or. ke_z == NeZ ) .and. iM == iP ) then
          MOMZ_P = - MOMZ_M &
                   - 2.0_RP * GsqrtV_M * ( G13_M * MOMX_M + G23_M * MOMY_M )
          MOMW_P = - MOMW_M
        end if

        nz_ = nz(fp,ke)
        alph_ = alph(fp,ke)
        tmp1 = 0.5_RP * Fscale(fp,ke)

        del_flux(fpv,IVAR_DENS,ke) = tmp1 * ( &
                  + ( MOMW_P - MOMW_M ) * nz_    &
                  - alph_ * ( GsqrtV_P * DDENS_P - GsqrtV_M * DDENS_M ) )
        del_flux(fpv,IVAR_MOMZ,ke) = tmp1 * ( &
                  + ( dpres_P - dpres_M ) * nz_  &
                  - alph_ * ( GsqrtV_P * MOMZ_P - GsqrtV_M * MOMZ_M ) )
        del_flux(fpv,IVAR_RHOT,ke) = tmp1 * ( &
                  + ( pott_P * MOMW_P - pott_M * MOMW_M ) * nz_ &
                  - alph_ * ( GsqrtV_P * DRHOT_P - GsqrtV_M * DRHOT_M ) )
      end do
    end do

    return
  end subroutine vi_cal_del_flux_dyn_gpu

  !-----------------------------------------------------------------------------

  !> Solve the uv (MOMX, MOMY) system on the device and add the solution to PROG_VARS
  !! (GPU version of atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv).
  !! The diagonal blocks of the matrix are the identity matrix plus the columns of the nodes at the bottom and top faces,
  !! and only the two columns (D) are stored.
  !! If construct, the block-tridiagonal matrix is constructed and eliminated, and the results (D, G) and the lower blocks (L)
  !! are stored. Otherwise, only the substitutions are done with the stored ones.
  !! The solution method is the same as the CPU version.
  !! All the arrays should be present on the device. The kernels are launched asynchronously (async(1)).
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv_gpu( &
    PROG_VARS, b_uv,                                         & ! (inout)
    D, L, G,                                                 & ! (inout)
    alph, GsqrtV, impl_fac, construct,                       & ! (in)
    lmesh, elem                                              ) ! (in)
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(inout) :: PROG_VARS(elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(inout) :: b_uv(elem%Nnode_h1D**2,elem%Nnode_v,2,lmesh%Ne)
    real(RP), intent(inout) :: D(elem%Nnode_h1D**2*lmesh%Ne2D,elem%Nnode_v,2,lmesh%NeZ)
    real(RP), intent(inout) :: L(elem%Nnode_h1D**2*lmesh%Ne2D,elem%Nnode_v,lmesh%NeZ)
    real(RP), intent(inout) :: G(elem%Nnode_h1D**2*lmesh%Ne2D,elem%Nnode_v,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    logical, intent(in) :: construct
    !-----------------------------------------------------

    if ( construct ) then
      call construct_uv_kernel( D, L, G,                              & ! (out)
        alph, GsqrtV, elem%Lift, lmesh%Fscale, impl_fac,              & ! (in)
        elem%Nnode_h1D**2, elem%Nnode_v, elem%Np, elem%NfpTot,        & ! (in)
        elem%Nfp_h * elem%Nfaces_h, elem%Nfp_v,                       & ! (in)
        lmesh%Ne, lmesh%Ne2D, lmesh%NeZ                               ) ! (in)
    end if

    call atm_dyn_dgm_hevi_common_linalgebra_gpu_solve_uv( &
      b_uv, D, L, G,                                                  & ! (inout)
      construct, elem%Nnode_h1D**2, elem%Nnode_v, lmesh%Ne2D, lmesh%NeZ ) ! (in)

    call update_uv_kernel( PROG_VARS,                                 & ! (inout)
      b_uv, elem%Nnode_h1D**2, elem%Nnode_v, lmesh%Ne2D, lmesh%NeZ    ) ! (in)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv_gpu

  !> Construction of the matrix of the uv system: the columns of the diagonal blocks for the nodes at the bottom and top faces
  !! without the identity matrix (D(:,:,1,:) and D(:,:,2,:)), the lower blocks (L) and the upper blocks (stored in G).
  !! The coefficients are the same as construct_block_uv of the CPU version.
!OCL SERIAL
  subroutine construct_uv_kernel( D, L, G, &
    alph, GsqrtV, Lift, Fscale, impl_fac,                          &
    Nh2, Nv, Np, NfpTot, fs0, Nfp_v, Ne, Ne2D, NeZ                 )
    implicit none
    integer, intent(in) :: Nh2, Nv, Np, NfpTot, fs0, Nfp_v, Ne, Ne2D, NeZ
    real(RP), intent(out) :: D(Nh2,Ne2D,Nv,2,NeZ)
    real(RP), intent(out) :: L(Nh2,Ne2D,Nv,NeZ)
    real(RP), intent(out) :: G(Nh2,Ne2D,Nv,NeZ)
    real(RP), intent(in) :: alph(NfpTot,Ne)
    real(RP), intent(in) :: GsqrtV(Np,Ne)
    real(RP), intent(in) :: Lift(Np,NfpTot)
    real(RP), intent(in) :: Fscale(NfpTot,Ne)
    real(RP), intent(in) :: impl_fac

    integer :: ke_xy, ij, pv, ke_z, ke
    integer :: p, fp_b, fp_t
    integer :: p_b, p_t
    real(RP) :: fac, tmp_b, tmp_t
    real(RP) :: gvP_b, gvP_t  ! GsqrtV at the outer nodes of the faces
    !-----------------------------------------------------

    !$acc parallel loop gang vector collapse(4) present(D, L, G, alph, GsqrtV, Lift, Fscale) async(1)
    do ke_z=1, NeZ
    do pv=1, Nv
    do ke_xy=1, Ne2D
    do ij=1, Nh2
      ke = ke_xy + (ke_z-1)*Ne2D
      p = ij + (pv-1)*Nh2
      fp_b = fs0 + ij          ! node on the bottom face
      fp_t = fs0 + Nfp_v + ij  ! node on the top face
      fac = 0.5_RP * impl_fac / GsqrtV(p,ke)

      ! There is no term at the bottom and top of the domain.
      tmp_b = 0.0_RP; tmp_t = 0.0_RP
      gvP_b = 0.0_RP; gvP_t = 0.0_RP
      p_b = ij               ! node of the element at the bottom face
      p_t = ij + (Nv-1)*Nh2  ! node of the element at the top face
      if ( ke_z > 1 ) then
        tmp_b = fac * Lift(p,fp_b) * Fscale(fp_b,ke) * max( alph(fp_b,ke), alph(fp_t,ke-Ne2D) )
        gvP_b = GsqrtV(p_t,ke-Ne2D)
      end if
      if ( ke_z < NeZ ) then
        tmp_t = fac * Lift(p,fp_t) * Fscale(fp_t,ke) * max( alph(fp_t,ke), alph(fp_b,ke+Ne2D) )
        gvP_t = GsqrtV(p_b,ke+Ne2D)
      end if

      D(ij,ke_xy,pv,1,ke_z) = tmp_b * GsqrtV(p_b,ke)
      D(ij,ke_xy,pv,2,ke_z) = tmp_t * GsqrtV(p_t,ke)
      L(ij,ke_xy,pv,ke_z) = - tmp_b * gvP_b
      G(ij,ke_xy,pv,ke_z) = - tmp_t * gvP_t
    end do
    end do
    end do
    end do
    return
  end subroutine construct_uv_kernel

  !> Add the solution of the uv system to PROG_VARS
!OCL SERIAL
  subroutine update_uv_kernel( PROG_VARS, b_uv, Nh2, Nv, Ne2D, NeZ )
    implicit none
    integer, intent(in) :: Nh2, Nv, Ne2D, NeZ
    real(RP), intent(inout) :: PROG_VARS(Nh2,Nv,Ne2D,NeZ,PRGVAR_NUM)
    real(RP), intent(in) :: b_uv(Nh2,Nv,2,Ne2D,NeZ)

    integer :: ke_xy, ke_z, pv, ij
    !-----------------------------------------------------

    !$acc parallel loop gang vector collapse(4) present(PROG_VARS, b_uv) async(1)
    do ke_z=1, NeZ
    do ke_xy=1, Ne2D
    do pv=1, Nv
    do ij=1, Nh2
      PROG_VARS(ij,pv,ke_xy,ke_z,MOMX_VID) = PROG_VARS(ij,pv,ke_xy,ke_z,MOMX_VID) + b_uv(ij,pv,1,ke_xy,ke_z)
      PROG_VARS(ij,pv,ke_xy,ke_z,MOMY_VID) = PROG_VARS(ij,pv,ke_xy,ke_z,MOMY_VID) + b_uv(ij,pv,2,ke_xy,ke_z)
    end do
    end do
    end do
    end do
    return
  end subroutine update_uv_kernel

  !-----------------------------------------------------------------------------

  !> Solve the (DENS, MOMZ, RHOT) system on the device and add the solution to PROG_VARS
  !! (GPU version of atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve).
  !! If construct, the block-tridiagonal matrix is constructed and factorized column by column, and the LU factors (A, ipiv),
  !! the lower blocks (L) and D'^-1 U (G) are stored (GPU version of vi_solve_fused).
  !! Otherwise, only the substitutions are done with the stored ones (GPU version of vi_solve_reuse).
  !! The right-hand side vectors b have the layout (Nnode_h1D**2, 3*Nnode_v, Ne), where the row index is var + 3*(pv-1).
  !! All the arrays should be present on the device. The kernel is launched asynchronously (async(1)).
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_gpu( &
    PROG_VARS, b,                                            & ! (inout)
    A, ipiv, L, G,                                           & ! (inout)
    WT, POT, DPDRHOT, alph, GsqrtV, impl_fac, construct,     & ! (in)
    lmesh, elem                                              ) ! (in)
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(inout) :: PROG_VARS(elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(inout) :: b(elem%Nnode_h1D**2,3*elem%Nnode_v,lmesh%Ne)
    real(RP), intent(inout) :: A(elem%Nnode_h1D**2*lmesh%Ne2D,3*elem%Nnode_v,3*elem%Nnode_v,lmesh%NeZ)
    integer,  intent(inout) :: ipiv(elem%Nnode_h1D**2*lmesh%Ne2D,3*elem%Nnode_v,lmesh%NeZ)
    real(RP), intent(inout) :: L(elem%Nnode_h1D**2*lmesh%Ne2D,3*elem%Nnode_v,3,lmesh%NeZ)
    real(RP), intent(inout) :: G(elem%Nnode_h1D**2*lmesh%Ne2D,3*elem%Nnode_v,3,lmesh%NeZ)
    real(RP), intent(in) :: WT(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: POT(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: DPDRHOT(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    logical, intent(in) :: construct
    !-----------------------------------------------------

    if ( construct ) then
      call construct_var3_kernel( A, L, G,                            & ! (inout)
        WT, POT, DPDRHOT, alph, GsqrtV,                               & ! (in)
        lmesh%normal_fn(:,:,3), lmesh%Escale(:,:,3,3), elem%Lift,     & ! (in)
        lmesh%Fscale, Dx3_1D, IPMv_1D, impl_fac,                      & ! (in)
        elem%Nnode_h1D**2, elem%Nnode_v, elem%Np, elem%NfpTot,        & ! (in)
        elem%Nfp_h * elem%Nfaces_h, elem%Nfp_v,                       & ! (in)
        lmesh%Ne, lmesh%Ne2D, lmesh%NeZ                               ) ! (in)
    end if

    call atm_dyn_dgm_hevi_common_linalgebra_gpu_solve_var3( &
      b, A, ipiv, L, G,                                               & ! (inout)
      construct, elem%Nnode_h1D**2, elem%Nnode_v, lmesh%Ne2D, lmesh%NeZ ) ! (in)

    call update_var3_kernel( PROG_VARS,                               & ! (inout)
      b, elem%Nnode_h1D**2, elem%Nnode_v, lmesh%Ne2D, lmesh%NeZ       ) ! (in)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_gpu

  !> Construction of the matrix of the var3 system: the diagonal blocks (A), the lower blocks (L) and the upper blocks (stored in G).
  !! The arithmetic is the same as construct_block of the CPU version.
!OCL SERIAL
  subroutine construct_var3_kernel( A, L, G,                        &
    WT, POT, DPDRHOT, alph, GsqrtV, nz, E33, Lift, Fscale,          &
    Dx3_1D_, IPMv_1D_, impl_fac,                                    &
    Nh2, Nv, Np, NfpTot, fs0, Nfp_v, Ne, Ne2D, NeZ                  )
    implicit none
    integer, intent(in) :: Nh2, Nv, Np, NfpTot, fs0, Nfp_v, Ne, Ne2D, NeZ
    real(RP), intent(inout) :: A(Nh2*Ne2D,3*Nv,3*Nv,NeZ)
    real(RP), intent(inout) :: L(Nh2*Ne2D,3*Nv,3,NeZ)
    real(RP), intent(inout) :: G(Nh2*Ne2D,3*Nv,3,NeZ)
    real(RP), intent(in) :: WT(Np,Ne)
    real(RP), intent(in) :: POT(Np,Ne)
    real(RP), intent(in) :: DPDRHOT(Np,Ne)
    real(RP), intent(in) :: alph(NfpTot,Ne)
    real(RP), intent(in) :: GsqrtV(Np,Ne)
    real(RP), intent(in) :: nz(NfpTot,Ne)
    real(RP), intent(in) :: E33(Np,Ne)
    real(RP), intent(in) :: Lift(Np,NfpTot)
    real(RP), intent(in) :: Fscale(NfpTot,Ne)
    real(RP), intent(in) :: Dx3_1D_(Nv,Nv)
    real(RP), intent(in) :: IPMv_1D_(Nv,Nv)
    real(RP), intent(in) :: impl_fac

    integer :: ke_xy, ij, icol, ke_z, ke, ke_z2, ke_2
    integer :: pv, pv2, pv1, pvn, f1, f2, fp, fp2
    integer :: p, q, q1, q2
    integer :: r0, c0
    real(RP) :: rdz, fac_dz, id_, fac, tmp1, tmp1_P, tmp2
    logical :: bc_flag
    !-----------------------------------------------------

    !$acc parallel loop gang vector collapse(3) &
    !$acc   present(A, L, G, WT, POT, DPDRHOT, alph, GsqrtV, nz, E33, Lift, Fscale, Dx3_1D_, IPMv_1D_) async(1)
    do ke_z=1, NeZ
    do ke_xy=1, Ne2D
    do ij=1, Nh2
      icol = ij + (ke_xy-1)*Nh2
      ke = ke_xy + (ke_z-1)*Ne2D

      !-- construct_block: the diagonal block A (volume terms)
      !$acc loop seq
      do pv=1, Nv
        p = ij + (pv-1)*Nh2
        rdz = E33(p,ke) / GsqrtV(p,ke)
        r0 = 3*(pv-1)
        !$acc loop seq
        do pv2=1, Nv
          q = ij + (pv2-1)*Nh2
          c0 = 3*(pv2-1)
          if ( pv == pv2 ) then
            id_ = 1.0_RP
          else
            id_ = 0.0_RP
          end if
          fac_dz = rdz * ( impl_fac * Dx3_1D_(pv,pv2) )
          ! DDENS
          A(icol,r0+IVAR_DENS,c0+IVAR_DENS,ke_z) = id_
          A(icol,r0+IVAR_DENS,c0+IVAR_MOMZ,ke_z) = fac_dz
          A(icol,r0+IVAR_DENS,c0+IVAR_RHOT,ke_z) = 0.0_RP
          ! MOMZ
          A(icol,r0+IVAR_MOMZ,c0+IVAR_MOMZ,ke_z) = id_
          A(icol,r0+IVAR_MOMZ,c0+IVAR_DENS,ke_z) = impl_fac * Grav * IPMv_1D_(pv,pv2)
          A(icol,r0+IVAR_MOMZ,c0+IVAR_RHOT,ke_z) = fac_dz * DPDRHOT(q,ke)
          ! DRHOT
          A(icol,r0+IVAR_RHOT,c0+IVAR_DENS,ke_z) = - fac_dz * POT(q,ke) * WT(q,ke)
          A(icol,r0+IVAR_RHOT,c0+IVAR_MOMZ,ke_z) =   fac_dz * POT(q,ke)
          A(icol,r0+IVAR_RHOT,c0+IVAR_RHOT,ke_z) = id_ + fac_dz * WT(q,ke)
        end do
      end do

      !-- construct_block: the face terms of A, the lower block (L) and the upper block (stored in G)
      !$acc loop seq
      do f1=1, 2
        if ( f1 == 1 ) then
          ke_z2 = max(ke_z-1,1)
          pv1 = 1; pvn = Nv; f2 = 2
        else
          ke_z2 = min(ke_z+1,NeZ)
          pv1 = Nv; pvn = 1; f2 = 1
        end if
        ke_2 = ke_xy + (ke_z2-1)*Ne2D
        bc_flag = ( ke_z == 1 .and. f1 == 1 ) .or. ( ke_z == NeZ .and. f1 == 2 )
        if ( bc_flag ) then
          pvn = pv1; f2 = f1
        end if
        fp  = fs0 + (f1-1)*Nfp_v + ij
        fp2 = fs0 + (f2-1)*Nfp_v + ij
        q1 = ij + (pv1-1)*Nh2  ! node at the face in this element
        q2 = ij + (pvn-1)*Nh2  ! node at the face in the neighboring element
        c0 = 3*(pv1-1)

        !$acc loop seq
        do pv=1, Nv
          p = ij + (pv-1)*Nh2
          r0 = 3*(pv-1)
          fac  = 0.5_RP * impl_fac / GsqrtV(p,ke) * Lift(p,fp) * Fscale(fp,ke)
          tmp1 = fac * max( alph(fp,ke), alph(fp2,ke_2) )
          tmp1_P = tmp1 * GsqrtV(q2,ke_2) ! penalty term, for q in the neighboring element
          tmp1   = tmp1 * GsqrtV(q1,ke)   ! penalty term, for q in this element
          tmp2 = fac * nz(fp,ke)

          if ( bc_flag ) then
            A(icol,r0+IVAR_RHOT,c0+IVAR_DENS,ke_z) = A(icol,r0+IVAR_RHOT,c0+IVAR_DENS,ke_z) + 2.0_RP * tmp2 * POT(q1,ke) * WT(q1,ke)
            A(icol,r0+IVAR_DENS,c0+IVAR_MOMZ,ke_z) = A(icol,r0+IVAR_DENS,c0+IVAR_MOMZ,ke_z) - 2.0_RP * tmp2
            A(icol,r0+IVAR_MOMZ,c0+IVAR_MOMZ,ke_z) = A(icol,r0+IVAR_MOMZ,c0+IVAR_MOMZ,ke_z) + 2.0_RP * tmp1
            A(icol,r0+IVAR_RHOT,c0+IVAR_MOMZ,ke_z) = A(icol,r0+IVAR_RHOT,c0+IVAR_MOMZ,ke_z) - 2.0_RP * tmp2 * POT(q1,ke)
            A(icol,r0+IVAR_RHOT,c0+IVAR_RHOT,ke_z) = A(icol,r0+IVAR_RHOT,c0+IVAR_RHOT,ke_z) - 2.0_RP * tmp2 * WT(q1,ke)
          else
            A(icol,r0+IVAR_DENS,c0+IVAR_DENS,ke_z) = A(icol,r0+IVAR_DENS,c0+IVAR_DENS,ke_z) + tmp1
            A(icol,r0+IVAR_RHOT,c0+IVAR_DENS,ke_z) = A(icol,r0+IVAR_RHOT,c0+IVAR_DENS,ke_z) + tmp2 * POT(q1,ke) * WT(q1,ke)
            A(icol,r0+IVAR_DENS,c0+IVAR_MOMZ,ke_z) = A(icol,r0+IVAR_DENS,c0+IVAR_MOMZ,ke_z) - tmp2
            A(icol,r0+IVAR_MOMZ,c0+IVAR_MOMZ,ke_z) = A(icol,r0+IVAR_MOMZ,c0+IVAR_MOMZ,ke_z) + tmp1
            A(icol,r0+IVAR_RHOT,c0+IVAR_MOMZ,ke_z) = A(icol,r0+IVAR_RHOT,c0+IVAR_MOMZ,ke_z) - tmp2 * POT(q1,ke)
            A(icol,r0+IVAR_MOMZ,c0+IVAR_RHOT,ke_z) = A(icol,r0+IVAR_MOMZ,c0+IVAR_RHOT,ke_z) - tmp2 * DPDRHOT(q1,ke)
            A(icol,r0+IVAR_RHOT,c0+IVAR_RHOT,ke_z) = A(icol,r0+IVAR_RHOT,c0+IVAR_RHOT,ke_z) + tmp1 &
                                                   - tmp2 * WT(q1,ke)
            if ( f1 == 1 ) then
              L(icol,r0+IVAR_DENS,IVAR_DENS,ke_z) = - tmp1_P
              L(icol,r0+IVAR_MOMZ,IVAR_DENS,ke_z) = 0.0_RP
              L(icol,r0+IVAR_RHOT,IVAR_DENS,ke_z) = - tmp2 * POT(q2,ke_2) * WT(q2,ke_2)
              L(icol,r0+IVAR_DENS,IVAR_MOMZ,ke_z) = + tmp2
              L(icol,r0+IVAR_MOMZ,IVAR_MOMZ,ke_z) = - tmp1_P
              L(icol,r0+IVAR_RHOT,IVAR_MOMZ,ke_z) = + tmp2 * POT(q2,ke_2)
              L(icol,r0+IVAR_DENS,IVAR_RHOT,ke_z) = 0.0_RP
              L(icol,r0+IVAR_MOMZ,IVAR_RHOT,ke_z) = + tmp2 * DPDRHOT(q2,ke_2)
              L(icol,r0+IVAR_RHOT,IVAR_RHOT,ke_z) = - tmp1_P &
                                                    + tmp2 * WT(q2,ke_2)
            else
              G(icol,r0+IVAR_DENS,IVAR_DENS,ke_z) = - tmp1_P
              G(icol,r0+IVAR_MOMZ,IVAR_DENS,ke_z) = 0.0_RP
              G(icol,r0+IVAR_RHOT,IVAR_DENS,ke_z) = - tmp2 * POT(q2,ke_2) * WT(q2,ke_2)
              G(icol,r0+IVAR_DENS,IVAR_MOMZ,ke_z) = + tmp2
              G(icol,r0+IVAR_MOMZ,IVAR_MOMZ,ke_z) = - tmp1_P
              G(icol,r0+IVAR_RHOT,IVAR_MOMZ,ke_z) = + tmp2 * POT(q2,ke_2)
              G(icol,r0+IVAR_DENS,IVAR_RHOT,ke_z) = 0.0_RP
              G(icol,r0+IVAR_MOMZ,IVAR_RHOT,ke_z) = + tmp2 * DPDRHOT(q2,ke_2)
              G(icol,r0+IVAR_RHOT,IVAR_RHOT,ke_z) = - tmp1_P &
                                                    + tmp2 * WT(q2,ke_2)
            end if
          end if
        end do
      end do
    end do
    end do
    end do

    return
  end subroutine construct_var3_kernel

  !> Add the solution of the var3 system to PROG_VARS
!OCL SERIAL
  subroutine update_var3_kernel( PROG_VARS, b, Nh2, Nv, Ne2D, NeZ )
    implicit none
    integer, intent(in) :: Nh2, Nv, Ne2D, NeZ
    real(RP), intent(inout) :: PROG_VARS(Nh2,Nv,Ne2D,NeZ,PRGVAR_NUM)
    real(RP), intent(in) :: b(Nh2,3,Nv,Ne2D,NeZ)

    integer :: ke_xy, ke_z, pv, ij
    !-----------------------------------------------------

    !$acc parallel loop gang vector collapse(4) present(PROG_VARS, b) async(1)
    do ke_z=1, NeZ
    do ke_xy=1, Ne2D
    do pv=1, Nv
    do ij=1, Nh2
      PROG_VARS(ij,pv,ke_xy,ke_z,DENS_VID) = PROG_VARS(ij,pv,ke_xy,ke_z,DENS_VID) + b(ij,IVAR_DENS,pv,ke_xy,ke_z)
      PROG_VARS(ij,pv,ke_xy,ke_z,MOMZ_VID) = PROG_VARS(ij,pv,ke_xy,ke_z,MOMZ_VID) + b(ij,IVAR_MOMZ,pv,ke_xy,ke_z)
      PROG_VARS(ij,pv,ke_xy,ke_z,RHOT_VID) = PROG_VARS(ij,pv,ke_xy,ke_z,RHOT_VID) + b(ij,IVAR_RHOT,pv,ke_xy,ke_z)
    end do
    end do
    end do
    end do
    return
  end subroutine update_var3_kernel

end module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_gpu
