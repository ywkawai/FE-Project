!-------------------------------------------------------------------------------
!> module FElib / Data / Filter operation base
!!
!! @par Description
!!           This module provides a base class to apply filter operations to MeshField data
!!
!! @author Yuta Kawai, Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_meshfield_filter_operation_base
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prc, only: PRC_abort

  use scale_element_modalfilter, only: ModalFilter
  use scale_localmesh_base, only: LocalMeshBase
  use scale_localmeshfield_base, only: LocalMeshFieldBase
  use scale_meshfieldcomm_base, only: &
    MeshFieldContainer

  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  ! 

  !> Base type to represent filter operation
  type, public :: MeshFieldFilterOperationBase
    integer :: operator_type
    integer :: hHaloSize

    integer :: Nnode_h1D_reconst

    !- Reconstruction matrices    
    real(RP), allocatable :: FilterMat_h1D(:,:)

    !- Reconstruction matrices
    real(RP), allocatable :: Minv_Ml_tr(:,:)
    real(RP), allocatable :: Minv_Mc_tr(:,:)
    real(RP), allocatable :: Minv_Mr_tr(:,:)
    real(RP), allocatable :: IntrpMat(:,:)

    !- Reconstruction matrices (2)
    real(RP), allocatable :: Ml_tr(:,:)
    real(RP), allocatable :: Mc_tr(:,:)
    real(RP), allocatable :: Mr_tr(:,:)

    !- Modal Filter
    type(ModalFilter) :: m_filter

    !- Interface Correction
    integer :: IF_r = 8
    real(RP), allocatable :: IF_gL(:)
    real(RP), allocatable :: IF_gR(:)

    !- NotchB (stage 1 uses Ml_tr, Mc_tr, Mr_tr)
    real(RP), allocatable :: NotchB_S2l_tr(:,:) !< Stage 2 (kernel G)
    real(RP), allocatable :: NotchB_S2c_tr(:,:)
    real(RP), allocatable :: NotchB_S2r_tr(:,:)
    real(RP), allocatable :: NotchB_Bl_tr(:,:)  !< Half-scale NotchB used to lift the response at lambda=Delta
    real(RP), allocatable :: NotchB_Bc_tr(:,:)
    real(RP), allocatable :: NotchB_Br_tr(:,:)
    real(RP) :: NotchB_eps  = 0.0_RP !< Response at lambda = Delta (element width)
    real(RP) :: NotchB_beta = 0.0_RP !< Blending weight of the half-scale NotchB

  contains
    procedure, private :: Prepair_FilterMat => MeshFieldFilterOperationBase_prepair_filter_matrix
    procedure, private :: Prepair_ReconstMat => MeshFieldFilterOperationBase_prepair_reconstruct_matrix
    procedure, private :: Prepair_ReconstMat2 => MeshFieldFilterOperationBase_prepair_reconstruct2_matrix
    procedure, private :: Prepair_ReconstMat2_GL => MeshFieldFilterOperationBase_prepair_reconstruct2_GL_matrix
    procedure, private :: Prepair_InterfaceCorrection => MeshFieldFilterOperationBase_prepair_interface_correction
    procedure, private :: Prepair_MomentReconMat => MeshFieldFilterOperationBase_prepair_moment_recon_matrix
    procedure, private :: Prepair_NotchBMat => MeshFieldFilterOperationBase_prepair_notchB_matrix
  end type MeshFieldFilterOperationBase

  public :: MeshFieldFilterOperationBase_Init
  public :: MeshFieldFilterOperationBase_Final

  public :: MeshFieldFilterOperationBase_apply_filter1d_x
  public :: MeshFieldFilterOperationBase_apply_reconst1d_x
  public :: MeshFieldFilterOperationBase_apply_reconst1d_x_2
  public :: MeshFieldFilterOperationBase_apply_interface_correction1d_x
  public :: MeshFieldFilterOperationBase_apply_filter1d_y
  public :: MeshFieldFilterOperationBase_apply_reconst1d_y
  public :: MeshFieldFilterOperationBase_apply_reconst1d_y_2

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !

  !-----------------------------------------------------------------------------
  !
  !++ Private type & procedure
  !
  private :: calc_filter_kenrnel
  private :: parse_moment_recon_name
  private :: legendre_poly_dp
  private :: gen_lgl_pt_dp
  private :: gen_gl_pt_dp
  private :: invert_matrix_dp
  private :: notchB_kernel
  private :: notchB_kernel_matrix
  private :: notchB_kernel_cos_moment
  private :: sort_unique_dp
 

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !

  integer, parameter, public :: FILTER_OPTRTYPE_CONVFILTER           = 1
  integer, parameter, public :: FILTER_OPTRTYPE_RECONSTRUCT          = 2
  integer, parameter, public :: FILTER_OPTRTYPE_RECONSTRUCT2         = 3
  integer, parameter, public :: FILTER_OPTRTYPE_RECONSTRUCT2_GL      = 4
  integer, public, parameter :: FILTER_OPTRTYPE_INTERFACE_CORRECTION = 5
  integer, parameter, public :: FILTER_OPTRTYPE_MODALFILTER          = 6
  integer, parameter, public :: FILTER_OPTRTYPE_MOMENT_RECON         = 7 !< A{S}M{M}: reconstruction from element moments
  integer, parameter, public :: FILTER_OPTRTYPE_NOTCHB               = 8 !< NotchB: notch-type filter with zero response at all element harmonics

  !- Kernel coefficients of NotchB (designed offline; see NOTES of product_run/moist_conv, Sec. 4.7)
  !  Stage 1: K1 = box_Delta * P, P(u) = (2/Delta) sum_n p_n P_2n(2u/Delta), |u| <= Delta/2
  !  Stage 2: G(s) = (1/Delta) sum_n c_n P_2n(s/Delta), |s| <= Delta
  integer, parameter :: NOTCHB_NP = 5
  integer, parameter :: NOTCHB_NG = 8
  real(DP), parameter :: NOTCHB_COEF_P(0:NOTCHB_NP-1) = (/ &
     4.99999999999999334E-01_DP, -5.27497657471505954E-02_DP,  7.72316417466523464E-01_DP, &
     1.13663657879150226E+00_DP,  1.32355575474373799E+00_DP /)
  real(DP), parameter :: NOTCHB_COEF_G(0:NOTCHB_NG-1) = (/ &
     4.99999999999998224E-01_DP, -1.90099339960515845E+00_DP,  4.57880143124596994E+00_DP, &
    -6.18292554862610828E+01_DP,  2.13386396611235369E+01_DP, -1.49349600605193533E+01_DP, &
    -1.36992134523148774E+01_DP, -2.37717917067221443E+01_DP /)
  integer, parameter :: NOTCHB_KERNEL_K1 = 1 !< box_Delta * P            (support |s| <= Delta)
  integer, parameter :: NOTCHB_KERNEL_G  = 2 !< G                        (support |s| <= Delta)
  integer, parameter :: NOTCHB_KERNEL_B  = 3 !< K1 * G scaled by 1/2     (support |s| <= Delta)

contains
!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_Init( this, &
    Nnode_h1D,                                                      &
    FilterOptrType, FilterShape, FilterWidthFac, Nnode_h1D_reconst, &
    Nnode_h1D_GL, IF_r, NotchB_eps )
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D
    character(*), intent(in) :: FilterOptrType
    character(*), intent(in) :: FilterShape
    real(RP), intent(in) :: FilterWidthFac
    integer, intent(in) :: Nnode_h1D_reconst
    integer, intent(in), optional :: Nnode_h1D_GL
    integer, intent(in), optional :: IF_r
    real(RP), intent(in), optional :: NotchB_eps !< NotchB: response at lambda = Delta (default: 0)

    integer :: mrec_NSten, mrec_MomOrd
    !------------------------------

    ! A{S}M{M} (e.g., 'A3M3'): reconstruction from Legendre moments 0..M of S neighboring elements
    if ( parse_moment_recon_name( FilterOptrType, mrec_NSten, mrec_MomOrd ) ) then
      call this%Prepair_MomentReconMat( Nnode_h1D, mrec_NSten, mrec_MomOrd )
      this%operator_type = FILTER_OPTRTYPE_MOMENT_RECON
      this%Nnode_h1D_reconst = Nnode_h1D
      return
    end if

    select case(FilterOptrType)
    case ('ConvolFilter')
      call this%Prepair_FilterMat( Nnode_h1D, FilterShape, FilterWidthFac )
      this%operator_type = FILTER_OPTRTYPE_CONVFILTER
    case ('Reconstruction')
      call this%Prepair_ReconstMat( Nnode_h1D, Nnode_h1D_reconst )
      this%operator_type = FILTER_OPTRTYPE_RECONSTRUCT
      this%Nnode_h1D_reconst = Nnode_h1D_reconst
    case ('Reconstruction2')
      call this%Prepair_ReconstMat2( Nnode_h1D, Nnode_h1D_reconst )
      this%operator_type = FILTER_OPTRTYPE_RECONSTRUCT2
      this%Nnode_h1D_reconst = Nnode_h1D_reconst
    case ('Reconstruction2_GL')
      call this%Prepair_ReconstMat2_GL( Nnode_h1D, Nnode_h1D_reconst, Nnode_h1D_GL )
      this%operator_type = FILTER_OPTRTYPE_RECONSTRUCT2_GL
      this%Nnode_h1D_reconst = Nnode_h1D_reconst
    case ('InterfaceCorrection')
      call this%Prepair_InterfaceCorrection( Nnode_h1D, IF_r )
      this%operator_type = FILTER_OPTRTYPE_INTERFACE_CORRECTION
    case ('NotchB')
      this%NotchB_eps = 0.0_RP
      if ( present(NotchB_eps) ) this%NotchB_eps = NotchB_eps
      call this%Prepair_NotchBMat( Nnode_h1D, this%NotchB_eps )
      this%operator_type = FILTER_OPTRTYPE_NOTCHB
      this%Nnode_h1D_reconst = Nnode_h1D
    case default
      LOG_INFO('MeshFieldFilterOperationBase_Init',*) "Unsupported filter operation is specified. Check!", trim(FilterOptrType)
      call PRC_abort
    end select
    return
  end subroutine MeshFieldFilterOperationBase_Init

  subroutine MeshFieldFilterOperationBase_Final( this )
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    !------------------------------

    if ( allocated(this%FilterMat_h1D) ) then
      deallocate( this%FilterMat_h1D )
    end if
    if ( allocated(this%Minv_Ml_tr) ) then
      deallocate( this%Minv_Ml_tr, this%Minv_Mc_tr, this%Minv_Mr_tr, this%IntrpMat )
    end if
    if ( allocated(this%Ml_tr) ) then
      deallocate( this%Ml_tr, this%Mc_tr, this%Mr_tr )
    end if
    if ( allocated(this%IF_gL) ) then
      deallocate( this%IF_gL, this%IF_gR )
    end if
    if ( allocated(this%NotchB_S2l_tr) ) then
      deallocate( this%NotchB_S2l_tr, this%NotchB_S2c_tr, this%NotchB_S2r_tr )
    end if
    if ( allocated(this%NotchB_Bl_tr) ) then
      deallocate( this%NotchB_Bl_tr, this%NotchB_Bc_tr, this%NotchB_Br_tr )
    end if

    return
  end subroutine MeshFieldFilterOperationBase_Final

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_filter1d_x( q, q0, Filter1D, Npx, Npy, Npz, Ne, NeA, Nnode_h1D )
    implicit none
    integer, intent(in) :: Npx, Npy, Npz, Ne
    integer, intent(in) :: NeA
    integer, intent(in) :: Nnode_h1D
    real(RP), intent(out) :: q(Npx,Npy,Npz,NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in) :: Filter1D(Nnode_h1D,-Npx+1:2*Npx)

    integer :: ke, pz, py, px, p
    real(RP) :: tmp
    !-------------------------------------

    !$omp parallel do private(ke,px,py,pz,p,tmp) collapse(2)
    do ke=1, Ne
    do pz=1, Npz
      do py=1, Npy
      do px=1, Npx
        tmp = 0.0_RP
        do p=-Npx+1, Npx+Npx
          tmp = tmp + Filter1D(px,p) * q0(p,py,pz,ke)
        end do
        q(px,py,pz,ke) = tmp
      end do
      end do
    end do
    end do
    return
  end subroutine MeshFieldFilterOperationBase_apply_filter1d_x

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_reconst1d_x( q, q0, Minv_Ml_tr, Minv_Mc_tr, Minv_Mr_tr, IntrpMat, &
    Npx, Npy, Npz, Ne, Npx_reconst, lmesh )
    implicit none
    class(LocalMeshBase), intent(in) :: lmesh
    integer, intent(in) :: Npx, Npy, Npz, Ne
    integer, intent(in) :: Npx_reconst
    real(RP), intent(out) :: q(Npx,Npy,Npz,lmesh%NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in) :: Minv_Ml_tr(Npx,Npx_reconst)
    real(RP), intent(in) :: Minv_Mc_tr(Npx,Npx_reconst)
    real(RP), intent(in) :: Minv_Mr_tr(Npx,Npx_reconst)
    real(RP), intent(in) :: IntrpMat(Npx,Npx_reconst)

    integer :: ke, pz, py, px

    integer :: i,j

    real(RP) :: tmp(Npx_reconst)
    real(RP) :: s
    !-------------------------------------

    !$omp parallel do private(ke,px,py,pz,i,j, tmp,s) collapse(2)
    do ke=1, Ne
    do pz=1, Npz
    do py=1, Npy
      do i=1, Npx_reconst
        s = 0.0_RP
        do j=1, Npx
          s = s &
            + Minv_Ml_tr(j,i) * q0(j-Npx,py,pz,ke) &
            + Minv_Mc_tr(j,i) * q0(    j,py,pz,ke) &
            + Minv_Mr_tr(j,i) * q0(j+Npx,py,pz,ke)
        end do
        tmp(i) = s
      end do
      q(:,py,pz,ke) = matmul(IntrpMat, tmp)
    end do
    end do
    end do
    return
  end subroutine MeshFieldFilterOperationBase_apply_reconst1d_x

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_reconst1d_x_2( q, q0, Minv_Ml_tr, Minv_Mc_tr, Minv_Mr_tr, &
    Npx, Npy, Npz, Ne, Npx_reconst, lmesh )
    implicit none
    class(LocalMeshBase), intent(in) :: lmesh
    integer, intent(in) :: Npx, Npy, Npz, Ne
    integer, intent(in) :: Npx_reconst
    real(RP), intent(out) :: q(Npx,Npy,Npz,lmesh%NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in) :: Minv_Ml_tr(Npx,Npx)
    real(RP), intent(in) :: Minv_Mc_tr(Npx,Npx)
    real(RP), intent(in) :: Minv_Mr_tr(Npx,Npx)

    integer :: ke, pz, py, px

    integer :: i,j

    real(RP) :: tmp(Npx)
    real(RP) :: s
    !-------------------------------------

    !$omp parallel do private(ke,px,py,pz,i,j, tmp,s) collapse(2)
    do ke=1, Ne
    do pz=1, Npz
    do py=1, Npy
      do i=1, Npx
        s = 0.0_RP
        do j=1, Npx
          s = s &
            + Minv_Ml_tr(j,i) * q0(j-Npx,py,pz,ke) &
            + Minv_Mc_tr(j,i) * q0(    j,py,pz,ke) &
            + Minv_Mr_tr(j,i) * q0(j+Npx,py,pz,ke)
        end do
        tmp(i) = s
      end do
      q(:,py,pz,ke) = tmp(:)
    end do
    end do
    end do
    return
  end subroutine MeshFieldFilterOperationBase_apply_reconst1d_x_2

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_interface_correction1d_x( q, q0, gL, gR, &
    Npx, Npy, Npz, Ne, lmesh )    
    implicit none
    class(LocalMeshBase), intent(in) :: lmesh
    integer, intent(in) :: Npx, Npy, Npz, Ne    
    real(RP), intent(out) :: q(Npx,Npy,Npz,lmesh%NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in)  :: gL(Npx)
    real(RP), intent(in)  :: gR(Npx)

    integer :: ke, px, py, pz

    real(RP) :: qL, qR
    real(RP) :: qPL, qPR
    real(RP) :: qstarL, qstarR
    real(RP) :: dqL, dqR
    !-----------------------------------------------------

    !$omp parallel do private(ke, px,py,pz,qL,qR,qPL,qPR,qstarL,qstarR,dqL,dqR) collapse(3)
    do ke=1, Ne
      do pz=1, Npz
      do py=1, Npy
        ! Current-element traces
        qL = q0(1,   py,pz,ke)
        qR = q0(Npx, py,pz,ke)
        ! Neighbor traces
        qPL = q0(0,     py,pz,ke)
        qPR = q0(Npx+1, py,pz,ke)

        ! Common interface values
        qstarL = 0.5_RP * ( qL + qPL )
        qstarR = 0.5_RP * ( qR + qPR )

        dqL = qstarL - qL
        dqR = qstarR - qR

        do px=1, Npx
          q(px,py,pz,ke) = q0(px,py,pz,ke) &
            + dqL * gL(px)   &
            + dqR * gR(px)
        end do

      end do
      end do
    end do

    return
  end subroutine MeshFieldFilterOperationBase_apply_interface_correction1d_x  

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_filter1d_y( q, q0, Filter1D, Npx, Npy, Npz, Ne, NeA, Nnode_h1D )
    implicit none
    integer, intent(in) :: Npx, Npy, Npz, Ne
    integer, intent(in) :: NeA
    integer, intent(in) :: Nnode_h1D
    real(RP), intent(out) :: q(Npx,Npy,Npz,NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in) :: Filter1D(Nnode_h1D,-Npy+1:2*Npy)

    integer :: ke, px, py, pz, p
    real(RP) :: tmp
    !-------------------------------------

    !$omp parallel do private(ke,px,py,pz,p,tmp) collapse(2)
    do ke=1, Ne
    do pz=1, Npz
      do py=1, Npy
      do px=1, Npx
        tmp = 0.0_RP
        do p=-Npy+1, Npy+Npy
          tmp = tmp + Filter1D(py,p) * q0(px,p,pz,ke)
        end do
        q(px,py,pz,ke) = tmp
      end do
      end do
    end do
    end do
    return
  end subroutine MeshFieldFilterOperationBase_apply_filter1d_y

  
!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_reconst1d_y( q, q0, Minv_Ml_tr, Minv_Mc_tr, Minv_Mr_tr, IntrpMat, &
    Npx, Npy, Npz, Ne, Npy_reconst, lmesh )
    implicit none
    class(LocalMeshBase), intent(in) :: lmesh
    integer, intent(in) :: Npx, Npy, Npz, Ne
    integer, intent(in) :: Npy_reconst
    real(RP), intent(out) :: q(Npx,Npy,Npz,lmesh%NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in) :: Minv_Ml_tr(Npy,Npy_reconst)
    real(RP), intent(in) :: Minv_Mc_tr(Npy,Npy_reconst)
    real(RP), intent(in) :: Minv_Mr_tr(Npy,Npy_reconst)
    real(RP), intent(in) :: IntrpMat(Npy,Npy_reconst)

    integer :: ke, pz, py, px

    integer :: i,j
    real(RP) :: tmp(Npy_reconst)
    real(RP) :: s
    real(RP) :: q0_L(Npy), q0_C(Npy), q0_R(Npy)
    !-------------------------------------

    !$omp parallel do private(ke,px,py,pz,i,j, tmp,s, &
    !$omp q0_L,q0_C,q0_R) collapse(2)
    do ke=1, Ne
    do pz=1, Npz
    do px=1, Npx
      do j=1, Npy
        q0_L(j) = q0(px,j-Npy,pz,ke)
        q0_C(j) = q0(px,j    ,pz,ke)
        q0_R(j) = q0(px,j+Npy,pz,ke)
      end do
      do i=1, Npy_reconst
        s = 0.0_RP
        do j=1, Npy
          s = s &
            + Minv_Ml_tr(j,i) * q0_L(j) &
            + Minv_Mc_tr(j,i) * q0_C(j) &
            + Minv_Mr_tr(j,i) * q0_R(j)
        end do
        tmp(i) = s
      end do
      q(px,:,pz,ke) = matmul(IntrpMat, tmp)
    end do
    end do
    end do
    return
  end subroutine MeshFieldFilterOperationBase_apply_reconst1d_y

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_apply_reconst1d_y_2( q, q0, Minv_Ml_tr, Minv_Mc_tr, Minv_Mr_tr, &
    Npx, Npy, Npz, Ne, Npy_reconst, lmesh )
    implicit none
    class(LocalMeshBase), intent(in) :: lmesh
    integer, intent(in) :: Npx, Npy, Npz, Ne
    integer, intent(in) :: Npy_reconst
    real(RP), intent(out) :: q(Npx,Npy,Npz,lmesh%NeA)
    real(RP), intent(in) :: q0(-Npx+1:2*Npx,-Npy+1:2*Npy,Npz,Ne)
    real(RP), intent(in) :: Minv_Ml_tr(Npy,Npy)
    real(RP), intent(in) :: Minv_Mc_tr(Npy,Npy)
    real(RP), intent(in) :: Minv_Mr_tr(Npy,Npy)

    integer :: ke, pz, py, px

    integer :: i,j
    real(RP) :: tmp(Npy)
    real(RP) :: s
    real(RP) :: q0_L(Npy), q0_C(Npy), q0_R(Npy)
    !-------------------------------------

    !$omp parallel do private(ke,px,py,pz,i,j, tmp,s, &
    !$omp q0_L,q0_C,q0_R) collapse(2)
    do ke=1, Ne
    do pz=1, Npz
    do px=1, Npx
      do j=1, Npy
        q0_L(j) = q0(px,j-Npy,pz,ke)
        q0_C(j) = q0(px,j    ,pz,ke)
        q0_R(j) = q0(px,j+Npy,pz,ke)
      end do
      do i=1, Npy
        s = 0.0_RP
        do j=1, Npy
          s = s &
            + Minv_Ml_tr(j,i) * q0_L(j) &
            + Minv_Mc_tr(j,i) * q0_C(j) &
            + Minv_Mr_tr(j,i) * q0_R(j)
        end do
        tmp(i) = s
      end do
      q(px,:,pz,ke) = tmp(:)
    end do
    end do
    end do
    return
  end subroutine MeshFieldFilterOperationBase_apply_reconst1d_y_2

!-- Private routines -----------------

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_prepair_filter_matrix( this, Nnode_h1D, FilterShape, FilterWidthFac )
    use scale_polynomial, only: &
      Polynomial_GenLagrangePoly, &
      Polynomial_GenGaussLegendrePt, &
      Polynomial_GenGaussLegendrePtIntWeight
    use scale_element_line, only: LineElement
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D
    character(*), intent(in) :: FilterShape
    real(RP), intent(in) :: FilterWidthFac

    integer :: p1, p2

    real(RP) :: filterW
    real(RP) :: filterW2
    type(LineElement) :: elem1D
    type(LineElement) :: elem1D_intrp

    real(RP), allocatable :: lag(:,:)
    real(RP), allocatable :: filter_func(:)

    integer :: NIntNode
    real(RP), allocatable :: r_int1D(:)
    real(RP), allocatable :: w_int1D(:)

    integer :: PolyOrder_h
    !--------------------------

    PolyOrder_h = Nnode_h1D - 1
    call elem1D%Init( PolyOrder_h, .false. )
    call elem1D_intrp%Init( min(2*PolyOrder_h, 11), .false. )
    
    ! LOG_INFO("prepair_filter_matrix Pos:",*) elem1D%x1(:)
    ! LOG_INFO("prepair_filter_matrix IntWeight:",*) elem1D%IntWeight_lgl(:)

    allocate( this%FilterMat_h1D(elem1D%Np,-elem1D%Np+1:elem1D%Np+elem1D%Np) )

    NIntNode = min(2*PolyOrder_h, 11)
    ! NGLnodes = elem1D_intrp%Np
    
    allocate( r_int1D(NIntNode), w_int1D(NIntNode) )
    r_int1D(:) = Polynomial_GenGaussLegendrePt( NIntNode )
    w_int1D(:) = Polynomial_GenGaussLegendrePtIntWeight( NIntNode )
    ! r_int1D(:) = elem1D_intrp%x1(:)
    ! w_int1D(:) = elem1D_intrp%IntWeight_lgl(:)

    allocate( filter_func(NIntNode) )

    allocate( lag(NIntNode,elem1D%PolyOrder+1) )
    lag(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, r_int1D(:) )

    this%FilterMat_h1D(:,:) = 0.0_RP

    filterW = FilterWidthFac * 2.0_RP / real(elem1D%Np,kind=RP)
    this%hHaloSize = elem1D%Np

    ! LOG_INFO("prepair_filter_matrix FilterW:",*) filterW

    do p1=1, elem1D%Np
      !--
      call calc_filter_kenrnel( filter_func, &
        FilterShape, r_int1D(:) - elem1D%x1(p1), filterW, NIntNode )      
      do p2=1, elem1D%Np
        this%FilterMat_h1D(p1,p2) = sum( w_int1D(:) * lag(:,p2) * filter_func(:) )
      end do
      filterW2 = sum( w_int1D(:) * filter_func(:) )

      !--
      call calc_filter_kenrnel( filter_func, &
        FilterShape, r_int1D(:) - 2.0_RP - elem1D%x1(p1), filterW, NIntNode )
      
      ! this%FilterMat_h1D(p1,0) = sum( elem1D_intrp%IntWeight_lgl(:) * filter_func(:) )
      do p2=1, elem1D%Np
        this%FilterMat_h1D(p1,-elem1D%Np+p2) = sum( w_int1D(:) * lag(:,p2) * filter_func(:) )
      end do
      filterW2 = filterW2 + sum( w_int1D(:) * filter_func(:) )

      !--
      call calc_filter_kenrnel( filter_func, &
        FilterShape, r_int1D(:) + 2.0_RP - elem1D%x1(p1), filterW, NIntNode )
      
      ! this%FilterMat_h1D(p1,elem1D%Np+1) = sum( elem1D_intrp%IntWeight_lgl(:) * filter_func(:) )
      do p2=1, elem1D%Np
        this%FilterMat_h1D(p1,elem1D%Np+p2) = sum( w_int1D(:) * lag(:,p2) * filter_func(:) )
      end do
      filterW2 = filterW2 + sum( w_int1D(:) * filter_func(:) )
      
      ! LOG_INFO("prepair_filter_matrix",*) p1, ":", filterW2, ":", this%FilterMat_h1D(p1,:)
      this%FilterMat_h1D(p1,:) = this%FilterMat_h1D(p1,:) / filterW2 ! normalization
    end do

    call elem1D%Final()
    call elem1D_intrp%Final()
    return
  end subroutine MeshFieldFilterOperationBase_prepair_filter_matrix

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_prepair_reconstruct_matrix( this, Nnode_h1D, Nnode_h1D_reconst )
    use scale_polynomial, only: &
      Polynomial_GenLagrangePoly, &
      Polynomial_GenGaussLegendrePt, &
      Polynomial_GenGaussLegendrePtIntWeight
    use scale_element_line, only: LineElement
    use scale_element_modalfilter, only: ModalFilter
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D
    integer, intent(in) :: Nnode_h1D_reconst

    integer :: p1, p2

    type(LineElement) :: elem1D
    type(LineElement) :: elem1D_reconst

    real(RP), allocatable :: lagr_l(:,:)
    real(RP), allocatable :: lagr_c(:,:)
    real(RP), allocatable :: lagr_r(:,:)

    real(RP), allocatable :: rec_lagr_l(:,:)
    real(RP), allocatable :: rec_lagr_c(:,:)
    real(RP), allocatable :: rec_lagr_r(:,:)

    integer :: NIntNode
    real(RP), allocatable :: r_int1D(:)
    real(RP), allocatable :: w_int1D(:)

    real(RP) :: M_h1D_l(Nnode_h1D_reconst,Nnode_h1D)
    real(RP) :: M_h1D_c(Nnode_h1D_reconst,Nnode_h1D)
    real(RP) :: M_h1D_r(Nnode_h1D_reconst,Nnode_h1D)

    real(RP) :: Minv(Nnode_h1D_reconst,Nnode_h1D_reconst)
    real(RP) :: tmpM(Nnode_h1D_reconst,Nnode_h1D)

    real(RP), allocatable :: x_int(:)
    real(RP) :: x_c(Nnode_h1D)

    integer :: PolyOrder
    integer :: PolyOrder_reconst
    type(ModalFilter) :: modalFilter1D
    !--------------------------

    PolyOrder = Nnode_h1D - 1
    PolyOrder_reconst = Nnode_h1D_reconst - 1

    call elem1D%Init( PolyOrder, .false. )    
    call elem1D_reconst%Init( PolyOrder_reconst, .false. )    
    call modalFilter1D%Init(elem1D_reconst, 0.0_RP, 2E1_RP, 16)

    this%hHaloSize = elem1D%Np

    ! NIntNode = elem1D%Np 
    NIntNode = ceiling( 0.5_RP * ( PolyOrder + PolyOrder_reconst ) ) + 1

    allocate( r_int1D(NIntNode), w_int1D(NIntNode) )
    allocate( x_int(NIntNode) )
    r_int1D(:) = Polynomial_GenGaussLegendrePt( NIntNode )
    w_int1D(:) = Polynomial_GenGaussLegendrePtIntWeight( NIntNode )

    !-
    allocate( lagr_l(NIntNode,elem1D%PolyOrder+1), rec_lagr_l(NIntNode,PolyOrder_reconst+1) )
    allocate( lagr_c(NIntNode,elem1D%PolyOrder+1), rec_lagr_c(NIntNode,PolyOrder_reconst+1) )
    allocate( lagr_r(NIntNode,elem1D%PolyOrder+1), rec_lagr_r(NIntNode,PolyOrder_reconst+1) )
    
    !-
!    x_int(:) = -1.0_RP + 0.25_RP * ( 1.0_RP + r_int1D(:) )
    x_int(:) = -1.0_RP + (1.0_RP / 3.0_RP ) * ( 1.0_RP + r_int1D(:) )
    rec_lagr_l(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int(:) )

!    x_int(:) = 0.0_RP + 0.5_RP * ( 1.0_RP + r_int1D(:) )
    x_int(:) = r_int1D(:)
    lagr_l(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int(:) )

    !-
!    x_int(:) = -0.5_RP + 0.5_RP * ( 1.0_RP + r_int1D(:) )
    x_int(:) = -1.0_RP/3.0_RP + (1.0_RP / 3.0_RP ) * ( 1.0_RP + r_int1D(:) )
    rec_lagr_c(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int(:) )

    x_int(:) = r_int1D(:)
    lagr_c(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int(:) )

    !-
!    x_int(:) = 0.5_RP + 0.25_RP * ( 1.0_RP + r_int1D(:) )
    x_int(:) = +1.0_RP/3.0_RP + (1.0_RP / 3.0_RP ) * ( 1.0_RP + r_int1D(:) )
    rec_lagr_r(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int(:) )

    ! x_int(:) = -1.0_RP + 0.5_RP * ( 1.0_RP + r_int1D(:) )
    x_int(:) = r_int1D(:)
    lagr_r(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int(:) )

    !$omp parallel do collapse(2)
    do p2=1, elem1D%Np
      do p1=1, elem1D_reconst%Np
        ! M_h1D_l(p1,p2) = 0.25_RP * sum( w_int1D(:) * lagr_l(:,p2) * rec_lagr_l(:,p1) )
        ! M_h1D_c(p1,p2) = 0.5_RP  * sum( w_int1D(:) * lagr_c(:,p2) * rec_lagr_c(:,p1) )
        ! M_h1D_r(p1,p2) = 0.25_RP * sum( w_int1D(:) * lagr_r(:,p2) * rec_lagr_r(:,p1) )
        M_h1D_l(p1,p2) = 1.0_RP/3.0_RP * sum( w_int1D(:) * lagr_l(:,p2) * rec_lagr_l(:,p1) )
        M_h1D_c(p1,p2) = 1.0_RP/3.0_RP * sum( w_int1D(:) * lagr_c(:,p2) * rec_lagr_c(:,p1) )
        M_h1D_r(p1,p2) = 1.0_RP/3.0_RP * sum( w_int1D(:) * lagr_r(:,p2) * rec_lagr_r(:,p1) )
      end do
    end do
    
    allocate( this%Minv_Ml_tr(elem1D%Np,Nnode_h1D_reconst) )
    allocate( this%Minv_Mc_tr(elem1D%Np,Nnode_h1D_reconst) )
    allocate( this%Minv_Mr_tr(elem1D%Np,Nnode_h1D_reconst) )
    allocate( this%IntrpMat(elem1D%Np,Nnode_h1D_reconst) )

    Minv(:,:) = elem1D_reconst%invM(:,:)
    ! Minv(:,:) = matmul( modalFilter1D%FilterMat, Minv )
    
    tmpM(:,:) = matmul(Minv, M_h1D_l)
    this%Minv_Ml_tr(:,:) = transpose(tmpM)

    tmpM(:,:) = matmul(Minv, M_h1D_c)
    this%Minv_Mc_tr(:,:) = transpose(tmpM)

    tmpM(:,:) = matmul(Minv, M_h1D_r)
    this%Minv_Mr_tr(:,:) = transpose(tmpM)

!    x_c(:) = -0.5_RP + 0.5_RP * ( 1.0_RP + elem1D%x1(:) )
    x_c(:) = - 1.0_RP/3.0_RP + (1.0_RP/3.0_RP) * ( 1.0_RP + elem1D%x1(:) )
    this%IntrpMat(:,:) = Polynomial_GenLagrangePoly( elem1D_reconst%PolyOrder, elem1D_reconst%x1, x_c(:) )

    !-
    call elem1D%Final()
    call elem1D_reconst%Final()
    call modalFilter1D%Final()
    return
  end subroutine MeshFieldFilterOperationBase_prepair_reconstruct_matrix

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_prepair_reconstruct2_matrix( this, Nnode_h1D, Nnode_h1D_reconst )
    use scale_const, only: &
      EPS => CONST_EPS
    use scale_polynomial, only: &
      Polynomial_GenLagrangePoly, &
      Polynomial_GenGaussLegendrePt, &
      Polynomial_GenGaussLegendrePtIntWeight
    use scale_element_line, only: LineElement
    use scale_element_modalfilter, only: ModalFilter
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D
    integer, intent(in) :: Nnode_h1D_reconst

    integer :: p0, p1, p2
    real(RP) :: x0
    real(RP) :: xr_rec, xl_rec
    real(RP) :: xr, xl
    real(RP) :: coef_l, coef_c, coef_r

    type(LineElement) :: elem1D
    type(LineElement) :: elem1D_reconst

    real(RP), allocatable :: lagr_l(:,:)
    real(RP), allocatable :: lagr_c(:,:)
    real(RP), allocatable :: lagr_r(:,:)

    real(RP), allocatable :: rec_lagr_l(:,:)
    real(RP), allocatable :: rec_lagr_c(:,:)
    real(RP), allocatable :: rec_lagr_r(:,:)

    integer :: NIntNode
    real(RP), allocatable :: r_int1D(:)
    real(RP), allocatable :: w_int1D(:)

    real(RP) :: M_h1D_l(Nnode_h1D_reconst,Nnode_h1D)
    real(RP) :: M_h1D_c(Nnode_h1D_reconst,Nnode_h1D)
    real(RP) :: M_h1D_r(Nnode_h1D_reconst,Nnode_h1D)

    real(RP) :: Minv(Nnode_h1D_reconst,Nnode_h1D_reconst)

    real(RP) :: Minv_Ml(Nnode_h1D_reconst,Nnode_h1D,Nnode_h1D)
    real(RP) :: Minv_Mc(Nnode_h1D_reconst,Nnode_h1D,Nnode_h1D)
    real(RP) :: Minv_Mr(Nnode_h1D_reconst,Nnode_h1D,Nnode_h1D)

    real(RP) :: IntrpMat(1,Nnode_h1D_reconst)
    real(RP) :: tmpMat(1,Nnode_h1D)

    real(RP), allocatable :: x_int(:)
    real(RP) :: x_c(1)

    integer :: PolyOrder
    integer :: PolyOrder_reconst
    type(ModalFilter) :: modalFilter1D
    !--------------------------

    PolyOrder = Nnode_h1D - 1
    PolyOrder_reconst = Nnode_h1D_reconst - 1

    call elem1D%Init( PolyOrder, .false. )    
    call elem1D_reconst%Init( PolyOrder_reconst, .false. )    
    call modalFilter1D%Init(elem1D_reconst, 0.0_RP, 1D3, 16)

    this%hHaloSize = elem1D%Np

    ! NIntNode = elem1D%Np 
    NIntNode = ceiling( 0.5_RP * ( PolyOrder + PolyOrder_reconst ) ) + 1

    allocate( r_int1D(NIntNode), w_int1D(NIntNode) )
    allocate( x_int(NIntNode) )
    r_int1D(:) = Polynomial_GenGaussLegendrePt( NIntNode )
    w_int1D(:) = Polynomial_GenGaussLegendrePtIntWeight( NIntNode )

    !-
    allocate( lagr_l(NIntNode,elem1D%PolyOrder+1), rec_lagr_l(NIntNode,PolyOrder_reconst+1) )
    allocate( lagr_c(NIntNode,elem1D%PolyOrder+1), rec_lagr_c(NIntNode,PolyOrder_reconst+1) )
    allocate( lagr_r(NIntNode,elem1D%PolyOrder+1), rec_lagr_r(NIntNode,PolyOrder_reconst+1) )
    
    !-
    Minv(:,:) = elem1D_reconst%invM(:,:)
    ! Minv(:,:) = matmul( modalFilter1D%FilterMat, Minv )

    do p0=1, elem1D%Np
      x0 = elem1D%x1(p0)

      xl_rec = - 1.0_RP
      xr_rec = xl_rec + 0.5_RP * ( 1.0_RP - x0 )
      coef_l = 0.5_RP * ( xr_rec - xl_rec )
      x_int(:) = xl_rec + coef_l * ( 1.0_RP + r_int1D(:) )
      rec_lagr_l(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int(:) )

      xl = x0
      xr = 1.0_RP
      x_int(:) = xl + 0.5_RP * ( xr - xl ) * ( 1.0_RP + r_int1D(:) )
      lagr_l(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int(:) )

      !-
      xl_rec = xr_rec
      xr_rec = xl_rec + 0.5_RP * 2.0_RP
      coef_c = 0.5_RP * ( xr_rec - xl_rec )
      x_int(:) = xl_rec + coef_c * ( 1.0_RP + r_int1D(:) )
      rec_lagr_c(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int(:) )

      x_int(:) = r_int1D(:)
      lagr_c(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int(:) )

      !-
      xl_rec = xr_rec
      xr_rec = xl_rec + 0.5_RP * ( x0 + 1.0_RP )
      coef_r = 0.5_RP * ( xr_rec - xl_rec )
      x_int(:) = xl_rec + coef_r * ( 1.0_RP + r_int1D(:) )
      rec_lagr_r(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int(:) )

      xl = -1.0_RP
      xr = x0
      x_int(:) = xl + 0.5_RP * ( xr - xl ) * ( 1.0_RP + r_int1D(:) )
      lagr_r(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int(:) )

      !$omp parallel do collapse(2)
      do p2=1, elem1D%Np
        do p1=1, elem1D_reconst%Np
          M_h1D_l(p1,p2) = coef_l * sum( w_int1D(:) * lagr_l(:,p2) * rec_lagr_l(:,p1) )
          M_h1D_c(p1,p2) = coef_c * sum( w_int1D(:) * lagr_c(:,p2) * rec_lagr_c(:,p1) )
          M_h1D_r(p1,p2) = coef_r * sum( w_int1D(:) * lagr_r(:,p2) * rec_lagr_r(:,p1) )
        end do
      end do

      Minv_Ml(:,:,p0) = matmul( Minv, M_h1D_l )
      Minv_Mc(:,:,p0) = matmul( Minv, M_h1D_c )
      Minv_Mr(:,:,p0) = matmul( Minv, M_h1D_r )
    end do

    x_c(:) = 0.0_RP
    IntrpMat(:,:) = Polynomial_GenLagrangePoly( elem1D_reconst%PolyOrder, elem1D_reconst%x1, x_c(:) )

    allocate( this%Ml_tr(elem1D%Np,elem1D%Np) )
    allocate( this%Mc_tr(elem1D%Np,elem1D%Np) )
    allocate( this%Mr_tr(elem1D%Np,elem1D%Np) )

    do p0=1, Nnode_h1D
      tmpMat(:,:) = matmul(IntrpMat, Minv_Ml(:,:,p0))
      this%Ml_tr(:,p0) = tmpMat(1,:)

      tmpMat(:,:) = matmul(IntrpMat, Minv_Mc(:,:,p0))
      this%Mc_tr(:,p0) = tmpMat(1,:)

      tmpMat(:,:) = matmul(IntrpMat, Minv_Mr(:,:,p0))
      this%Mr_tr(:,p0) = tmpMat(1,:)      
    end do

    !-
    call elem1D%Final()
    call elem1D_reconst%Final()
    call modalFilter1D%Final()
    return
  end subroutine MeshFieldFilterOperationBase_prepair_reconstruct2_matrix

!OCL SERIAL
subroutine MeshFieldFilterOperationBase_prepair_reconstruct2_GL_matrix( this, &
    Nnode_h1D, Nnode_h1D_reconst, Nnode_h1D_GL )

  use scale_polynomial, only: &
    Polynomial_GenLagrangePoly, &
    Polynomial_GenGaussLegendrePt, &
    Polynomial_GenGaussLegendrePtIntWeight
  use scale_element_line, only: LineElement

  implicit none

  class(MeshFieldFilterOperationBase), intent(inout) :: this
  integer, intent(in) :: Nnode_h1D
  integer, intent(in) :: Nnode_h1D_reconst
  integer, intent(in), optional :: Nnode_h1D_GL

  integer :: pg, p1, p2

  real(RP) :: x0
  real(RP) :: xr_rec, xl_rec
  real(RP) :: xr, xl
  real(RP) :: coef_l, coef_c, coef_r

  type(LineElement) :: elem1D
  type(LineElement) :: elem1D_reconst

  real(RP), allocatable :: lagr_l(:,:)
  real(RP), allocatable :: lagr_c(:,:)
  real(RP), allocatable :: lagr_r(:,:)

  real(RP), allocatable :: rec_lagr_l(:,:)
  real(RP), allocatable :: rec_lagr_c(:,:)
  real(RP), allocatable :: rec_lagr_r(:,:)

  integer :: NIntNode
  real(RP), allocatable :: r_int1D(:)
  real(RP), allocatable :: w_int1D(:)
  real(RP), allocatable :: x_int(:)

  real(RP) :: M_h1D_l(Nnode_h1D_reconst,Nnode_h1D)
  real(RP) :: M_h1D_c(Nnode_h1D_reconst,Nnode_h1D)
  real(RP) :: M_h1D_r(Nnode_h1D_reconst,Nnode_h1D)

  real(RP) :: Minv(Nnode_h1D_reconst,Nnode_h1D_reconst)

  real(RP) :: Minv_Ml(Nnode_h1D_reconst,Nnode_h1D)
  real(RP) :: Minv_Mc(Nnode_h1D_reconst,Nnode_h1D)
  real(RP) :: Minv_Mr(Nnode_h1D_reconst,Nnode_h1D)

  real(RP) :: IntrpMat(1,Nnode_h1D_reconst)
  real(RP) :: tmpMat(1,Nnode_h1D)

  real(RP) :: x_c(1)

  integer :: PolyOrder
  integer :: PolyOrder_reconst

  integer :: Nnode_h1D_GL_
  real(RP), allocatable :: x_GL(:)
  !------------------------------------------------------------

  PolyOrder         = Nnode_h1D         - 1
  PolyOrder_reconst = Nnode_h1D_reconst - 1

  if ( present(Nnode_h1D_GL) ) then
    Nnode_h1D_GL_ = Nnode_h1D_GL
  else
    Nnode_h1D_GL_ = Nnode_h1D
  end if

  ! Original DG element:
  !     DOFs are located at LGL nodes.
  call elem1D%Init( PolyOrder, .false. )

  this%hHaloSize = elem1D%Np


  ! Polynomial space used for patch reconstruction.
  call elem1D_reconst%Init( PolyOrder_reconst, .false. )

  ! GL points at which reconstructed values are required.
  allocate( x_GL(Nnode_h1D_GL_) )
  x_GL(:) = Polynomial_GenGaussLegendrePt( Nnode_h1D_GL_ )

  ! Quadrature used to construct projection matrices.
  ! Keep the same choice as Reconstruction2.
  !
  NIntNode = ceiling( &
       0.5_RP * real(PolyOrder + PolyOrder_reconst,kind=RP) ) + 1

  allocate( r_int1D(NIntNode) )
  allocate( w_int1D(NIntNode) )
  allocate( x_int(NIntNode) )

  r_int1D(:) = Polynomial_GenGaussLegendrePt( NIntNode )
  w_int1D(:) = Polynomial_GenGaussLegendrePtIntWeight( NIntNode )

  allocate( lagr_l(NIntNode,Nnode_h1D) )
  allocate( lagr_c(NIntNode,Nnode_h1D) )
  allocate( lagr_r(NIntNode,Nnode_h1D) )

  allocate( rec_lagr_l(NIntNode,Nnode_h1D_reconst) )
  allocate( rec_lagr_c(NIntNode,Nnode_h1D_reconst) )
  allocate( rec_lagr_r(NIntNode,Nnode_h1D_reconst) )

  ! Inverse mass matrix in reconstruction space.
  Minv(:,:) = elem1D_reconst%invM(:,:)

  ! The target point is always mapped onto the center of the reconstructed patch.
  x_c(1) = 0.0_RP
  IntrpMat(:,:) = Polynomial_GenLagrangePoly( elem1D_reconst%PolyOrder, elem1D_reconst%x1, x_c )


  allocate( this%Ml_tr(Nnode_h1D,Nnode_h1D_GL_) )
  allocate( this%Mc_tr(Nnode_h1D,Nnode_h1D_GL_) )
  allocate( this%Mr_tr(Nnode_h1D,Nnode_h1D_GL_) )
  
  this%Ml_tr(:,:) = 0.0_RP
  this%Mc_tr(:,:) = 0.0_RP
  this%Mr_tr(:,:) = 0.0_RP

  !- Loop over arbitrary-order GL nodes.
  !

  do pg = 1, Nnode_h1D_GL_

    x0 = x_GL(pg)

    !==========================================================
    ! Left element contribution
    !
    ! Original-coordinate interval: [x0, 1]
    ! is mapped to the left part of the reconstructed patch.
    !==========================================================

    xl_rec = -1.0_RP
    xr_rec = xl_rec + 0.5_RP * (1.0_RP - x0)

    coef_l = 0.5_RP * (xr_rec - xl_rec)

    x_int(:) = xl_rec &
             + coef_l * (1.0_RP + r_int1D(:))

    rec_lagr_l(:,:) = Polynomial_GenLagrangePoly( &
         PolyOrder_reconst, &
         elem1D_reconst%x1, &
         x_int )

    xl = x0
    xr = 1.0_RP

    x_int(:) = xl &
             + 0.5_RP * (xr-xl) * (1.0_RP+r_int1D(:))

    lagr_l(:,:) = Polynomial_GenLagrangePoly( &
         elem1D%PolyOrder, &
         elem1D%x1, &
         x_int )

    !==========================================================
    ! Center element contribution
    !==========================================================

    xl_rec = xr_rec
    xr_rec = xl_rec + 1.0_RP

    coef_c = 0.5_RP * (xr_rec-xl_rec)

    x_int(:) = xl_rec &
             + coef_c * (1.0_RP+r_int1D(:))

    rec_lagr_c(:,:) = Polynomial_GenLagrangePoly( &
         PolyOrder_reconst, &
         elem1D_reconst%x1, &
         x_int )

    x_int(:) = r_int1D(:)

    lagr_c(:,:) = Polynomial_GenLagrangePoly( &
         elem1D%PolyOrder, &
         elem1D%x1, &
         x_int )

    !==========================================================
    ! Right element contribution
    !
    ! Original-coordinate interval: [-1, x0]
    ! is mapped to the right part of the reconstructed patch.
    !==========================================================

    xl_rec = xr_rec
    xr_rec = xl_rec + 0.5_RP * (x0 + 1.0_RP)
    coef_r = 0.5_RP * (xr_rec-xl_rec)
    x_int(:) = xl_rec + coef_r * (1.0_RP+r_int1D(:))
    rec_lagr_r(:,:) = Polynomial_GenLagrangePoly( PolyOrder_reconst, elem1D_reconst%x1, x_int )

    xl = -1.0_RP
    xr = x0
    x_int(:) = xl + 0.5_RP * (xr-xl) * (1.0_RP+r_int1D(:))
    lagr_r(:,:) = Polynomial_GenLagrangePoly( elem1D%PolyOrder, elem1D%x1, x_int )

    !==========================================================
    ! Cross mass matrices
    !==========================================================

    do p2 = 1, Nnode_h1D
      do p1 = 1, Nnode_h1D_reconst
        M_h1D_l(p1,p2) = coef_l * sum( w_int1D(:) * lagr_l(:,p2) * rec_lagr_l(:,p1) )
        M_h1D_c(p1,p2) = coef_c * sum( w_int1D(:) * lagr_c(:,p2) * rec_lagr_c(:,p1) )
        M_h1D_r(p1,p2) = coef_r * sum( w_int1D(:) * lagr_r(:,p2) * rec_lagr_r(:,p1) )
      end do
    end do

    !==========================================================
    ! Reconstruction coefficients
    !==========================================================

    Minv_Ml(:,:) = matmul( Minv, M_h1D_l )
    Minv_Mc(:,:) = matmul( Minv, M_h1D_c )
    Minv_Mr(:,:) = matmul( Minv, M_h1D_r )

    !==========================================================
    ! Evaluate reconstructed polynomial at patch center.
    !
    ! The center corresponds to x0 in the original
    ! central element.
    !==========================================================

    tmpMat(:,:) = matmul( IntrpMat, Minv_Ml )
    this%Ml_tr(:,pg) = tmpMat(1,:)

    tmpMat(:,:) = matmul( IntrpMat, Minv_Mc )
    this%Mc_tr(:,pg) = tmpMat(1,:)

    tmpMat(:,:) = matmul( IntrpMat, Minv_Mr )
    this%Mr_tr(:,pg) = tmpMat(1,:)
  end do

  !------------------------------------------------------------

  deallocate( lagr_l, lagr_c, lagr_r )
  deallocate( rec_lagr_l, rec_lagr_c, rec_lagr_r )
  deallocate( r_int1D, w_int1D, x_int )

  call elem1D%Final()
  call elem1D_reconst%Final()
  return
end subroutine MeshFieldFilterOperationBase_prepair_reconstruct2_GL_matrix  

!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_prepair_interface_correction( this, Nnode_h1D, IF_r )
    use scale_element_line, only: LineElement
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D
    integer, intent(in), optional :: IF_r

    type(LineElement) :: elem1D
    !---------------------------------------------

    if ( present(IF_r) ) then
      this%IF_r = IF_r
    else
      this%IF_r = Nnode_h1D
    end if
    call elem1D%Init( Nnode_h1D-1, .false. )

    this%hHaloSize = elem1D%Np

    allocate( this%IF_gL(elem1D%Np) )
    allocate( this%IF_gR(elem1D%Np) )
    this%IF_gL(:) = ( 0.5_RP * ( 1.0_RP - elem1D%x1(:) ) )**this%IF_r
    this%IF_gR(:) = ( 0.5_RP * ( 1.0_RP + elem1D%x1(:) ) )**this%IF_r

    call elem1D%Final()
    return
  end subroutine MeshFieldFilterOperationBase_prepair_interface_correction

!OCL SERIAL
  subroutine calc_filter_kenrnel( filter_kernel, &
      FilterShape, x, filter_width, Np )
    implicit none
    integer, intent(in) :: Np
    real(RP), intent(out) :: filter_kernel(Np)
    character(*), intent(in) :: FilterShape
    real(RP), intent(in) :: x(Np)
    real(RP), intent(in) :: filter_width
    !------------------------------------------------

    select case(FilterShape)
    case( "GAUSSIAN")
      filter_kernel(:) = exp( - (x(:)/filter_width)**2 )
    case( "TOPHAT")
      filter_kernel(:) = 0.5_RP * ( sign(1.0_RP, x(:) + 0.5_RP * filter_width) - sign(1.0_RP, x(:) - 0.5_RP * filter_width) )
    case default
      LOG_ERROR("MeshFieldFilterOperation3D_calc_filter_kernel",*) "The specified FilterShape is not supported. Check!", FilterShape
      call PRC_abort
    end select
    return
  end subroutine calc_filter_kenrnel

!-- A{S}M{M} reconstruction from element moments ------------------------------

  !> Prepare the operator matrices for the A{S}M{M} reconstruction.
  !!
  !! A polynomial p(s) of degree D = S(M+1)-1 is determined so that its Legendre moments 0..M
  !! on each of the S elements (the central element e and h=(S-1)/2 elements on each side)
  !! coincide with those of the DG solution. The output is p at the LGL nodes of the element e.
  !! Here s = (x - x_e)/Delta is the local coordinate, and s = k + xi/2 in the element e+k.
  !!
  !! As a nodal operator, q_out = sum_k B_k q_{e+k} with B_k = W A^-1 Pi_k C, where
  !!   C(m,j)   : nodal values -> Legendre coefficients (moments) 0..M,
  !!   A(r,p)   : moment m of the basis function phi_p on the element e+k (r=(k,m)),
  !!   W(j,p)   : phi_p(xi_j/2).
  !! The basis is phi_p(s) = P_p(2s/S) (Legendre polynomials mapped to [-S/2,S/2]) to keep A well conditioned.
  !! The matrices are constructed in double precision, and the transposes of B_{-1}, B_0, B_{+1}
  !! are stored in Ml_tr, Mc_tr, Mr_tr so that MeshFieldFilterOperationBase_apply_reconst1d_{x,y}_2 can be used.
!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_prepair_moment_recon_matrix( this, Nnode_h1D, NSten, MomOrd )
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D !< Number of nodes in 1D horizontal direction
    integer, intent(in) :: NSten     !< Number of elements used in the reconstruction (S)
    integer, intent(in) :: MomOrd    !< Maximum order of moments to be matched (M)

    integer :: Np, PolyOrder
    integer :: hw         ! half width of the stencil, (S-1)/2
    integer :: PolyDegRec ! degree of the reconstructed polynomial, D
    integer :: NDOF       ! D + 1 = S (M+1)
    integer :: Nq

    real(DP), allocatable :: xi(:), w_lgl(:)
    real(DP), allocatable :: xq(:), wq(:)
    real(DP), allocatable :: Vmat(:,:), invVmat(:,:)
    real(DP), allocatable :: Amat(:,:), invAmat(:,:)
    real(DP), allocatable :: Wmat(:,:), Gmat(:,:)
    real(DP), allocatable :: Bmat(:,:,:)
    real(DP), allocatable :: P_m(:), P_p(:)

    integer :: k, mm, pp, iq, i, j, ir, nd, ierr
    real(DP) :: s_loc

    ! Variables for self-check
    real(DP) :: err_rowsum, err_cons_c, err_cons_n, err_sym, err_poly
    real(DP), allocatable :: q_in(:,:), q_out(:)
    integer :: nd_max
    real(DP), parameter :: TOL_CHECK = 1.0E-9_DP
    !--------------------------------------------------

    Np = Nnode_h1D
    PolyOrder = Np - 1

    if ( NSten < 1 .or. mod(NSten,2) == 0 ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "The number of elements S must be a positive odd number. Check! S=", NSten
      call PRC_abort
    end if
    if ( NSten > 3 ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "S > 3 requires a halo wider than one element, which is not supported yet. Check! S=", NSten
      call PRC_abort
    end if
    if ( MomOrd < 0 .or. MomOrd > PolyOrder ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "The moment order M must be in [0, Nnode_h1D-1]. Check! M=", MomOrd
      call PRC_abort
    end if

    hw = ( NSten - 1 ) / 2
    NDOF = NSten * ( MomOrd + 1 )
    PolyDegRec = NDOF - 1

    this%hHaloSize = Np

    allocate( xi(Np), w_lgl(Np) )
    allocate( Vmat(Np,Np), invVmat(Np,Np) )
    allocate( Amat(NDOF,NDOF), invAmat(NDOF,NDOF) )
    allocate( Wmat(Np,NDOF), Gmat(Np,NDOF) )
    allocate( Bmat(Np,Np,-1:1) )
    allocate( P_m(0:max(PolyOrder,MomOrd)), P_p(0:PolyDegRec) )

    !- LGL nodes and weights (double precision)
    call gen_lgl_pt_dp( PolyOrder, xi, w_lgl )

    !- Moments of the nodal data: Legendre coefficients c = V^-1 q, V(j,n) = P_n(xi_j)
    !  For q = sum_n c_n P_n, the moment (2m+1)/2 int q P_m dxi equals c_m.
    do j=1, Np
      call legendre_poly_dp( PolyOrder, xi(j), P_m(0:PolyOrder) )
      Vmat(j,:) = P_m(0:PolyOrder)
    end do
    call invert_matrix_dp( Np, Vmat, invVmat, ierr )
    if ( ierr /= 0 ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "Failed to invert the Vandermonde matrix."
      call PRC_abort
    end if

    !- Condition matrix A: A((k,m),p) = (2m+1)/2 int_{-1}^{1} phi_p(k + xi/2) P_m(xi) dxi
    !  The integrand has degree D+M, so Gauss-Legendre quadrature with Nq points is exact.
    Nq = ( PolyDegRec + MomOrd ) / 2 + 2
    allocate( xq(Nq), wq(Nq) )
    call gen_gl_pt_dp( Nq, xq, wq )

    Amat(:,:) = 0.0_DP
    do k=-hw, hw
      do iq=1, Nq
        call legendre_poly_dp( MomOrd, xq(iq), P_m(0:MomOrd) )
        s_loc = real(k,kind=DP) + 0.5_DP * xq(iq)
        call legendre_poly_dp( PolyDegRec, 2.0_DP * s_loc / real(NSten,kind=DP), P_p(:) )
        do mm=0, MomOrd
          ir = ( k + hw ) * ( MomOrd + 1 ) + mm + 1
          do pp=0, PolyDegRec
            Amat(ir,pp+1) = Amat(ir,pp+1) &
              + 0.5_DP * real(2*mm+1,kind=DP) * wq(iq) * P_m(mm) * P_p(pp)
          end do
        end do
      end do
    end do
    call invert_matrix_dp( NDOF, Amat, invAmat, ierr )
    if ( ierr /= 0 ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "Failed to invert the condition matrix A."
      call PRC_abort
    end if

    !- Evaluation matrix W(j,p) = phi_p(xi_j/2) = P_p(xi_j/S)
    do j=1, Np
      call legendre_poly_dp( PolyDegRec, xi(j) / real(NSten,kind=DP), P_p(:) )
      Wmat(j,:) = P_p(:)
    end do
    Gmat(:,:) = matmul( Wmat, invAmat )

    !- B_k = G(:,block k) C,  C = rows 0..M of V^-1
    Bmat(:,:,:) = 0.0_DP
    do k=-hw, hw
      ir = ( k + hw ) * ( MomOrd + 1 )
      Bmat(:,:,k) = matmul( Gmat(:,ir+1:ir+MomOrd+1), invVmat(1:MomOrd+1,:) )
    end do

    allocate( this%Ml_tr(Np,Np) )
    allocate( this%Mc_tr(Np,Np) )
    allocate( this%Mr_tr(Np,Np) )
    this%Ml_tr(:,:) = real( transpose( Bmat(:,:,-1) ), kind=RP )
    this%Mc_tr(:,:) = real( transpose( Bmat(:,:, 0) ), kind=RP )
    this%Mr_tr(:,:) = real( transpose( Bmat(:,:,+1) ), kind=RP )

    !- Self-check of the properties of the operator --------------
    err_rowsum = 0.0_DP; err_cons_c = 0.0_DP; err_cons_n = 0.0_DP; err_sym = 0.0_DP
    do i=1, Np
      ! (a) constants are preserved
      err_rowsum = max( err_rowsum, abs( sum( Bmat(i,:,-1) + Bmat(i,:,0) + Bmat(i,:,1) ) - 1.0_DP ) )
      ! (b) element mean is preserved element by element: w^T B0 = w^T, w^T B+-1 = 0
      err_cons_c = max( err_cons_c, abs( sum( w_lgl(:) * Bmat(:,i,0) ) - w_lgl(i) ) )
      err_cons_n = max( err_cons_n, abs( sum( w_lgl(:) * Bmat(:,i,-1) ) ), abs( sum( w_lgl(:) * Bmat(:,i,1) ) ) )
      ! (c) reflection symmetry: J B-1 J = B+1, J B0 J = B0
      do j=1, Np
        err_sym = max( err_sym, &
          abs( Bmat(Np+1-i,Np+1-j,-1) - Bmat(i,j,1) ), abs( Bmat(Np+1-i,Np+1-j,0) - Bmat(i,j,0) ) )
      end do
    end do
    ! (d) reproduction of polynomials representable on the input elements (degree <= min(D,Np-1))
    nd_max = min( PolyDegRec, PolyOrder )
    allocate( q_in(Np,-1:1), q_out(Np) )
    err_poly = 0.0_DP
    do nd=0, nd_max
      q_in(:,:) = 0.0_DP
      do k=-hw, hw
        q_in(:,k) = ( real(k,kind=DP) + 0.5_DP * xi(:) )**nd
      end do
      q_out(:) = matmul( Bmat(:,:,-1), q_in(:,-1) ) + matmul( Bmat(:,:,0), q_in(:,0) ) + matmul( Bmat(:,:,1), q_in(:,1) )
      err_poly = max( err_poly, maxval( abs( q_out(:) - ( 0.5_DP * xi(:) )**nd ) ) )
    end do

    LOG_INFO("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",'(a,i0,a,i0,a,i0,a,i0)') &
      "A{S}M{M} reconstruction: S=", NSten, ", M=", MomOrd, ", D=", PolyDegRec, ", Np=", Np
    LOG_INFO("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",'(a,4es10.2)') &
      "  self-check errors (row sum, w^T B0 - w^T, w^T B+-1, reflection):", err_rowsum, err_cons_c, err_cons_n, err_sym
    LOG_INFO("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",'(a,i0,a,es10.2)') &
      "  self-check error (polynomial reproduction up to degree ", nd_max, "):", err_poly
    if ( max( err_rowsum, err_sym, err_poly ) > TOL_CHECK ) then
      LOG_WARN("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "The self-check errors exceed the tolerance. Check!"
    end if
    ! The element mean is exactly preserved only when the LGL quadrature integrates p exactly (D <= 2Np-3).
    if ( PolyDegRec <= 2*Np - 3 .and. max( err_cons_c, err_cons_n ) > TOL_CHECK ) then
      LOG_WARN("MeshFieldFilterOperationBase_prepair_moment_recon_matrix",*) "The element mean is not preserved within the tolerance. Check!"
    end if

    deallocate( xi, w_lgl, xq, wq, Vmat, invVmat, Amat, invAmat, Wmat, Gmat, Bmat, P_m, P_p, q_in, q_out )
    return
  end subroutine MeshFieldFilterOperationBase_prepair_moment_recon_matrix

  !> Prepare the matrices of NotchB, a notch-type filter with zero response at all element harmonics (lambda = Delta/n).
  !!
  !! The operator is q_out = (1-beta) S2 S1 q + beta B q, where
  !!   S1 : convolution with K1 = box_Delta * P (support |s| <= Delta). The factor box_Delta gives H = 0 at k Delta = 2 pi n.
  !!   S2 : convolution with G (support |s| <= Delta), which compensates the passband (lambda >= 1.5 Delta).
  !!   B  : the same filter (K1 * G) scaled by 1/2 (support |s| <= Delta). Its response at lambda = Delta is ~1.
  !! beta = eps / H_B(lambda=Delta) gives the response eps at lambda = Delta, while H ~ 0 is kept for lambda <= Delta/2.
  !! Each operator only uses the neighboring elements, so S2 S1 is applied in two stages with a halo exchange between them.
  !! Each output is the value of the convolution at the LGL nodes (translation invariant except for the nodal evaluation).
  !! The matrices are constructed in double precision. The transposes are stored as
  !!   S1: Ml_tr, Mc_tr, Mr_tr,  S2: NotchB_S2{l,c,r}_tr,  B: NotchB_B{l,c,r}_tr.
!OCL SERIAL
  subroutine MeshFieldFilterOperationBase_prepair_notchB_matrix( this, Nnode_h1D, eps )
    implicit none
    class(MeshFieldFilterOperationBase), intent(inout) :: this
    integer, intent(in) :: Nnode_h1D !< Number of nodes in 1D horizontal direction
    real(RP), intent(in) :: eps      !< Response at lambda = Delta

    integer :: Np, PolyOrder
    integer, parameter :: Nq = 16
    real(DP) :: xq(Nq), wq(Nq)
    real(DP), allocatable :: xi(:), w_lgl(:)
    real(DP), allocatable :: Vmat(:,:), invVmat(:,:), P_m(:)
    real(DP), allocatable :: B1(:,:,:), B2(:,:,:), BB(:,:,:)
    integer :: i, j, k, ierr

    real(DP), parameter :: PI_DP = 3.14159265358979323846_DP
    real(DP) :: H0_D, H0_2D, H0_15D, HB_D, HB_D_chk, beta
    real(DP) :: err_rowsum, err_sym, err_notch, err_lin, err_hb
    real(DP), parameter :: TOL_CHECK = 1.0E-10_DP
    !--------------------------------------------------

    Np = Nnode_h1D
    PolyOrder = Np - 1

    if ( eps < 0.0_RP .or. eps >= 1.0_RP ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_notchB_matrix",*) "NotchB_eps must be in [0, 1). Check! eps=", eps
      call PRC_abort
    end if

    this%hHaloSize = Np

    allocate( xi(Np), w_lgl(Np), Vmat(Np,Np), invVmat(Np,Np), P_m(0:PolyOrder) )
    allocate( B1(Np,Np,-1:1), B2(Np,Np,-1:1), BB(Np,Np,-1:1) )

    call gen_lgl_pt_dp( PolyOrder, xi, w_lgl )
    call gen_gl_pt_dp( Nq, xq, wq )
    do j=1, Np
      call legendre_poly_dp( PolyOrder, xi(j), P_m(:) )
      Vmat(j,:) = P_m(:)
    end do
    call invert_matrix_dp( Np, Vmat, invVmat, ierr )
    if ( ierr /= 0 ) then
      LOG_ERROR("MeshFieldFilterOperationBase_prepair_notchB_matrix",*) "Failed to invert the Vandermonde matrix."
      call PRC_abort
    end if

    !- Matrices of the convolutions evaluated at the LGL nodes
    call notchB_kernel_matrix( B1, NOTCHB_KERNEL_K1, Np, xi, invVmat, Nq, xq, wq )
    call notchB_kernel_matrix( B2, NOTCHB_KERNEL_G,  Np, xi, invVmat, Nq, xq, wq )

    !- Responses (continuous): H0 = H_K1 * H_G, H_B(a) = H0(a/2)
    H0_D   = notchB_kernel_cos_moment( NOTCHB_KERNEL_K1, 2.0_DP*PI_DP,        Nq, xq, wq ) &
           * notchB_kernel_cos_moment( NOTCHB_KERNEL_G,  2.0_DP*PI_DP,        Nq, xq, wq )
    H0_2D  = notchB_kernel_cos_moment( NOTCHB_KERNEL_K1, PI_DP,               Nq, xq, wq ) &
           * notchB_kernel_cos_moment( NOTCHB_KERNEL_G,  PI_DP,               Nq, xq, wq )
    H0_15D = notchB_kernel_cos_moment( NOTCHB_KERNEL_K1, 2.0_DP*PI_DP/1.5_DP, Nq, xq, wq ) &
           * notchB_kernel_cos_moment( NOTCHB_KERNEL_G,  2.0_DP*PI_DP/1.5_DP, Nq, xq, wq )
    HB_D     = H0_2D
    beta = real(eps,kind=DP) / HB_D
    this%NotchB_beta = real(beta, kind=RP)

    err_hb = 0.0_DP
    if ( eps > 0.0_RP ) then
      call notchB_kernel_matrix( BB, NOTCHB_KERNEL_B, Np, xi, invVmat, Nq, xq, wq )
      ! Consistency between the half-scale kernel (convolution evaluated by quadrature) and H0(a/2)
      HB_D_chk = notchB_kernel_cos_moment( NOTCHB_KERNEL_B, 2.0_DP*PI_DP, Nq, xq, wq )
      err_hb = abs( HB_D_chk - HB_D )
    end if

    allocate( this%Ml_tr(Np,Np), this%Mc_tr(Np,Np), this%Mr_tr(Np,Np) )
    allocate( this%NotchB_S2l_tr(Np,Np), this%NotchB_S2c_tr(Np,Np), this%NotchB_S2r_tr(Np,Np) )
    this%Ml_tr(:,:) = real( transpose( B1(:,:,-1) ), kind=RP )
    this%Mc_tr(:,:) = real( transpose( B1(:,:, 0) ), kind=RP )
    this%Mr_tr(:,:) = real( transpose( B1(:,:,+1) ), kind=RP )
    this%NotchB_S2l_tr(:,:) = real( transpose( B2(:,:,-1) ), kind=RP )
    this%NotchB_S2c_tr(:,:) = real( transpose( B2(:,:, 0) ), kind=RP )
    this%NotchB_S2r_tr(:,:) = real( transpose( B2(:,:,+1) ), kind=RP )
    if ( eps > 0.0_RP ) then
      allocate( this%NotchB_Bl_tr(Np,Np), this%NotchB_Bc_tr(Np,Np), this%NotchB_Br_tr(Np,Np) )
      this%NotchB_Bl_tr(:,:) = real( transpose( BB(:,:,-1) ), kind=RP )
      this%NotchB_Bc_tr(:,:) = real( transpose( BB(:,:, 0) ), kind=RP )
      this%NotchB_Br_tr(:,:) = real( transpose( BB(:,:,+1) ), kind=RP )
    end if

    !- Self-check of the properties of the operators --------------
    err_rowsum = 0.0_DP; err_sym = 0.0_DP; err_notch = 0.0_DP; err_lin = 0.0_DP
    call check_matrix( B1 )
    call check_matrix( B2 )
    if ( eps > 0.0_RP ) call check_matrix( BB )
    ! Stage 1 maps any element-periodic pattern to its element mean: sum_k B1(i,j,k) = w_j / 2
    do i=1, Np
    do j=1, Np
      err_notch = max( err_notch, abs( B1(i,j,-1) + B1(i,j,0) + B1(i,j,1) - 0.5_DP * w_lgl(j) ) )
    end do
    end do

    LOG_INFO("MeshFieldFilterOperationBase_prepair_notchB_matrix",'(a,es12.4,a,es12.4,a,i0)') &
      "NotchB: eps=", eps, ", beta=", beta, ", Np=", Np
    LOG_INFO("MeshFieldFilterOperationBase_prepair_notchB_matrix",'(a,3f10.6,a,f10.6)') &
      "  H0 (continuous) at lambda = 2, 1.5, 1 Delta:", H0_2D, H0_15D, H0_D, ";  H at lambda = Delta:", (1.0_DP-beta)*H0_D + beta*HB_D
    LOG_INFO("MeshFieldFilterOperationBase_prepair_notchB_matrix",'(a,5es10.2)') &
      "  self-check errors (row sum, reflection, notch of stage 1, linear reproduction, H_B):", &
      err_rowsum, err_sym, err_notch, err_lin, err_hb
    if ( max( err_rowsum, err_sym, err_notch, err_lin, err_hb, abs(H0_D) ) > TOL_CHECK ) then
      LOG_WARN("MeshFieldFilterOperationBase_prepair_notchB_matrix",*) "The self-check errors exceed the tolerance. Check!"
    end if

    deallocate( xi, w_lgl, Vmat, invVmat, P_m, B1, B2, BB )
    return
  contains
    subroutine check_matrix( Bm )
      implicit none
      real(DP), intent(in) :: Bm(Np,Np,-1:1)
      integer :: ii, jj, kk
      real(DP) :: q_out
      !------------------
      do ii=1, Np
        ! (a) constants are preserved
        err_rowsum = max( err_rowsum, abs( sum( Bm(ii,:,-1) + Bm(ii,:,0) + Bm(ii,:,1) ) - 1.0_DP ) )
        ! (b) reflection symmetry: J B-1 J = B+1, J B0 J = B0
        do jj=1, Np
          err_sym = max( err_sym, &
            abs( Bm(Np+1-ii,Np+1-jj,-1) - Bm(ii,jj,1) ), abs( Bm(Np+1-ii,Np+1-jj,0) - Bm(ii,jj,0) ) )
        end do
        ! (c) linear functions are reproduced (symmetric kernels with unit integral)
        q_out = 0.0_DP
        do kk=-1, 1
          q_out = q_out + sum( Bm(ii,:,kk) * ( real(kk,kind=DP) + 0.5_DP * ( xi(:) + 1.0_DP ) ) )
        end do
        err_lin = max( err_lin, abs( q_out - 0.5_DP * ( xi(ii) + 1.0_DP ) ) )
      end do
      return
    end subroutine check_matrix
  end subroutine MeshFieldFilterOperationBase_prepair_notchB_matrix

  !> Kernels of NotchB as functions of s (in units of the element width Delta)
!OCL SERIAL
  function notchB_kernel( kid, s, Nq, xq, wq ) result(K)
    implicit none
    integer, intent(in) :: kid
    real(DP), intent(in) :: s
    integer, intent(in) :: Nq
    real(DP), intent(in) :: xq(Nq), wq(Nq)
    real(DP) :: K

    real(DP) :: pts(5), t, a, b
    integer :: npt, ip, iq
    !--------------------------------------------------

    K = 0.0_DP
    if ( abs(s) > 1.0_DP ) return

    select case( kid )
    case( NOTCHB_KERNEL_K1 )
      K = notchB_K1( s )
    case( NOTCHB_KERNEL_G )
      K = notchB_G( s )
    case( NOTCHB_KERNEL_B )
      ! K_B(s) = int K1h(t) Gh(s-t) dt, K1h(t) = 2 K1(2t) (|t| <= 1/2), Gh(u) = 2 G(2u) (|u| <= 1/2)
      pts(:) = (/ -0.5_DP, 0.0_DP, 0.5_DP, s - 0.5_DP, s + 0.5_DP /)
      call sort_unique_dp( pts, npt, -0.5_DP, 0.5_DP )
      do ip=1, npt-1
        a = pts(ip); b = pts(ip+1)
        do iq=1, Nq
          t = a + 0.5_DP * ( b - a ) * ( xq(iq) + 1.0_DP )
          if ( abs( s - t ) <= 0.5_DP ) &
            K = K + 0.5_DP * ( b - a ) * wq(iq) * 2.0_DP * notchB_K1( 2.0_DP * t ) * 2.0_DP * notchB_G( 2.0_DP * ( s - t ) )
        end do
      end do
    end select
    return
  contains
    !> K1(s) = int_{s-1/2}^{s+1/2} P(u) du (clipped to |u| <= 1/2), P(u) = 2 sum_n p_n P_2n(2u)
    function notchB_K1( s_ ) result(v)
      real(DP), intent(in) :: s_
      real(DP) :: v
      v = 0.0_DP
      if ( abs(s_) > 1.0_DP ) return
      v = antideriv_P( min( s_ + 0.5_DP, 0.5_DP ) ) - antideriv_P( max( s_ - 0.5_DP, -0.5_DP ) )
    end function notchB_K1
    !> F(u) = sum_n p_n int_0^{2u} P_2n(t) dt, using int P_m = (P_{m+1} - P_{m-1}) / (2m+1)
    function antideriv_P( u ) result(v)
      real(DP), intent(in) :: u
      real(DP) :: v
      real(DP) :: PL(0:2*NOTCHB_NP)
      integer :: n
      call legendre_poly_dp( 2*NOTCHB_NP, 2.0_DP * u, PL(:) )
      v = NOTCHB_COEF_P(0) * PL(1)
      do n=1, NOTCHB_NP-1
        v = v + NOTCHB_COEF_P(n) * ( PL(2*n+1) - PL(2*n-1) ) / real(4*n+1,kind=DP)
      end do
    end function antideriv_P
    !> G(s) = sum_n c_n P_2n(s), |s| <= 1
    function notchB_G( s_ ) result(v)
      real(DP), intent(in) :: s_
      real(DP) :: v
      real(DP) :: PL(0:2*NOTCHB_NG-2)
      integer :: n
      v = 0.0_DP
      if ( abs(s_) > 1.0_DP ) return
      call legendre_poly_dp( 2*NOTCHB_NG-2, s_, PL(:) )
      do n=0, NOTCHB_NG-1
        v = v + NOTCHB_COEF_G(n) * PL(2*n)
      end do
    end function notchB_G
  end function notchB_kernel

  !> Matrices B(i,j,k) = int_{element k} K(x_i - y) l_j(y) dy (k = -1, 0, +1), normalized to unit row sums.
  !! The integration is split at the breakpoints of the kernels so that the Gauss-Legendre quadrature is exact.
!OCL SERIAL
  subroutine notchB_kernel_matrix( Bm, kid, Np, xi, invVmat, Nq, xq, wq )
    implicit none
    integer, intent(in) :: Np
    real(DP), intent(out) :: Bm(Np,Np,-1:1)
    integer, intent(in) :: kid
    real(DP), intent(in) :: xi(Np)
    real(DP), intent(in) :: invVmat(Np,Np)
    integer, intent(in) :: Nq
    real(DP), intent(in) :: xq(Nq), wq(Nq)

    real(DP), parameter :: s_brk(5) = (/ -1.0_DP, -0.5_DP, 0.0_DP, 0.5_DP, 1.0_DP /)
    real(DP) :: pts(7), x0, a, b, y, w, Kv, ksum
    real(DP) :: P_m(0:Np-1), lagr(Np)
    integer :: i, k, npt, ip, iq
    !--------------------------------------------------

    Bm(:,:,:) = 0.0_DP
    do i=1, Np
      x0 = 0.5_DP * ( xi(i) + 1.0_DP )
      do k=-1, 1
        pts(1:5) = x0 - s_brk(:)
        pts(6) = real(k,kind=DP); pts(7) = real(k+1,kind=DP)
        call sort_unique_dp( pts, npt, real(k,kind=DP), real(k+1,kind=DP) )
        do ip=1, npt-1
          a = pts(ip); b = pts(ip+1)
          do iq=1, Nq
            y = a + 0.5_DP * ( b - a ) * ( xq(iq) + 1.0_DP )
            w = 0.5_DP * ( b - a ) * wq(iq)
            Kv = notchB_kernel( kid, x0 - y, Nq, xq, wq )
            call legendre_poly_dp( Np-1, 2.0_DP * ( y - real(k,kind=DP) ) - 1.0_DP, P_m(:) )
            lagr(:) = matmul( P_m(:), invVmat(:,:) )
            Bm(i,:,k) = Bm(i,:,k) + w * Kv * lagr(:)
          end do
        end do
      end do
    end do

    ! The kernels have unit integrals by design; remove the small residual of the design.
    ksum = notchB_kernel_cos_moment( kid, 0.0_DP, Nq, xq, wq )
    Bm(:,:,:) = Bm(:,:,:) / ksum
    return
  end subroutine notchB_kernel_matrix

  !> int_{-1}^{1} K(s) cos(a s) ds (continuous response of an even kernel)
!OCL SERIAL
  function notchB_kernel_cos_moment( kid, a, Nq, xq, wq ) result(H)
    implicit none
    integer, intent(in) :: kid
    real(DP), intent(in) :: a
    integer, intent(in) :: Nq
    real(DP), intent(in) :: xq(Nq), wq(Nq)
    real(DP) :: H

    integer, parameter :: NSEG = 16 ! sub-intervals of width 1/8 (aligned with the breakpoints)
    real(DP) :: sl, sr, s
    integer :: ip, iq
    !--------------------------------------------------
    H = 0.0_DP
    do ip=1, NSEG
      sl = -1.0_DP + 2.0_DP * real(ip-1,kind=DP) / real(NSEG,kind=DP)
      sr = sl + 2.0_DP / real(NSEG,kind=DP)
      do iq=1, Nq
        s = sl + 0.5_DP * ( sr - sl ) * ( xq(iq) + 1.0_DP )
        H = H + 0.5_DP * ( sr - sl ) * wq(iq) * notchB_kernel( kid, s, Nq, xq, wq ) * cos( a * s )
      end do
    end do
    return
  end function notchB_kernel_cos_moment

  !> Sort values in ascending order, remove duplicates, and keep only those in [lb, ub]
!OCL SERIAL
  subroutine sort_unique_dp( v, n, lb, ub )
    implicit none
    real(DP), intent(inout) :: v(:)
    integer, intent(out) :: n
    real(DP), intent(in) :: lb, ub

    real(DP) :: tmp(size(v)), t
    integer :: i, j, m
    real(DP), parameter :: TOL = 1.0E-14_DP
    !--------------------------------------------------
    m = 0
    do i=1, size(v)
      if ( v(i) >= lb - TOL .and. v(i) <= ub + TOL ) then
        m = m + 1; tmp(m) = min( max( v(i), lb ), ub )
      end if
    end do
    do i=2, m
      t = tmp(i); j = i - 1
      do while ( j >= 1 )
        if ( tmp(j) <= t ) exit
        tmp(j+1) = tmp(j); j = j - 1
      end do
      tmp(j+1) = t
    end do
    n = 0
    do i=1, m
      if ( n == 0 ) then
        n = 1; v(1) = tmp(i)
      else if ( tmp(i) - v(n) > TOL ) then
        n = n + 1; v(n) = tmp(i)
      end if
    end do
    return
  end subroutine sort_unique_dp

  !> Parse a name of the form 'A{S}M{M}' (e.g., 'A3M3').
  !! Return .true. and set S and M if the name matches the form.
!OCL SERIAL
  function parse_moment_recon_name( optr_name, NSten, MomOrd ) result(matched)
    implicit none
    character(*), intent(in) :: optr_name
    integer, intent(out) :: NSten
    integer, intent(out) :: MomOrd
    logical :: matched

    character(len=len_trim(optr_name)) :: str
    integer :: iM, ierr
    !--------------------------------------------------

    matched = .false.
    NSten = -1; MomOrd = -1
    str = trim(adjustl(optr_name))
    if ( len_trim(str) < 4 ) return
    if ( str(1:1) /= 'A' ) return
    iM = index( str, 'M' )
    if ( iM < 3 .or. iM == len_trim(str) ) return
    if ( verify( str(2:iM-1), '0123456789' ) /= 0 ) return
    if ( verify( str(iM+1:len_trim(str)), '0123456789' ) /= 0 ) return

    read(str(2:iM-1),*,iostat=ierr) NSten
    if ( ierr /= 0 ) return
    read(str(iM+1:len_trim(str)),*,iostat=ierr) MomOrd
    if ( ierr /= 0 ) return

    matched = .true.
    return
  end function parse_moment_recon_name

  !> Legendre polynomials P_0..P_n at x (double precision, three-term recurrence)
!OCL SERIAL
  subroutine legendre_poly_dp( n, x, P )
    implicit none
    integer, intent(in) :: n
    real(DP), intent(in) :: x
    real(DP), intent(out) :: P(0:n)

    integer :: l
    !--------------------------------------------------

    P(0) = 1.0_DP
    if ( n >= 1 ) P(1) = x
    do l=1, n-1
      P(l+1) = ( real(2*l+1,kind=DP) * x * P(l) - real(l,kind=DP) * P(l-1) ) / real(l+1,kind=DP)
    end do
    return
  end subroutine legendre_poly_dp

  !> Legendre-Gauss-Lobatto nodes (ascending order, -1 to 1) and weights of order N in double precision
!OCL SERIAL
  subroutine gen_lgl_pt_dp( N, x, w )
    implicit none
    integer, intent(in) :: N
    real(DP), intent(out) :: x(N+1)
    real(DP), intent(out) :: w(N+1)

    integer :: j, it
    real(DP) :: P(0:N), xold
    !--------------------------------------------------

    do j=1, N+1
      ! Newton iteration for (1-x^2) P_N'(x) = 0 based on the Chebyshev-Gauss-Lobatto initial guess
      x(j) = - cos( ( 4.0_DP * atan(1.0_DP) ) * real(j-1,kind=DP) / real(N,kind=DP) )
      do it=1, 100
        xold = x(j)
        call legendre_poly_dp( N, x(j), P )
        x(j) = xold - ( x(j) * P(N) - P(N-1) ) / ( real(N+1,kind=DP) * P(N) )
        if ( abs( x(j) - xold ) < 1.0E-15_DP ) exit
      end do
      call legendre_poly_dp( N, x(j), P )
      w(j) = 2.0_DP / ( real(N*(N+1),kind=DP) * P(N)**2 )
    end do
    return
  end subroutine gen_lgl_pt_dp

  !> Gauss-Legendre nodes and weights with n points in double precision
!OCL SERIAL
  subroutine gen_gl_pt_dp( n, x, w )
    implicit none
    integer, intent(in) :: n
    real(DP), intent(out) :: x(n)
    real(DP), intent(out) :: w(n)

    integer :: i, it
    real(DP) :: P(0:n), dPn, xold
    !--------------------------------------------------

    do i=1, n
      x(i) = - cos( ( 4.0_DP * atan(1.0_DP) ) * ( real(i,kind=DP) - 0.25_DP ) / ( real(n,kind=DP) + 0.5_DP ) )
      do it=1, 100
        xold = x(i)
        call legendre_poly_dp( n, xold, P )
        dPn = real(n,kind=DP) * ( xold * P(n) - P(n-1) ) / ( xold**2 - 1.0_DP )
        x(i) = xold - P(n) / dPn
        if ( abs( x(i) - xold ) < 1.0E-15_DP ) exit
      end do
      call legendre_poly_dp( n, x(i), P )
      dPn = real(n,kind=DP) * ( x(i) * P(n) - P(n-1) ) / ( x(i)**2 - 1.0_DP )
      w(i) = 2.0_DP / ( ( 1.0_DP - x(i)**2 ) * dPn**2 )
    end do
    return
  end subroutine gen_gl_pt_dp

  !> Inverse of a small dense matrix in double precision (Gauss-Jordan elimination with partial pivoting)
!OCL SERIAL
  subroutine invert_matrix_dp( n, A, Ainv, ierr )
    implicit none
    integer, intent(in) :: n
    real(DP), intent(in) :: A(n,n)
    real(DP), intent(out) :: Ainv(n,n)
    integer, intent(out) :: ierr

    real(DP) :: Wk(n,2*n), rowtmp(2*n), piv
    integer :: i, ip, r
    !--------------------------------------------------

    ierr = 0
    Wk(:,:) = 0.0_DP
    Wk(:,1:n) = A(:,:)
    do i=1, n
      Wk(i,n+i) = 1.0_DP
    end do

    do i=1, n
      ip = i - 1 + maxloc( abs( Wk(i:n,i) ), dim=1 )
      if ( abs( Wk(ip,i) ) <= tiny(1.0_DP) ) then
        ierr = 1
        return
      end if
      if ( ip /= i ) then
        rowtmp(:) = Wk(i,:); Wk(i,:) = Wk(ip,:); Wk(ip,:) = rowtmp(:)
      end if
      piv = Wk(i,i)
      Wk(i,:) = Wk(i,:) / piv
      do r=1, n
        if ( r /= i ) Wk(r,:) = Wk(r,:) - Wk(r,i) * Wk(i,:)
      end do
    end do
    Ainv(:,:) = Wk(:,n+1:2*n)
    return
  end subroutine invert_matrix_dp
end module scale_meshfield_filter_operation_base