!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / HEVI / Store of the vertical implicit solver
!!
!! @par Description
!!      Storage of the quantities reused by the vertical implicit solver of HEVI.
!!      - vi_step_store: the quantities reused within a time step (the LU factors of the
!!        var3 and uv block-tridiagonal systems and the penalty coefficient of the vertical
!!        numerical flux). The arrays are allocated in the first implicit solve of each step
!!        and deallocated at the end of the step (atm_dyn_dgm_hevi_vi_store_release).
!!      - vi_geom: the time-independent geometric quantities (vertical-only vmap and GsqrtV).
!!        They are computed at the first use and kept until the finalization.
!!      One store of each kind is kept for each local mesh (indexed by lcdomID); the lists
!!      are allocated at the initialization.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_hevi_vi_store
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_element_base, only: ElementBase3D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  public :: atm_dyn_dgm_hevi_vi_store_Init
  public :: atm_dyn_dgm_hevi_vi_store_Final
  public :: atm_dyn_dgm_hevi_vi_store_release
  public :: atm_dyn_dgm_hevi_vi_store_get
  public :: atm_dyn_dgm_hevi_vi_store_get_geom

  !-----------------------------------------------------------------------------
  !
  !++ Public types
  !
  !> State of the stored LU factors of a vertical implicit system
  type :: vi_lu_state
    logical :: valid = .false.     ! the factors are computed in the current step
    real(RP) :: impl_fac = 0.0_RP  ! the implicit factor used for the factors
  contains
    procedure :: reusable => vi_lu_state_reusable
    procedure :: set_valid => vi_lu_state_set_valid
  end type vi_lu_state

  !> Stored LU factors of the var3 (DENS, MOMZ, RHOT) system for one local mesh
  type, extends(vi_lu_state) :: vi_lu_var3
    real(RP), allocatable :: A(:,:,:,:,:,:)   ! LU factors of the diagonal blocks (im,3Nv,3Nv,jm,Ne2D,NeZ)
    integer,  allocatable :: ipiv(:,:,:,:,:)  ! pivot rows                         (im,3Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: L(:,:,:,:,:,:)   ! lower blocks                       (im,3Nv,3,jm,Ne2D,NeZ)
    real(RP), allocatable :: G(:,:,:,:,:,:)   ! D'^-1 U                            (im,3Nv,3,jm,Ne2D,NeZ)
  contains
    procedure :: alloc => vi_lu_var3_alloc
    procedure :: release => vi_lu_var3_release
  end type vi_lu_var3

  !> Stored LU factors of the uv (MOMX, MOMY) system for one local mesh
  type, extends(vi_lu_state) :: vi_lu_uv
    real(RP), allocatable :: A(:,:,:,:,:,:)   ! LU factors of the diagonal blocks (im,Nv,Nv,jm,Ne2D,NeZ)
    integer,  allocatable :: ipiv(:,:,:,:,:)  ! pivot rows                         (im,Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: L(:,:,:,:)       ! lower blocks                       (im*Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: G(:,:,:,:)       ! D'^-1 U                            (im*Nv,jm,Ne2D,NeZ)
  contains
    procedure :: alloc => vi_lu_uv_alloc
    procedure :: release => vi_lu_uv_release
  end type vi_lu_uv

  !> Stored penalty coefficient alpha of the vertical numerical flux (depends only on q^n)
  type :: vi_alph_store
    logical :: valid = .false.
    real(RP), allocatable :: alph(:,:)        ! (NfpTot,Ne)
  contains
    procedure :: release => vi_alph_store_release
  end type vi_alph_store

  !> Quantities stored within a time step for one local mesh
  type, public :: vi_step_store
    type(vi_lu_var3) :: var3
    type(vi_lu_uv) :: uv
    type(vi_alph_store) :: alph
  end type vi_step_store

  !> Time-independent geometric quantities for the vertical implicit solver of one local mesh.
  !! setup allocates the arrays and computes vmapM and vmapP; GsqrtV, whose definition
  !! depends on the model (regional or global), is set by the caller, which then sets
  !! initialized. The metrics of the mesh must be set before.
  type, public :: vi_geom
    logical :: initialized = .false.
    integer, allocatable :: vmapM(:,:)    ! vertical-only vmap (GetVmapZ3D) (NfpTot,Ne)
    integer, allocatable :: vmapP(:,:)    !                                 (NfpTot,Ne)
    real(RP), allocatable :: GsqrtV(:,:)  ! vertical metric factor          (Np,Ne)
  contains
    procedure :: setup => vi_geom_setup
  end type vi_geom

  !-----------------------------------------------------------------------------
  !
  !++ Private variables
  !
  type(vi_step_store), allocatable, target :: vi_store_list(:) ! indexed by lcdomID
  type(vi_geom), allocatable, target :: vi_geom_list(:)        ! indexed by lcdomID

contains
  !------------------------------------------------
  subroutine atm_dyn_dgm_hevi_vi_store_Init( mesh )
    implicit none
    class(MeshBase3D), intent(in) :: mesh
    !---------------------------------------------------------
    if ( allocated(vi_store_list) ) return
    allocate( vi_store_list(mesh%LOCAL_MESH_NUM) )
    allocate( vi_geom_list(mesh%LOCAL_MESH_NUM) )
    return
  end subroutine atm_dyn_dgm_hevi_vi_store_Init

  subroutine atm_dyn_dgm_hevi_vi_store_Final()
    implicit none
    !---------------------------------------------------------
    call atm_dyn_dgm_hevi_vi_store_release()
    if ( allocated(vi_store_list) ) deallocate( vi_store_list )
    if ( allocated(vi_geom_list) ) deallocate( vi_geom_list )
    return
  end subroutine atm_dyn_dgm_hevi_vi_store_Final

  !> Release the quantities stored for the reuse within a time step.
  !! Called at the end of each time step of the dynamics.
  subroutine atm_dyn_dgm_hevi_vi_store_release()
    implicit none
    integer :: n
    !---------------------------------------------------------
    if ( .not. allocated(vi_store_list) ) return
    do n=1, size(vi_store_list)
      call vi_store_list(n)%var3%release()
      call vi_store_list(n)%uv%release()
      call vi_store_list(n)%alph%release()
    end do
    return
  end subroutine atm_dyn_dgm_hevi_vi_store_release

  !> The store of the local mesh lcdomID
  function atm_dyn_dgm_hevi_vi_store_get( lcdomID ) result(store)
    implicit none
    integer, intent(in) :: lcdomID
    type(vi_step_store), pointer :: store
    !---------------------------------------------------------
    store => vi_store_list(lcdomID)
    return
  end function atm_dyn_dgm_hevi_vi_store_get

  !> The time-independent geometric quantities of the local mesh lcdomID
  function atm_dyn_dgm_hevi_vi_store_get_geom( lcdomID ) result(geom)
    implicit none
    integer, intent(in) :: lcdomID
    type(vi_geom), pointer :: geom
    !---------------------------------------------------------
    geom => vi_geom_list(lcdomID)
    return
  end function atm_dyn_dgm_hevi_vi_store_get_geom

  !-- type-bound procedures -------------------

  !> Whether the stored LU factors can be used for the system with impl_fac
  !! (the matrix depends only on q^n, fixed within a step, and on impl_fac)
  logical function vi_lu_state_reusable( this, impl_fac )
    implicit none
    class(vi_lu_state), intent(in) :: this
    real(RP), intent(in) :: impl_fac
    !---------------------------------------------------------
    vi_lu_state_reusable = this%valid .and. this%impl_fac == impl_fac
    return
  end function vi_lu_state_reusable

  subroutine vi_lu_state_set_valid( this, impl_fac )
    implicit none
    class(vi_lu_state), intent(inout) :: this
    real(RP), intent(in) :: impl_fac
    !---------------------------------------------------------
    this%valid = .true.
    this%impl_fac = impl_fac
    return
  end subroutine vi_lu_state_set_valid

  subroutine vi_lu_var3_alloc( this, lmesh, elem, im, jm )
    implicit none
    class(vi_lu_var3), intent(inout) :: this
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im, jm

    integer :: Nv3
    !---------------------------------------------------------
    if ( allocated(this%A) ) return
    Nv3 = 3 * elem%Nnode_v
    allocate( this%A(im,Nv3,Nv3,jm,lmesh%Ne2D,lmesh%NeZ) )
    allocate( this%ipiv(im,Nv3,jm,lmesh%Ne2D,lmesh%NeZ) )
    allocate( this%L(im,Nv3,3,jm,lmesh%Ne2D,lmesh%NeZ) )
    allocate( this%G(im,Nv3,3,jm,lmesh%Ne2D,lmesh%NeZ) )
    return
  end subroutine vi_lu_var3_alloc

  subroutine vi_lu_var3_release( this )
    implicit none
    class(vi_lu_var3), intent(inout) :: this
    !---------------------------------------------------------
    this%valid = .false.
    if ( allocated(this%A) ) deallocate( this%A, this%ipiv, this%L, this%G )
    return
  end subroutine vi_lu_var3_release

  subroutine vi_lu_uv_alloc( this, lmesh, elem, im, jm )
    implicit none
    class(vi_lu_uv), intent(inout) :: this
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im, jm

    integer :: Nv
    !---------------------------------------------------------
    if ( allocated(this%A) ) return
    Nv = elem%Nnode_v
    allocate( this%A(im,Nv,Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
    allocate( this%ipiv(im,Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
    allocate( this%L(im*Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
    allocate( this%G(im*Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
    return
  end subroutine vi_lu_uv_alloc

  subroutine vi_lu_uv_release( this )
    implicit none
    class(vi_lu_uv), intent(inout) :: this
    !---------------------------------------------------------
    this%valid = .false.
    if ( allocated(this%A) ) deallocate( this%A, this%ipiv, this%L, this%G )
    return
  end subroutine vi_lu_uv_release

  subroutine vi_alph_store_release( this )
    implicit none
    class(vi_alph_store), intent(inout) :: this
    !---------------------------------------------------------
    this%valid = .false.
    if ( allocated(this%alph) ) deallocate( this%alph )
    return
  end subroutine vi_alph_store_release


  subroutine vi_geom_setup( this, lmesh, elem )
    implicit none
    class(vi_geom), intent(inout) :: this
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    !---------------------------------------------------------
    if ( .not. allocated(this%vmapM) ) then
      allocate( this%vmapM(elem%NfpTot,lmesh%Ne), this%vmapP(elem%NfpTot,lmesh%Ne) )
      allocate( this%GsqrtV(elem%Np,lmesh%Ne) )
    end if
    call lmesh%GetVmapZ3D( this%vmapM, this%vmapP ) ! (out)
    return
  end subroutine vi_geom_setup

end module scale_atm_dyn_dgm_hevi_vi_store
