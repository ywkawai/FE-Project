!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / HEVI / Store of the vertical implicit solver
!!
!! @par Description
!!      Storage of the quantities reused by the vertical implicit solver of HEVI
!!      (AtmDynDGM_HEVI_vi_store, held by the dynamical core driver).
!!      - vi_step_store_lc: the quantities reused within a time step (the LU factors of the
!!        var3 and uv block-tridiagonal systems and the penalty coefficient of the vertical
!!        numerical flux). The arrays of the LU factors are allocated in the first implicit
!!        solve of each step and deallocated at the end of the step (Release). The array of
!!        the penalty coefficient is used in every call (whether reused or not), so that it is
!!        allocated at the initialization and only invalidated at the end of the step.
!!      - vi_geom_lc: the time-independent geometric quantities (vertical-only vmap and GsqrtV).
!!        They are kept until the finalization.
!!      One store of each kind is kept for each local mesh (indexed by lcdomID); the lists
!!      are allocated at the initialization (Init).
!!      Whether the quantities are reused within a step is set by VI_reuse_lu_flag in the
!!      namelist PARAM_ATMOS_DYN_HEVI_VI_SOLVER (read in Init; default: .true.). The LU factors are reused only
!!      with the kernels supporting it (atm_dyn_dgm_hevi_common_linalgebra_use_block_var3/uv).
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
  use scale_io
  use scale_prc

  use scale_element_base, only: ElementBase3D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures & types
  !
  
  !> State of a quantity stored within a time step for the reuse in the later calls of the step
  type :: vi_reuse_state
    logical :: reuse_enabled = .false.  !< Flag indicating if the quantity is kept for the reuse within a step (VI_reuse_lu_flag)
    logical :: valid = .false.          !< Flag indicating if the quantity is computed in the current step
  end type vi_reuse_state

  !> State of the stored LU factors of a vertical implicit system
  type, extends(vi_reuse_state) :: vi_lu_state
    real(RP) :: impl_fac = 0.0_RP       !< The factor with implicit scheme
  contains
    procedure :: reusable => vi_lu_state_reusable
    procedure :: set_valid => vi_lu_state_set_valid
  end type vi_lu_state

  !> Stored LU factors of the var3 (DENS, MOMZ, RHOT) system for one local mesh
  type, extends(vi_lu_state), public :: vi_lu_var3
    real(RP), allocatable :: A(:,:,:,:,:,:)   !<  LU factors of the diagonal blocks (im,3Nv,3Nv,jm,Ne2D,NeZ)
    integer,  allocatable :: ipiv(:,:,:,:,:)  !< Pivot rows                         (im,3Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: L(:,:,:,:,:,:)   !< Lower blocks                       (im,3Nv,3,jm,Ne2D,NeZ)
    real(RP), allocatable :: G(:,:,:,:,:,:)   !< D'^-1 U                            (im,3Nv,3,jm,Ne2D,NeZ)
  contains
    procedure :: alloc => vi_lu_var3_alloc
    procedure :: release => vi_lu_var3_release
  end type vi_lu_var3

  !> Stored LU factors of the uv (MOMX, MOMY) system for one local mesh
  type, extends(vi_lu_state), public :: vi_lu_uv
    real(RP), allocatable :: A(:,:,:,:,:,:)   !< LU factors of the diagonal blocks (im,Nv,Nv,jm,Ne2D,NeZ)
    integer,  allocatable :: ipiv(:,:,:,:,:)  !< Pivot rows                         (im,Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: L(:,:,:,:)       !< Lower blocks                       (im*Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: G(:,:,:,:)       !< D'^-1 U                            (im*Nv,jm,Ne2D,NeZ)
  contains
    procedure :: alloc => vi_lu_uv_alloc
    procedure :: release => vi_lu_uv_release
  end type vi_lu_uv

  !> Stored penalty coefficient alpha of the vertical numerical flux (depends only on q^n)
  type, extends(vi_reuse_state), public :: vi_alph_store
    real(RP), allocatable :: alph(:,:)  !< Penalty coefficient alpha (NfpTot,Ne); computed in each call unless reusable
  contains
    procedure :: reusable => vi_alph_store_reusable
    procedure :: set_valid => vi_alph_store_set_valid
    procedure :: alloc => vi_alph_store_alloc
    procedure :: release => vi_alph_store_release
  end type vi_alph_store

  !> Quantities stored within a time step for one local mesh
  type, public :: vi_step_store_lc
    type(vi_lu_var3) :: var3
    type(vi_lu_uv) :: uv
    type(vi_alph_store) :: alph
  end type vi_step_store_lc

  !> Time-independent geometric quantities for the vertical implicit solver of one local mesh.
  !! Setup (called in Init) allocates the arrays and computes vmapM and vmapP; GsqrtV, whose
  !! definition depends on the model (regional or global), is set by the caller at the first
  !! use (after the metrics of the mesh are set), which then sets initialized.
  type, public :: vi_geom_lc
    logical :: initialized = .false.
    integer, allocatable :: vmapM(:,:)    !< Vertical-only vmap (GetVmapZ3D) (NfpTot,Ne)
    integer, allocatable :: vmapP(:,:)    !< Vertical-only vmap (GetVmapZ3D) (NfpTot,Ne)
    real(RP), allocatable :: GsqrtV(:,:)  !< Vertical metric factor          (Np,Ne)
  contains
    procedure :: Setup => vi_geom_setup
    procedure :: Release => vi_geom_release
  end type vi_geom_lc

  !> Store of the quantities reused by the vertical implicit solver for all local meshes
  type, public :: AtmDynDGM_HEVI_vi_store
    type(vi_step_store_lc), allocatable :: step_store_list(:) 
    type(vi_geom_lc), allocatable :: geom_list(:)
  contains
    procedure :: Init => AtmDynDGM_HEVI_vi_store_Init
    procedure :: Final => AtmDynDGM_HEVI_vi_store_Final
    procedure :: Get_store_lc => AtmDynDGM_HEVI_vi_get_store_lc
    procedure :: Get_geom_lc => AtmDynDGM_HEVI_vi_get_geom_lc
    procedure :: Release => AtmDynDGM_HEVI_vi_store_release
  end type AtmDynDGM_HEVI_vi_store

  !-----------------------------------------------------------------------------
  !
  !++ Private variables
  !

contains
  subroutine AtmDynDGM_HEVI_vi_store_Init( this, mesh )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_is_supported => atm_dyn_dgm_hevi_common_linalgebra_is_supported,   &
      linkernel_get_param => atm_dyn_dgm_hevi_common_linalgebra_get_param,         &
      linkernel_use_block_var3 => atm_dyn_dgm_hevi_common_linalgebra_use_block_var3, &
      linkernel_use_block_uv => atm_dyn_dgm_hevi_common_linalgebra_use_block_uv
    implicit none
    class(AtmDynDGM_HEVI_vi_store), intent(inout) :: this
    class(MeshBase3D), intent(in) :: mesh

    !> Reuse the LU factors of the vertical implicit system within a time step.
    !! The matrix depends only on the linearization point q^n (fixed within a step) and on
    !! the implicit factor (the diagonal coefficient of the implicit RK part times dt). The
    !! factors computed at the first implicit solve of a step are kept, and the later solves
    !! of the step with the same implicit factor only do the substitutions.
    !! The factors are allocated in the first implicit solve of each step and deallocated
    !! at the end of the step (Release).
    !! Note: with terrain (GI3 /= 0), the matrix also depends on the horizontal momentum
    !! updated by the uv solve of each stage, so that the reuse approximates the matrix.
    !! The LU factors of the uv system are also reused in the same manner; the uv matrix
    !! depends only on q^n, GsqrtV and the implicit factor, so that its reuse is exact.
    !! The penalty coefficient alpha of the vertical numerical flux, which depends only on q^n,
    !! is also computed only once per step (atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv).
    !! Used only with the fused solver (atm_dyn_dgm_hevi_common_linalgebra_use_block_var3)
    !! and the specialized uv kernel (atm_dyn_dgm_hevi_common_linalgebra_use_block_uv).
    logical :: VI_reuse_lu_flag = .true.

    namelist / PARAM_ATMOS_DYN_HEVI_VI_SOLVER / &
      VI_reuse_lu_flag

    integer :: ierr
    integer :: n
    integer :: im, jm
    logical :: reuse_var3, reuse_uv
    !---------------------------------------------------------

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_HEVI_VI_SOLVER,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("AtmDynDGM_HEVI_vi_store_Init",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
      LOG_ERROR("AtmDynDGM_HEVI_vi_store_Init",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN_HEVI_VI_SOLVER. Check!'
      call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_DYN_HEVI_VI_SOLVER)

    ! The LU factors are kept only by the kernels supporting it. The kernel parameters are
    ! looked up only if the reuse is requested and the element is supported by the kernels
    ! (this store is also used by the HEVI solvers without the kernels, e.g., ETOT).
    reuse_var3 = .false.
    reuse_uv   = .false.
    if ( VI_reuse_lu_flag ) then
      if ( linkernel_is_supported( mesh%refElem3D%Nnode_h1D ) ) then
        call linkernel_get_param( im, jm, mesh%refElem3D%Nnode_h1D )
        reuse_var3 = linkernel_use_block_var3( mesh%refElem3D%Nnode_v, im )
        reuse_uv   = linkernel_use_block_uv( mesh%refElem3D%Nnode_v, im )
      end if
      if ( .not. reuse_var3 ) then
        LOG_WARN("AtmDynDGM_HEVI_vi_store_Init",*) 'LU factors of var3: not reused (unsupported kernel)'
      end if
      if ( .not. reuse_uv ) then
        LOG_WARN("AtmDynDGM_HEVI_vi_store_Init",*) 'LU factors of uv: not reused (unsupported kernel)'
      end if
    end if

    allocate( this%step_store_list(mesh%LOCAL_MESH_NUM) )
    do n=1, mesh%LOCAL_MESH_NUM
      this%step_store_list(n)%var3%reuse_enabled = reuse_var3
      this%step_store_list(n)%uv%reuse_enabled   = reuse_uv
      this%step_store_list(n)%alph%reuse_enabled = VI_reuse_lu_flag
      call this%step_store_list(n)%alph%alloc( mesh%lcmesh_list(n), mesh%refElem3D )
    end do

    allocate( this%geom_list(mesh%LOCAL_MESH_NUM) )
    do n=1, mesh%LOCAL_MESH_NUM
      call this%geom_list(n)%Setup( mesh%lcmesh_list(n), mesh%refElem3D )    
    end do
    return
  end subroutine AtmDynDGM_HEVI_vi_store_Init

  subroutine AtmDynDGM_HEVI_vi_store_Final( this )
    implicit none
    class(AtmDynDGM_HEVI_vi_store), intent(inout) :: this

    integer :: n
    !---------------------------------------------------------
    if ( allocated(this%step_store_list) ) deallocate( this%step_store_list )
    if ( allocated(this%geom_list) ) then
      do n=1, size(this%geom_list)
        call this%geom_list(n)%Release()
      end do
      deallocate( this%geom_list )
    end if
    return
  end subroutine AtmDynDGM_HEVI_vi_store_Final

  !> release
  subroutine AtmDynDGM_HEVI_vi_store_release( this )
    implicit none
    class(AtmDynDGM_HEVI_vi_store), intent(inout) :: this

    integer :: n
    !---------------------------------------------------------
    if ( .not. allocated(this%step_store_list) ) return
    do n=1, size(this%step_store_list)
      call this%step_store_list(n)%var3%release()
      call this%step_store_list(n)%uv%release()
      call this%step_store_list(n)%alph%release()
    end do
    return
  end subroutine AtmDynDGM_HEVI_vi_store_release

  !> The store of the local mesh lcdomID
  function  AtmDynDGM_HEVI_vi_get_store_lc( this, lcdomID ) result(store)
    implicit none
    integer, intent(in) :: lcdomID
    class(AtmDynDGM_HEVI_vi_store), intent(in), target :: this
    type(vi_step_store_lc), pointer :: store
    !---------------------------------------------------------
    store => this%step_store_list(lcdomID)
    return
  end function AtmDynDGM_HEVI_vi_get_store_lc

  !> The time-independent geometric quantities of the local mesh lcdomID
  function AtmDynDGM_HEVI_vi_get_geom_lc( this, lcdomID ) result(geom)
    implicit none
    class(AtmDynDGM_HEVI_vi_store), intent(in), target :: this
    integer, intent(in) :: lcdomID
    type(vi_geom_lc), pointer :: geom
    !---------------------------------------------------------
    geom => this%geom_list(lcdomID)
    return
  end function AtmDynDGM_HEVI_vi_get_geom_lc


  !-- type-bound procedures -------------------

  !> Whether the stored LU factors can be used for the system with impl_fac
  !! (the matrix depends only on q^n, fixed within a step, and on impl_fac).
  !! The factors are valid only if they are kept by the solver in this step
  !! (reuse_enabled and the kernel supporting the reuse).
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

  !> Whether the stored alpha can be used (alpha depends only on q^n, fixed within a step)
  logical function vi_alph_store_reusable( this )
    implicit none
    class(vi_alph_store), intent(in) :: this
    !---------------------------------------------------------
    vi_alph_store_reusable = this%valid
    return
  end function vi_alph_store_reusable

  subroutine vi_alph_store_set_valid( this )
    implicit none
    class(vi_alph_store), intent(inout) :: this
    !---------------------------------------------------------
    this%valid = .true.
    return
  end subroutine vi_alph_store_set_valid

  subroutine vi_alph_store_alloc( this, lmesh, elem )
    implicit none
    class(vi_alph_store), intent(inout) :: this
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    !---------------------------------------------------------
    if ( allocated(this%alph) ) return
    allocate( this%alph(elem%NfpTot,lmesh%Ne) )
    return
  end subroutine vi_alph_store_alloc

  !> Invalidate the stored alpha at the end of a step (the array is kept, since it is used in every call)
  subroutine vi_alph_store_release( this )
    implicit none
    class(vi_alph_store), intent(inout) :: this
    !---------------------------------------------------------
    this%valid = .false.
    return
  end subroutine vi_alph_store_release

  subroutine vi_geom_setup( this, lmesh, elem )
    implicit none
    class(vi_geom_lc), intent(inout) :: this
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    !---------------------------------------------------------

    allocate( this%vmapM(elem%NfpTot,lmesh%Ne), this%vmapP(elem%NfpTot,lmesh%Ne) )
    allocate( this%GsqrtV(elem%Np,lmesh%Ne) )
    
    call lmesh%GetVmapZ3D( this%vmapM, this%vmapP ) ! (out)
    return
  end subroutine vi_geom_setup

  subroutine vi_geom_release( this )
    implicit none
    class(vi_geom_lc), intent(inout) :: this
    !---------------------------------------------------------
    this%initialized = .false.
    if ( allocated(this%vmapM) ) deallocate( this%vmapM, this%vmapP, this%GsqrtV )
    return
  end subroutine vi_geom_release

end module scale_atm_dyn_dgm_hevi_vi_store
