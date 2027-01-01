!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics common
!!
!! @par Description
!!      Explicit numerical diffusion for Atmospheric dynamical process. 
!!      For the discretization, the local DGM (e.g., Cockburn and Shu, 1998) is used. 
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_nonhydro3d_numdiff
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
  use scale_element_hexahedral, only: HexahedralElement
  use scale_localmesh_2d, only: LocalMesh2D  
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base, only: MeshBase
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmeshfield_base, only: LocalMeshField3D
  use scale_meshfield_base, only: MeshField3D

  use scale_model_var_manager, only: &
    ModelVarManager, VariableInfo
  use scale_model_mesh_manager, only: ModelMesh3D
    
  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    PRGVAR_NUM, &
    DENS_VID => PRGVAR_DDENS_ID, THERM_VID => PRGVAR_THERM_ID,&
    MOMX_VID => PRGVAR_MOMX_ID, MOMY_VID => PRGVAR_MOMY_ID,   &
    MOMZ_VID => PRGVAR_MOMZ_ID, DENSHYD_VID => AUXVAR_DENSHYDRO_ID, &
    THERMHYD_VID => AUXVAR_THERMHYDRO_ID
  
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !

  !> A quantity diffused by numdiff
  type :: NumdiffTarget
    integer :: kind        !< ND_TGT_PROG, ND_TGT_PT, or ND_TGT_QTRC
    integer :: varid       !< Variable ID in PROG_VARS (ND_TGT_PROG) or tracer index (ND_TGT_QTRC)
    integer :: bc_varid    !< Variable ID used for the boundary conditions
    logical :: divide_dens !< Whether var/DENS is diffused
    logical :: wall_copy   !< Whether the values at the walls are copied from the inner side (scalars with the zero normal gradient)
    logical :: mul_dens    !< Whether the flux is multiplied by DENS in the final tendency
  end type NumdiffTarget

  !> Information on the boundary face points for the boundary conditions of a local mesh.
  !! It depends only on the types of the boundary conditions, and is set up once at the first call of Apply.
  type :: NumdiffBndInfo
    logical, allocatable :: is_bound_even(:,:) !< (NfpTot,Ne): is_bound given by ApplyBC_numdiff_even_lc
    logical, allocatable :: is_bound_odd(:,:)  !< (NfpTot,Ne): is_bound given by ApplyBC_numdiff_odd_lc
    integer, allocatable :: fp_list(:)         !< Face points where is_bound_even or is_bound_odd is true;
                                               !! the boundary conditions change the values only at these points
  end type NumdiffBndInfo

  integer, parameter :: ND_TGT_PROG = 1
  integer, parameter :: ND_TGT_PT   = 2
  integer, parameter :: ND_TGT_QTRC = 3

  type, public :: AtmDyn_Nonhydro3D_Numdiff
    integer ::  ND_LAPLACIAN_NUM
    real(RP) :: ND_COEF_h
    real(RP) :: ND_COEF_v
    real(RP) :: dtsec
    integer :: ND_NSUBSTEP                  !< Number of substeps (forward Euler) in a dynamical time step
    logical :: ND_DIFFUSE_DENS              !< Flag whether the density (DDENS) is diffused
    logical :: ND_DIFFUSE_QTRC              !< Flag whether the advected tracers are diffused (as specific quantities)
    logical :: ND_THERM_PT                  !< Flag whether the potential temperature (PT - PT_hyd) is diffused instead of DRHOT/DENS
    integer :: ND_BATCH_SIZE                !< Number of quantities processed together (their halo data are exchanged at once)
    logical :: calc_v                       !< Whether the vertical diffusion is calculated (ND_COEF_v /= 0)
    class(ModelMesh3D), pointer :: model_mesh3D => null() !< Used to create the communicators in setup_targets
    logical :: is_setup_targets = .false.   !< Whether setup_targets has been called
    logical :: is_setup_bndinfo = .false.   !< Whether setup_bndinfo has been called
    type(NumdiffBndInfo), allocatable :: bnd(:) !< (LOCAL_MESH_NUM): Information on the boundary face points

    integer :: nvar                                    !< Number of diffused quantities
    type(NumdiffTarget), allocatable :: tgt(:)         !< Diffused quantities (in the order of the update)
    integer, allocatable :: flx_id(:,:)                !< (3,ND_BATCH_SIZE): keyID of the x, y, z fluxes in NUMDIFF_FLUX_manager
    integer, allocatable :: lap_id(:,:)                !< (2,ND_BATCH_SIZE): keyID of the h, v Laplacians in NUMDIFF_TEND_manager

    type(MeshField3D), allocatable :: NUMDIFF_FLUX_VARS3D(:)
    type(ModelVarManager) :: NUMDIFF_FLUX_manager
    integer :: NUMDIFF_FLUX_commid

    type(MeshField3D), allocatable :: NUMDIFF_TEND_VARS3D(:)
    type(ModelVarManager) :: NUMDIFF_TEND_manager
    integer :: NUMDIFF_TEND_commid

    type(MeshField3D), allocatable :: NUMDIFF_WORK_VARS3D(:) !< Work fields for the diffused scalars (PT - PT_hyd, QTRC)
    type(ModelVarManager) :: NUMDIFF_WORK_manager
    integer :: NUMDIFF_WORK_commid

  contains
    procedure :: Init => atm_dyn_dgm_nonhydro3d_numdiff_Init
    procedure :: Final => atm_dyn_dgm_nonhydro3d_numdiff_Final
    procedure :: Apply => atm_dyn_dgm_nonhydro3d_numdiff_Apply
  end type AtmDyn_Nonhydro3D_Numdiff

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public, parameter :: NUMDIFF_FLUX_NUM   = 3
  integer, public, parameter :: NUMDIFFFLX_X_ID    = 1
  integer, public, parameter :: NUMDIFFFLX_Y_ID    = 2
  integer, public, parameter :: NUMDIFFFLX_Z_ID    = 3

  type(VariableInfo), public :: ATMOS_DYN_NUMDIFF_FLUX_VINFO(NUMDIFF_FLUX_NUM)
  DATA ATMOS_DYN_NUMDIFF_FLUX_VINFO / &
    VariableInfo( NUMDIFFFLX_X_ID, 'DIFFFLX_X', 'flux in x-direction',  &
                  '?.m/s',  3, 'XYZ',  ''                                           ),   &
    VariableInfo( NUMDIFFFLX_Y_ID, 'DIFFFLX_Y', 'flux in y-direction',  &
                  '?.m/s',  3, 'XYZ',  ''                                           ),   &
    VariableInfo( NUMDIFFFLX_Z_ID, 'DIFFFLX_Z', 'flux in z-direction',  &
                  '?.m/s',  3, 'XYZ',  ''                                           )    /

  !-
  integer, public, parameter :: NUMDIFF_TEND_NUM   = 2
  integer, public, parameter :: NUMDIFF_LAPLAH_ID  = 1
  integer, public, parameter :: NUMDIFF_LAPLAV_ID  = 2

  type(VariableInfo), public :: ATMOS_DYN_NUMDIFF_TEND_VINFO(NUMDIFF_TEND_NUM)
  DATA ATMOS_DYN_NUMDIFF_TEND_VINFO / &
    VariableInfo( NUMDIFF_LAPLAH_ID, 'NUMDIFF_LAPLAH', 'tendency due to nundiff',  &
                  '?/s',  3, 'XYZ',  ''                                                   ), &
    VariableInfo( NUMDIFF_LAPLAV_ID, 'NUMDIFF_LAPLAV', 'tendency due to nundiff',  &
                  '?/s',  3, 'XYZ',  ''                                                   )  /

  !-
  integer, public, parameter :: NUMDIFF_WORK_NUM   = 1
  integer, public, parameter :: NUMDIFF_WORK_ID    = 1

  type(VariableInfo), public :: ATMOS_DYN_NUMDIFF_WORK_VINFO(NUMDIFF_WORK_NUM)
  DATA ATMOS_DYN_NUMDIFF_WORK_VINFO / &
    VariableInfo( NUMDIFF_WORK_ID, 'NUMDIFF_WORK', 'quantity diffused by numdiff',  &
                  '?',  3, 'XYZ',  ''                                                     )  /

  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  type :: MeshField3DPtr
    class(MeshField3D), pointer :: ptr
  end type MeshField3DPtr

  private :: setup_targets
  private :: setup_bndinfo
  private :: regist_fields
  private :: apply_numfilter_batch
  private :: numdiff_cal_final_tend
  private :: set_wall_val_even
  private :: numdiff_tend
  private :: numdiff_cal_laplacian
  private :: numdiff_cal_flx

  private :: cal_del_flux_lap
  private :: cal_del_flux_lap_with_coef
  private :: cal_del_gradDiffVar

contains
!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_numdiff_Init( this, model_mesh3D, dtsec )
    use scale_prc, only: PRC_abort
    implicit none
    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout) :: this
    class(ModelMesh3D), intent(inout), target :: model_mesh3D
    real(RP), intent(in) :: dtsec

    !--------------------------------------------

    integer ::  ND_LAPLACIAN_NUM = 1       !< Order of the diffusion operator: (-1)^(N+1) nu nabla^(2N); 1: Laplacian, 2: biharmonic
    real(RP) :: ND_COEF_h        = 0.0_RP  !< Horizontal diffusion coefficient [m^(2N)/s]
    real(RP) :: ND_COEF_v        = 0.0_RP  !< Vertical diffusion coefficient [m^(2N)/s]
    logical  :: ND_DIFFUSE_DENS  = .true.  !< Flag whether the density (DDENS) is diffused
    logical  :: ND_DIFFUSE_QTRC  = .false. !< Flag whether the advected tracers are diffused: rho q is changed by div(rho nu grad(...q)) with the specific quantity q
    character(len=H_SHORT) :: ND_THERM_TYPE = 'DRHOT' !< Quantity diffused for the thermodynamic variable: 'DRHOT' (DRHOT/DENS), 'PT' (PT - PT_hyd; only for the RHOT equation)
    integer  :: ND_NSUBSTEP      = 1       !< Number of substeps in a dynamical time step. The forward Euler step is stable for dt/ND_NSUBSTEP < 2/lambda_max
    integer  :: ND_BATCH_SIZE    = -1      !< Number of quantities whose halo data are exchanged at once (<= 0: all).
                                           !! The work memory is about (3 or 5) x ND_BATCH_SIZE 3D fields (3 if ND_COEF_v = 0).

    namelist /PARAM_ATMOS_DYN_NUMDIFF/ &
      ND_LAPLACIAN_NUM,                &
      ND_COEF_h, ND_COEF_v,            &
      ND_DIFFUSE_DENS,                 &
      ND_DIFFUSE_QTRC,                 &
      ND_THERM_TYPE,                   &
      ND_NSUBSTEP,                     &
      ND_BATCH_SIZE

    integer :: ierr

    !---------------------------------------------------------------

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_NUMDIFF,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("ATMOS_DYN_setup_numdiff",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
      LOG_ERROR("ATMOS_DYN_setup_numdiff",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN_NUMDIFF. Check!'
      call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_DYN_NUMDIFF)

    this%ND_LAPLACIAN_NUM = ND_LAPLACIAN_NUM
    this%ND_COEF_H = ND_COEF_h
    this%ND_COEF_v = ND_COEF_v
    this%ND_DIFFUSE_DENS = ND_DIFFUSE_DENS
    this%ND_DIFFUSE_QTRC = ND_DIFFUSE_QTRC
    this%calc_v = ( ND_COEF_v /= 0.0_RP )

    select case( trim(ND_THERM_TYPE) )
    case( 'DRHOT' )
      this%ND_THERM_PT = .false.
    case( 'PT' )
      this%ND_THERM_PT = .true.
    case default
      LOG_ERROR("ATMOS_DYN_setup_numdiff",*) 'Not appropriate ND_THERM_TYPE: '//trim(ND_THERM_TYPE)//'. Check!'
      call PRC_abort
    end select

    if ( ND_NSUBSTEP < 1 ) then
      LOG_ERROR("ATMOS_DYN_setup_numdiff",*) 'ND_NSUBSTEP must be >= 1. Check!'
      call PRC_abort
    end if
    this%ND_NSUBSTEP = ND_NSUBSTEP
    this%dtsec = dtsec / real(ND_NSUBSTEP, kind=RP)


    ! The list of the diffused quantities and the work fields are set up at the first call of Apply,
    ! because some tracers (e.g., those of the user module) are registered after this subroutine.
    this%ND_BATCH_SIZE = ND_BATCH_SIZE
    this%model_mesh3D => model_mesh3D
    this%is_setup_targets = .false.

    return
  end subroutine atm_dyn_dgm_nonhydro3d_numdiff_Init

!> Set up the list of the diffused quantities and the work fields (called at the first Apply)
!OCL SERIAL
  subroutine setup_targets( this )
    use scale_tracer, only: QA, TRACER_ADVC, TRACER_NAME
    implicit none
    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout) :: this

    class(MeshBase3D), pointer :: mesh3D
    integer :: iv, iq, j, ib
    integer :: nflx, nlap, nflx_comm, nlap_comm, nwork, nw
    type(NumdiffTarget) :: tgt_tmp(PRGVAR_NUM+max(QA,0))
    !-----------------------------------------

    !- List of the diffused quantities in the order of the update.
    !  Their tendencies are independent of each other except for DDENS, which is updated last
    !  (the tracers are updated with DENS before the diffusion of DDENS).
    iv = 0
    if ( this%ND_THERM_PT ) then
      iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_PT, THERM_VID, THERM_VID, .false., .true., .true. )
    else
      iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_PROG, THERM_VID, THERM_VID, .true., .false., .true. )
    end if
    iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_PROG, MOMZ_VID, MOMZ_VID, .true., .false., .true. )
    iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_PROG, MOMX_VID, MOMX_VID, .true., .false., .true. )
    iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_PROG, MOMY_VID, MOMY_VID, .true., .false., .true. )
    if ( this%ND_DIFFUSE_QTRC ) then
      do iq = 1, QA
        if ( .not. TRACER_ADVC(iq) ) cycle
        ! THERM_VID: the boundary conditions for a scalar with the zero normal gradient (adiabatic walls)
        iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_QTRC, iq, THERM_VID, .false., .true., .true. )
      end do
    end if
    if ( this%ND_DIFFUSE_DENS ) then
      iv = iv + 1; tgt_tmp(iv) = NumdiffTarget( ND_TGT_PROG, DENS_VID, DENS_VID, .false., .false., .false. )
    end if
    this%nvar = iv
    allocate( this%tgt(this%nvar) )
    this%tgt(:) = tgt_tmp(1:this%nvar)

    if ( this%ND_BATCH_SIZE <= 0 .or. this%ND_BATCH_SIZE > this%nvar ) then
      this%ND_BATCH_SIZE = this%nvar
    else
      ! keep the specified value
    end if

    ! Maximum number of scalars (work fields) in a batch
    nwork = 0
    do ib = 1, (this%nvar - 1) / this%ND_BATCH_SIZE + 1
      nw = 0
      do iv = (ib-1)*this%ND_BATCH_SIZE + 1, min(ib*this%ND_BATCH_SIZE, this%nvar)
        if ( this%tgt(iv)%kind /= ND_TGT_PROG ) nw = nw + 1
      end do
      nwork = max(nwork, nw)
    end do
    nwork = max(nwork, 1)

    !------------
    mesh3D => this%model_mesh3D%ptr_mesh

    ! Fields of the vertical components are not allocated for ND_COEF_v = 0:
    ! a field filled with zero (not communicated) is used instead.
    if ( this%calc_v ) then
      nflx = 3; nlap = 2
    else
      nflx = 2; nlap = 1
    end if
    nflx_comm = nflx * this%ND_BATCH_SIZE
    nlap_comm = nlap * this%ND_BATCH_SIZE

    allocate( this%flx_id(3,this%ND_BATCH_SIZE), this%lap_id(2,this%ND_BATCH_SIZE) )
    do j = 1, this%ND_BATCH_SIZE
      this%flx_id(1,j) = (j-1)*nflx + 1
      this%flx_id(2,j) = (j-1)*nflx + 2
      this%lap_id(1,j) = (j-1)*nlap + 1
      if ( this%calc_v ) then
        this%flx_id(3,j) = (j-1)*nflx + 3
        this%lap_id(2,j) = (j-1)*nlap + 2
      else
        this%flx_id(3,j) = nflx_comm + 1
        this%lap_id(2,j) = nlap_comm + 1
      end if
    end do

    call regist_fields( this%NUMDIFF_FLUX_manager, this%NUMDIFF_FLUX_VARS3D, this%NUMDIFF_FLUX_commid, &
      'NUMDIFF_FLX', nflx_comm, .not. this%calc_v, this%model_mesh3D, mesh3D )
    call regist_fields( this%NUMDIFF_TEND_manager, this%NUMDIFF_TEND_VARS3D, this%NUMDIFF_TEND_commid, &
      'NUMDIFF_LAP', nlap_comm, .not. this%calc_v, this%model_mesh3D, mesh3D )
    call regist_fields( this%NUMDIFF_WORK_manager, this%NUMDIFF_WORK_VARS3D, this%NUMDIFF_WORK_commid, &
      'NUMDIFF_WORK', nwork, .false., this%model_mesh3D, mesh3D )

    LOG_INFO("ATMOS_DYN_setup_numdiff",*) 'Number of diffused quantities: ', this%nvar
    do iv = 1, this%nvar
      select case( this%tgt(iv)%kind )
      case( ND_TGT_PROG )
        LOG_INFO_CONT('(A,I3,A,I3)') '  ', iv, ': prognostic variable (ID) ', this%tgt(iv)%varid
      case( ND_TGT_PT )
        LOG_INFO_CONT('(A,I3,A)') '  ', iv, ': PT - PT_hyd'
      case( ND_TGT_QTRC )
        LOG_INFO_CONT('(A,I3,A,A)') '  ', iv, ': tracer ', trim(TRACER_NAME(this%tgt(iv)%varid))
      end select
    end do
    LOG_INFO("ATMOS_DYN_setup_numdiff",*) 'Batch size (quantities exchanged at once): ', this%ND_BATCH_SIZE
    LOG_INFO("ATMOS_DYN_setup_numdiff",*) 'Number of 3D work fields (flux, Laplacian, scalar): ', &
      size(this%NUMDIFF_FLUX_VARS3D), size(this%NUMDIFF_TEND_VARS3D), size(this%NUMDIFF_WORK_VARS3D)

    this%is_setup_targets = .true.

    return
  end subroutine setup_targets


!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_numdiff_Final( this )
    implicit none

    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout) :: this
    !--------------------------------------------

    if ( this%is_setup_targets ) then
      call this%NUMDIFF_FLUX_manager%Final()
      deallocate( this%NUMDIFF_FLUX_VARS3D )

      call this%NUMDIFF_TEND_manager%Final()
      deallocate( this%NUMDIFF_TEND_VARS3D )

      call this%NUMDIFF_WORK_manager%Final()
      deallocate( this%NUMDIFF_WORK_VARS3D )

      deallocate( this%tgt, this%flx_id, this%lap_id )
      this%is_setup_targets = .false.
    end if
    if ( this%is_setup_bndinfo ) then
      deallocate( this%bnd )
      this%is_setup_bndinfo = .false.
    end if
    nullify( this%model_mesh3D )

    return
  end subroutine atm_dyn_dgm_nonhydro3d_numdiff_Final

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_numdiff_Apply( this, &
    PROG_VARS, AUX_VARS, boundary_cond, &
    elemop, mesh,             &
    TRC_VARS, is_therm_rhot             )

    implicit none

    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout) :: this
    class(ModelVarManager), intent(inout) :: PROG_VARS
    class(ModelVarManager), intent(inout) :: AUX_VARS
    class(AtmDynBnd), intent(in) :: boundary_cond
    class(ElementOperationBase3D), intent(in) :: elemop !< Element operations (tensor-product kernels)
    class(MeshBase3D), intent(in), target :: mesh
    class(ModelVarManager), intent(inout), optional :: TRC_VARS !< Tracers (specific quantities); needed for ND_DIFFUSE_QTRC
    logical, intent(in), optional :: is_therm_rhot              !< Whether the thermodynamic variable is DRHOT; needed for ND_THERM_TYPE='PT'

    class(MeshField3D), pointer :: DDENS, DENS_hyd
    integer :: isub
    integer :: ib, iv_s, iv_e
    !--------------------------------------------

    if ( .not. this%is_setup_targets ) call setup_targets( this )
    if ( .not. this%is_setup_bndinfo ) call setup_bndinfo( this, boundary_cond, mesh )

    if ( this%ND_THERM_PT ) then
      if ( .not. present(is_therm_rhot) ) then
        LOG_ERROR("atm_dyn_dgm_nonhydro3d_numdiff_Apply",*) 'ND_THERM_TYPE = PT requires is_therm_rhot. Check!'
        call PRC_abort
      end if
      if ( .not. is_therm_rhot ) then
        LOG_ERROR("atm_dyn_dgm_nonhydro3d_numdiff_Apply",*) 'ND_THERM_TYPE = PT is available only for the RHOT equation. Check!'
        call PRC_abort
      end if
    end if
    if ( any( this%tgt(:)%kind == ND_TGT_QTRC ) .and. ( .not. present(TRC_VARS) ) ) then
      LOG_ERROR("atm_dyn_dgm_nonhydro3d_numdiff_Apply",*) 'ND_DIFFUSE_QTRC requires TRC_VARS. Check!'
      call PRC_abort
    end if

    call PROG_VARS%Get3D(DENS_VID, DDENS)
    call AUX_VARS%Get3D(DENSHYD_VID, DENS_hyd)

    do isub = 1, this%ND_NSUBSTEP

      call PROF_rapstart('ND_comm', 3)
      call PROG_VARS%MeshFieldComm_Exchange()
      call PROF_rapend('ND_comm', 3)

      do ib = 1, (this%nvar - 1) / this%ND_BATCH_SIZE + 1
        iv_s = (ib-1)*this%ND_BATCH_SIZE + 1
        iv_e = min(ib*this%ND_BATCH_SIZE, this%nvar)
        call apply_numfilter_batch( this, iv_s, iv_e, PROG_VARS, AUX_VARS, boundary_cond, &
          DDENS, DENS_hyd, elemop, mesh, TRC_VARS )
      end do

    end do ! isub

    return
  end subroutine atm_dyn_dgm_nonhydro3d_numdiff_Apply

  !- private ------------------------------

!> Set up the information on the boundary face points (is_bound and the list of the points)
!!
!! is_bound given by ApplyBC_numdiff_even_lc / ApplyBC_numdiff_odd_lc depends only on the types of
!! the boundary conditions (not on the variable or its values), so it is obtained here once
!! by applying them to dummy fields at all the face points. The boundary conditions change the values
!! only at the points where is_bound is true, so later they are applied only at these points.
!OCL SERIAL
  subroutine setup_bndinfo( this, boundary_cond, mesh )
    implicit none
    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout) :: this
    class(AtmDynBnd), intent(in) :: boundary_cond
    class(MeshBase3D), intent(in), target :: mesh

    class(LocalMesh3D), pointer :: lcmesh
    class(ElementBase3D), pointer :: elem
    real(RP), allocatable :: dummy(:,:)
    integer, allocatable :: all_list(:)
    logical, allocatable :: is_bnd(:)
    integer :: n, i, nfp, nb
    !-----------------------------------------

    allocate( this%bnd(mesh%LOCAL_MESH_NUM) )

    do n = 1, mesh%LOCAL_MESH_NUM
      lcmesh => mesh%lcmesh_list(n)
      elem => lcmesh%refElem3D
      nfp = elem%NfpTot * lcmesh%Ne

      allocate( all_list(nfp), is_bnd(nfp) )
      allocate( dummy(elem%Np*lcmesh%NeA,3) )
      do i = 1, nfp
        all_list(i) = i
      end do
      dummy(:,:) = 0.0_RP

      allocate( this%bnd(n)%is_bound_even(elem%NfpTot,lcmesh%Ne) )
      allocate( this%bnd(n)%is_bound_odd (elem%NfpTot,lcmesh%Ne) )
      this%bnd(n)%is_bound_even(:,:) = .false.
      this%bnd(n)%is_bound_odd (:,:) = .false.

      call boundary_cond%ApplyBC_numdiff_even_lc( dummy(:,1), this%bnd(n)%is_bound_even, THERM_VID, n, &
        lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3),                    &
        lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, elem, all_list                              )
      call boundary_cond%ApplyBC_numdiff_odd_lc( dummy(:,1), dummy(:,2), dummy(:,3),                   &
        this%bnd(n)%is_bound_odd, THERM_VID, n,                                                       &
        lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3),                    &
        lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, elem, all_list                              )

      is_bnd(:) = reshape( this%bnd(n)%is_bound_even(:,:) .or. this%bnd(n)%is_bound_odd(:,:), (/ nfp /) )
      nb = count( is_bnd(:) )
      allocate( this%bnd(n)%fp_list(nb) )
      this%bnd(n)%fp_list(:) = pack( all_list(:), is_bnd(:) )

      LOG_INFO("ATMOS_DYN_numdiff_setup_bndinfo",*) 'Number of boundary face points (domain ', n, '): ', nb

      deallocate( all_list, is_bnd, dummy )
    end do

    this%is_setup_bndinfo = .true.

    return
  end subroutine setup_bndinfo

!> Allocate work fields and create a communicator for the first ncomm fields.
!! With add_zero, a field filled with zero is added at the end (not communicated).
!OCL SERIAL
  subroutine regist_fields( manager, fields, commid, basename, ncomm, add_zero, model_mesh3D, mesh3D )
    implicit none
    class(ModelVarManager), intent(inout) :: manager
    type(MeshField3D), allocatable, intent(inout) :: fields(:)
    integer, intent(out) :: commid
    character(*), intent(in) :: basename
    integer, intent(in) :: ncomm
    logical, intent(in) :: add_zero
    class(ModelMesh3D), intent(inout), target :: model_mesh3D
    class(MeshBase3D), intent(in), pointer :: mesh3D

    integer :: v, nfield
    character(len=H_SHORT) :: vname
    !-----------------------------------------

    nfield = ncomm
    if ( add_zero ) nfield = ncomm + 1

    call manager%Init()
    allocate( fields(nfield) )
    do v = 1, nfield
      if ( v <= ncomm ) then
        write(vname,'(A,"_",I3.3)') trim(basename), v
      else
        vname = trim(basename)//'_ZERO'
      end if
      call manager%Regist( &
        VariableInfo( v, vname, 'work field for numdiff', '?', 3, 'XYZ', '' ), mesh3D, & ! (in)
        fields(v),                                                                   & ! (inout)
        .false., fill_zero=.true.                                                    ) ! (in)
    end do

    call model_mesh3D%Create_communicator( &
      ncomm, 0, 0,          & ! (in)
      manager,              & ! (inout)
      fields(:),            & ! (in)
      commid,               & ! (out)
      1, ncomm              ) ! (in)

    return
  end subroutine regist_fields

!> Apply the numerical diffusion to the quantities iv_s:iv_e of the list together.
!! The halo data of these quantities are exchanged at once in each stage:
!!  grad( nabla^(2(N-1)) q ) is calculated with the stages q -> grad -> Laplacian -> grad -> ...,
!!  where q = var/DENS (divide_dens), var, PT - PT_hyd, or QTRC. The horizontal and vertical parts are separated:
!!  nabla_h^(2(N-1)) q for the horizontal components and d^(2(N-1))q/dz^(2(N-1)) for the vertical component.
!!  With wall_copy, the values at the walls are copied from the inner side for q and the intermediate
!!  Laplacians (even quantities with zero normal gradient).
!! The tendencies are calculated and the variables are updated in the order of the list.
!OCL SERIAL
  subroutine apply_numfilter_batch( this, iv_s, iv_e, prgvars_list, auxvars_list, boundary_cond, &
    DDENS, DENS_hyd, elemop, mesh, trcvars_list )

    implicit none

    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout), target :: this
    integer, intent(in) :: iv_s, iv_e
    class(ModelVarManager), intent(inout) :: prgvars_list
    class(ModelVarManager), intent(inout) :: auxvars_list
    class(AtmDynBnd), intent(in) :: boundary_cond
    class(MeshField3D), intent(in) :: DDENS
    class(MeshField3D), intent(in) :: DENS_hyd
    class(ElementOperationBase3D), intent(in) :: elemop !< Element operations (tensor-product kernels)
    class(MeshBase3D), intent(in), target :: mesh
    class(ModelVarManager), intent(inout), optional :: trcvars_list

    type(MeshField3DPtr) :: q(iv_e-iv_s+1)    !< Diffused quantity (PROG variable or work field)
    type(MeshField3DPtr) :: upd(iv_e-iv_s+1)  !< Updated variable
    class(MeshField3D), pointer :: ND_flx_x, ND_flx_y, ND_flx_z
    class(MeshField3D), pointer :: ND_lapla_h, ND_lapla_v
    class(MeshField3D), pointer :: RHOT_hyd

    class(LocalMesh3D), pointer :: lcmesh
    integer :: iv, j, n, ke
    integer :: nw
    integer :: nd_itr
    real(RP), allocatable :: tmp_tend(:,:)
    type(NumdiffTarget) :: tg
    !-----------------------------------------

    !* Set the diffused quantities and prepare the work fields

    nw = 0
    do iv = iv_s, iv_e
      j = iv - iv_s + 1
      tg = this%tgt(iv)
      select case( tg%kind )
      case( ND_TGT_PROG )
        call prgvars_list%Get3D(tg%varid, q(j)%ptr)
        upd(j)%ptr => q(j)%ptr
      case( ND_TGT_PT )
        nw = nw + 1
        q(j)%ptr => this%NUMDIFF_WORK_VARS3D(nw)
        call prgvars_list%Get3D(THERM_VID, upd(j)%ptr)
        call auxvars_list%Get3D(THERMHYD_VID, RHOT_hyd)
        do n = 1, mesh%LOCAL_MESH_NUM
          lcmesh => mesh%lcmesh_list(n)
          call PROF_rapstart('ND_prep_update', 3)
          !$omp parallel do
          do ke=lcmesh%NeS, lcmesh%NeE
            q(j)%ptr%local(n)%val(:,ke) = ( RHOT_hyd%local(n)%val(:,ke) + upd(j)%ptr%local(n)%val(:,ke) ) &
                                        / ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) )      &
                                        - RHOT_hyd%local(n)%val(:,ke) / DENS_hyd%local(n)%val(:,ke)
          end do
          call PROF_rapend('ND_prep_update', 3)
        end do
      case( ND_TGT_QTRC )
        nw = nw + 1
        q(j)%ptr => this%NUMDIFF_WORK_VARS3D(nw)
        call trcvars_list%Get3D(tg%varid, upd(j)%ptr)
        do n = 1, mesh%LOCAL_MESH_NUM
          lcmesh => mesh%lcmesh_list(n)
          call PROF_rapstart('ND_prep_update', 3)
          !$omp parallel do
          do ke=lcmesh%NeS, lcmesh%NeE
            q(j)%ptr%local(n)%val(:,ke) = upd(j)%ptr%local(n)%val(:,ke)
          end do
          call PROF_rapend('ND_prep_update', 3)
        end do
      end select
    end do
    if ( nw > 0 ) then
      call PROF_rapstart('ND_comm', 3)
      call this%NUMDIFF_WORK_manager%MeshFieldComm_Exchange()
      call PROF_rapend('ND_comm', 3)
    end if

    !* grad(q)

    do iv = iv_s, iv_e
      j = iv - iv_s + 1
      tg = this%tgt(iv)
      ND_flx_x => this%NUMDIFF_FLUX_VARS3D(this%flx_id(1,j))
      ND_flx_y => this%NUMDIFF_FLUX_VARS3D(this%flx_id(2,j))
      ND_flx_z => this%NUMDIFF_FLUX_VARS3D(this%flx_id(3,j))

      do n=1, mesh%LOCAL_MESH_NUM
        lcmesh => mesh%lcmesh_list(n)

        call PROF_rapstart('ND_bc', 3)
        call boundary_cond%ApplyBC_numdiff_even_lc( q(j)%ptr%local(n)%val, this%bnd(n)%is_bound_even, tg%bc_varid, n, &
          lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3),                                   &
          lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, lcmesh%refElem3D, this%bnd(n)%fp_list                      )
        if ( tg%wall_copy ) &
          call set_wall_val_even( q(j)%ptr%local(n)%val, this%bnd(n)%is_bound_even, this%bnd(n)%fp_list, &
            lcmesh%vmapM, lcmesh%vmapP, lcmesh, lcmesh%refElem3D )
        call PROF_rapend('ND_bc', 3)

        call numdiff_cal_flx( &
          ND_flx_x%local(n)%val, ND_flx_y%local(n)%val, ND_flx_z%local(n)%val,               &
          q(j)%ptr%local(n)%val, q(j)%ptr%local(n)%val, DDENS%local(n)%val, DENS_hyd%local(n)%val, &
          elemop, lcmesh, lcmesh%refElem3D, this%bnd(n)%is_bound_even, tg%divide_dens, this%calc_v   )
      end do
    end do
    !* Exchange halo data
    call PROF_rapstart('ND_comm', 3)
    call this%NUMDIFF_FLUX_manager%MeshFieldComm_Exchange()
    call PROF_rapend('ND_comm', 3)

    do nd_itr=1, this%ND_LAPLACIAN_NUM-1

      !* Laplacian

      do iv = iv_s, iv_e
        j = iv - iv_s + 1
        tg = this%tgt(iv)
        ND_flx_x => this%NUMDIFF_FLUX_VARS3D(this%flx_id(1,j))
        ND_flx_y => this%NUMDIFF_FLUX_VARS3D(this%flx_id(2,j))
        ND_flx_z => this%NUMDIFF_FLUX_VARS3D(this%flx_id(3,j))
        ND_lapla_h => this%NUMDIFF_TEND_VARS3D(this%lap_id(1,j))
        ND_lapla_v => this%NUMDIFF_TEND_VARS3D(this%lap_id(2,j))

        do n = 1, mesh%LOCAL_MESH_NUM
          lcmesh => mesh%lcmesh_list(n)

          call PROF_rapstart('ND_bc', 3)
          call boundary_cond%ApplyBC_numdiff_odd_lc( &
            ND_flx_x%local(n)%val, ND_flx_y%local(n)%val, ND_flx_z%local(n)%val, &
            this%bnd(n)%is_bound_odd, tg%bc_varid, n,                            &
            lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3),               &
            lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, lcmesh%refElem3D, this%bnd(n)%fp_list  )
          call PROF_rapend('ND_bc', 3)

          call numdiff_cal_laplacian( &
            ND_lapla_h%local(n)%val, ND_lapla_v%local(n)%val,                    &
            ND_flx_x%local(n)%val, ND_flx_y%local(n)%val, ND_flx_z%local(n)%val, &
            elemop, lcmesh, lcmesh%refElem3D, this%bnd(n)%is_bound_odd, this%calc_v )
        end do
      end do
      !* Exchange halo data
      call PROF_rapstart('ND_comm', 3)
      call this%NUMDIFF_TEND_manager%MeshFieldComm_Exchange()
      call PROF_rapend('ND_comm', 3)

      !* grad(Laplacian)

      do iv = iv_s, iv_e
        j = iv - iv_s + 1
        tg = this%tgt(iv)
        ND_flx_x => this%NUMDIFF_FLUX_VARS3D(this%flx_id(1,j))
        ND_flx_y => this%NUMDIFF_FLUX_VARS3D(this%flx_id(2,j))
        ND_flx_z => this%NUMDIFF_FLUX_VARS3D(this%flx_id(3,j))
        ND_lapla_h => this%NUMDIFF_TEND_VARS3D(this%lap_id(1,j))
        ND_lapla_v => this%NUMDIFF_TEND_VARS3D(this%lap_id(2,j))

        do n = 1, mesh%LOCAL_MESH_NUM
          lcmesh => mesh%lcmesh_list(n)

          call PROF_rapstart('ND_bc', 3)
          call boundary_cond%ApplyBC_numdiff_even_lc( &
            ND_lapla_h%local(n)%val, this%bnd(n)%is_bound_even, tg%bc_varid, n,                     &
            lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3),              &
            lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, lcmesh%refElem3D, this%bnd(n)%fp_list )
          if ( this%calc_v ) then
            call boundary_cond%ApplyBC_numdiff_even_lc( &
              ND_lapla_v%local(n)%val, this%bnd(n)%is_bound_even, tg%bc_varid, n,                     &
              lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3),              &
              lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, lcmesh%refElem3D, this%bnd(n)%fp_list )
          end if
          if ( tg%wall_copy ) then
            call set_wall_val_even( ND_lapla_h%local(n)%val, this%bnd(n)%is_bound_even, this%bnd(n)%fp_list, &
              lcmesh%vmapM, lcmesh%vmapP, lcmesh, lcmesh%refElem3D )
            call set_wall_val_even( ND_lapla_v%local(n)%val, this%bnd(n)%is_bound_even, this%bnd(n)%fp_list, &
              lcmesh%vmapM, lcmesh%vmapP, lcmesh, lcmesh%refElem3D )
          end if
          call PROF_rapend('ND_bc', 3)

          call numdiff_cal_flx( &
            ND_flx_x%local(n)%val, ND_flx_y%local(n)%val, ND_flx_z%local(n)%val, &
            ND_lapla_h%local(n)%val, ND_lapla_v%local(n)%val,                    &
            DDENS%local(n)%val, DENS_hyd%local(n)%val,                           &
            elemop, lcmesh, lcmesh%refElem3D, this%bnd(n)%is_bound_even, .false., this%calc_v )
        end do
      end do
      !* Exchange halo data
      call PROF_rapstart('ND_comm', 3)
      call this%NUMDIFF_FLUX_manager%MeshFieldComm_Exchange()
      call PROF_rapend('ND_comm', 3)
    end do

    !* Calculate the tendencies and update the variables (DDENS is updated last)

    do iv = iv_s, iv_e
      j = iv - iv_s + 1
      tg = this%tgt(iv)
      ND_flx_x => this%NUMDIFF_FLUX_VARS3D(this%flx_id(1,j))
      ND_flx_y => this%NUMDIFF_FLUX_VARS3D(this%flx_id(2,j))
      ND_flx_z => this%NUMDIFF_FLUX_VARS3D(this%flx_id(3,j))

      do n = 1, mesh%LOCAL_MESH_NUM
        lcmesh => mesh%lcmesh_list(n)
        allocate( tmp_tend(lcmesh%refElem3D%Np,lcmesh%NeA) )

        call numdiff_cal_final_tend( this, tmp_tend, n, tg%bc_varid, tg%mul_dens, &
          ND_flx_x, ND_flx_y, ND_flx_z,                                         &
          boundary_cond, DDENS, DENS_hyd, elemop, lcmesh                        )

        call PROF_rapstart('ND_prep_update', 3)
        if ( tg%kind == ND_TGT_QTRC ) then
          !$omp parallel do
          do ke=lcmesh%NeS, lcmesh%NeE
            upd(j)%ptr%local(n)%val(:,ke) = upd(j)%ptr%local(n)%val(:,ke) &
              + this%dtsec * tmp_tend(:,ke) / ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) )
          end do
        else
          !$omp parallel do
          do ke=lcmesh%NeS, lcmesh%NeE
            upd(j)%ptr%local(n)%val(:,ke) = upd(j)%ptr%local(n)%val(:,ke) + this%dtsec * tmp_tend(:,ke)
          end do
        end if
        call PROF_rapend('ND_prep_update', 3)

        deallocate( tmp_tend )
      end do
    end do

    return
  end subroutine apply_numfilter_batch

!> Calculate the tendency (-1)^(N+1) div( coef (rho) grad(...) ) from the fluxes for a local mesh
!OCL SERIAL
  subroutine numdiff_cal_final_tend( this, tend, n, bc_varid, mul_dens_flag, &
    ND_flx_x, ND_flx_y, ND_flx_z,                                          &
    boundary_cond, DDENS, DENS_hyd, elemop, lcmesh )

    implicit none

    class(AtmDyn_Nonhydro3D_Numdiff), intent(inout) :: this
    class(LocalMesh3D), intent(in) :: lcmesh
    real(RP), intent(out) :: tend(lcmesh%refElem3D%Np,lcmesh%NeA)
    integer, intent(in) :: n
    integer, intent(in) :: bc_varid
    logical, intent(in) :: mul_dens_flag
    class(MeshField3D), intent(inout) :: ND_flx_x, ND_flx_y, ND_flx_z
    class(AtmDynBnd), intent(in) :: boundary_cond
    class(MeshField3D), intent(in) :: DDENS
    class(MeshField3D), intent(in) :: DENS_hyd
    class(ElementOperationBase3D), intent(in) :: elemop !< Element operations (tensor-product kernels)

    real(RP) :: nd_sign
    !-----------------------------------------

    nd_sign = (-1)**(mod(this%ND_LAPLACIAN_NUM+1,2))

    call PROF_rapstart('ND_bc', 3)
    call boundary_cond%ApplyBC_numdiff_odd_lc( &
      ND_flx_x%local(n)%val, ND_flx_y%local(n)%val, ND_flx_z%local(n)%val,       &
      this%bnd(n)%is_bound_odd, bc_varid, n,                                     &
      lcmesh%normal_fn(:,:,1), lcmesh%normal_fn(:,:,2), lcmesh%normal_fn(:,:,3), &
      lcmesh%vmapM, lcmesh%vmapP, lcmesh%vmapB, lcmesh, lcmesh%refElem3D, this%bnd(n)%fp_list )
    call PROF_rapend('ND_bc', 3)

    tend(:,:) = 0.0_RP
    call numdiff_tend( tend(:,:),  &
      ND_flx_x%local(n)%val, ND_flx_y%local(n)%val, ND_flx_z%local(n)%val,   &
      DDENS%local(n)%val, DENS_hyd%local(n)%val,                             &
      nd_sign * this%ND_COEF_H, nd_sign * this%ND_COEF_V,                    &
      elemop, lcmesh, lcmesh%refElem3D, this%bnd(n)%is_bound_odd, mul_dens_flag )

    return
  end subroutine numdiff_cal_final_tend

!> Copy the values on the inner side of the walls to the boundary region (zero jump at the walls)
!OCL SERIAL
  subroutine set_wall_val_even( var, is_bound, fp_list, vmapM, vmapP, lmesh, elem )
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(inout) :: var(elem%Np*lmesh%NeA)
    logical, intent(in) :: is_bound(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: fp_list(:) !< Face points where is_bound can be true
    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)

    integer :: i, j
    !-----------------------------------------

    if ( size(fp_list) == 0 ) return

    !$omp parallel do private(i)
    do j=1, size(fp_list)
      i = fp_list(j)
      if ( is_bound(i) ) var(vmapP(i)) = var(vmapM(i))
    end do

    return
  end subroutine set_wall_val_even

!OCL SERIAL  
  subroutine numdiff_tend( &
    tend_,                                                     & ! (out)
    GxV_, GyV_, GzV_,                                          & ! (in)
    DDENS_, DENS_hyd, diffcoef_h, diffcoef_v,                  & ! (in)
    elemop, lmesh, elem, is_bound, mul_dens_flag     )

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(ElementOperationBase3D), intent(in) :: elemop !< Element operations (tensor-product kernels)
    real(RP), intent(inout)  :: tend_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: GxV_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: GyV_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: GzV_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DDENS_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DENS_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: diffcoef_h
    real(RP), intent(in)  :: diffcoef_v
    logical, intent(in) :: is_bound(elem%NfpTot,lmesh%Ne)
    logical, intent(in) :: mul_dens_flag

    real(RP) ::  del_flux(elem%NfpTot,lmesh%Ne)
    real(RP) :: coef_h(elem%Np), coef_v(elem%Np)
    real(RP) :: Fx(elem%Np), Fy(elem%Np), Fz(elem%Np), LiftDelFlx(elem%Np)
    
    integer :: ke

    !--------------------------------------------
    
    call PROF_rapstart('ND_tend_face', 3)
    call cal_del_flux_lap_with_coef( del_flux,                                & ! (out)
      GxV_, GyV_, GzV_,                                                       & ! (in)
      DDENS_, DENS_hyd, diffcoef_h, diffcoef_v,                               & ! (in)
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3), & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                               & ! (in)
      lmesh, elem, is_bound, mul_dens_flag )                                    ! (in)
    call PROF_rapend('ND_tend_face', 3)
        
    call PROF_rapstart('ND_tend_mat', 3)
    !$omp parallel do private( &
    !$omp coef_h, coef_v, Fx, Fy, Fz, LiftDelFlx )
    do ke = lmesh%NeS, lmesh%NeE

      if (mul_dens_flag) then
        coef_h(:) = diffcoef_h * (DENS_hyd(:,ke) + DDENS_(:,ke))
        coef_v(:) = diffcoef_v * (DENS_hyd(:,ke) + DDENS_(:,ke))
      else
        coef_h(:) = diffcoef_h
        coef_v(:) = diffcoef_v
      end if
      call elemop%Dx( coef_h(:) * GxV_(:,ke), Fx )
      call elemop%Dy( coef_h(:) * GyV_(:,ke), Fy )
      if ( diffcoef_v /= 0.0_RP ) then
        call elemop%Dz( coef_v(:) * GzV_(:,ke), Fz )
      else
        Fz(:) = 0.0_RP
      end if
      call elemop%Lift( lmesh%Fscale(:,ke) * del_flux(:,ke), LiftDelFlx )
      tend_(:,ke) =   ( &
            lmesh%Escale(:,ke,1,1) * Fx(:)      &
          + lmesh%Escale(:,ke,2,2) * Fy(:)      &
          + lmesh%Escale(:,ke,3,3) * Fz(:)      &
          + LiftDelFlx(:)                       )
    end do
    call PROF_rapend('ND_tend_mat', 3)

    return
  end subroutine numdiff_tend

!OCL SERIAL  
  subroutine cal_del_flux_lap_with_coef( del_flux, & ! (out)
    GxV_, GyV_, GzV_,                              & ! (in)
    DDENS_, DENS_hyd, coef_h, coef_v,              & ! (in)
    nx, ny, nz, vmapM, vmapP, lmesh, elem,         & ! (in)
    is_bound, mul_dens_flag )                        ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    real(RP), intent(out) ::  del_flux(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) ::  GxV_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GyV_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GzV_(elem%Np*lmesh%NeA)
    real(RP), intent(in)  :: DDENS_(elem%Np*lmesh%NeA)
    real(RP), intent(in)  :: DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in)  :: coef_h
    real(RP), intent(in)  :: coef_v
    real(RP), intent(in) :: nx(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: ny(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)
    logical, intent(in) :: is_bound(elem%NfpTot*lmesh%Ne)
    logical, intent(in) :: mul_dens_flag
    
    integer :: i, iP, iM
    real(RP) :: weightP, weightM
    !------------------------------------------------------------------------

    !$omp parallel do                        &
    !$omp private( iM, iP, weightP, weightM  ) 
    do i=1, elem%NfpTot*lmesh%Ne
      iM = vmapM(i); iP = vmapP(i)

      if (mul_dens_flag) then
        weightM = 0.5_RP * (DENS_hyd(iM) + DDENS_(iM))
        weightP = 0.5_RP * (DENS_hyd(iP) + DDENS_(iP))
      else
        weightM = 0.5_RP
        weightP = 0.5_RP
      end if

      if (is_bound(i)) then
        del_flux(i) = &
            coef_h * ( weightP * GxV_(iP) - weightM * GxV_(iM) ) * nx(i) &
          + coef_h * ( weightP * GyV_(iP) - weightM * GyV_(iM) ) * ny(i) &
          + coef_v * ( weightP * GzV_(iP) - weightM * GzV_(iM) ) * nz(i) 
      else
        del_flux(i) = &
            ( 1.0_RP + sign(1.0_RP,nx(i)) ) * coef_h * ( weightP * GxV_(iP) - weightM * GxV_(iM) ) * nx(i) &
          + ( 1.0_RP + sign(1.0_RP,ny(i)) ) * coef_h * ( weightP * GyV_(iP) - weightM * GyV_(iM) ) * ny(i) &
          + ( 1.0_RP + sign(1.0_RP,nz(i)) ) * coef_v * ( weightP * GzV_(iP) - weightM * GzV_(iM) ) * nz(i) 
      end if
    end do

    return
  end subroutine cal_del_flux_lap_with_coef

  !--

!OCL SERIAL  
  subroutine numdiff_cal_laplacian( &
    lapla_h, lapla_v,                                  & ! (out)
    GxV_, GyV_, GzV_,                                  & ! (in)
    elemop, lmesh, elem, is_bound, calc_v    ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(ElementOperationBase3D), intent(in) :: elemop !< Element operations (tensor-product kernels)
    real(RP), intent(out) :: lapla_h(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: lapla_v(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: GxV_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: GyV_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: GzV_(elem%Np,lmesh%NeA)
    logical, intent(in) :: is_bound(elem%NfpTot,lmesh%Ne)
    logical, intent(in) :: calc_v          !< Whether the vertical part is calculated (.false.: lapla_v = 0)

    real(RP) ::  del_flux_h(elem%NfpTot,lmesh%Ne)
    real(RP) ::  del_flux_v(elem%NfpTot,lmesh%Ne)
    real(RP) :: Fx(elem%Np), Fy(elem%Np), Fz(elem%Np), LiftDelFlx(elem%Np)
    
    integer :: ke
    !--------------------------------------------
    
    call PROF_rapstart('ND_lap_face', 3)
    call cal_del_flux_lap( del_flux_h, del_flux_v,                            & ! (out)
      GxV_, GyV_, GzV_,                                                       & ! (in)
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3), & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                               & ! (in)
      lmesh, elem, is_bound )                                                   ! (in)
    call PROF_rapend('ND_lap_face', 3)
        
    call PROF_rapstart('ND_lap_mat', 3)
    !$omp parallel do private( &
    !$omp Fx, Fy, Fz, LiftDelFlx )
    do ke = lmesh%NeS, lmesh%NeE

      call elemop%Dx( GxV_(:,ke), Fx )
      call elemop%Dy( GyV_(:,ke), Fy )
      call elemop%Lift( lmesh%Fscale(:,ke)*del_flux_h(:,ke), LiftDelFlx )
      lapla_h(:,ke) = ( &
            lmesh%Escale(:,ke,1,1) * Fx(:)      &
          + lmesh%Escale(:,ke,2,2) * Fy(:)      &
          + LiftDelFlx(:)                       &
          )
      
      if ( calc_v ) then
        call elemop%Dz( GzV_(:,ke), Fz )
        call elemop%Lift( lmesh%Fscale(:,ke)*del_flux_v(:,ke), LiftDelFlx )
        lapla_v(:,ke) = (  &
              lmesh%Escale(:,ke,3,3) * Fz(:)      &
            + LiftDelFlx(:)                       &
            )
      else
        lapla_v(:,ke) = 0.0_RP
      end if
    end do
    call PROF_rapend('ND_lap_mat', 3)

    return
  end subroutine numdiff_cal_laplacian 

!OCL SERIAL
  subroutine cal_del_flux_lap( del_flux_h, del_flux_v, & ! (out)
    GxV_, GyV_, GzV_,                                  & ! (in)
    nx, ny, nz, vmapM, vmapP, lmesh, elem, is_bound    ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    real(RP), intent(out) ::  del_flux_h(elem%NfpTot*lmesh%Ne)
    real(RP), intent(out) ::  del_flux_v(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) ::  GxV_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GyV_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GzV_(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nx(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: ny(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)
    logical, intent(in) :: is_bound(elem%NfpTot*lmesh%Ne)
    
    integer :: i, iP, iM
    !------------------------------------------------------------------------

    !$omp parallel do         &
    !$omp private( iM, iP ) 
    do i=1, elem%NfpTot*lmesh%Ne
      iM = vmapM(i); iP = vmapP(i)
          
      if (is_bound(i)) then
        del_flux_h(i) = 0.5_RP * ( ( GxV_(iP) - GxV_(iM) ) * nx(i) &
                                 + ( GyV_(iP) - GyV_(iM) ) * ny(i) )
        del_flux_v(i) = 0.5_RP * ( GzV_(iP) - GzV_(iM) ) * nz(i)
      else
        del_flux_h(i) = 0.5_RP * ( ( 1.0_RP + sign(1.0_RP,nx(i)) ) * ( GxV_(iP) - GxV_(iM) ) * nx(i) &
                                 + ( 1.0_RP + sign(1.0_RP,ny(i)) ) * ( GyV_(iP) - GyV_(iM) ) * ny(i) )
        del_flux_v(i) = 0.5_RP * ( 1.0_RP + sign(1.0_RP,nz(i)) ) * ( GzV_(iP) - GzV_(iM) ) * nz(i)
      end if
    end do

    return
  end subroutine cal_del_flux_lap

  !-------------------------------------------------------

!OCL SERIAL  
  subroutine numdiff_cal_flx( &
    GxV_, GyV_, GzV_,                                         & ! (out)
    Varh_, Varv_, DDENS_, DENS_hyd_,                          & ! (in)
    elemop, lmesh, elem, is_bound, divide_dens_flag, calc_v ) ! (in)
    
    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(ElementOperationBase3D), intent(in) :: elemop !< Element operations (tensor-product kernels)
    real(RP), intent(out)  :: GxV_(elem%Np,lmesh%NeA)
    real(RP), intent(out)  :: GyV_(elem%Np,lmesh%NeA)
    real(RP), intent(out)  :: GzV_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: Varh_(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: Varv_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DDENS_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DENS_hyd_(elem%Np,lmesh%NeA)
    logical, intent(in) :: is_bound(elem%NfpTot,lmesh%Ne)
    logical, intent(in) :: divide_dens_flag
    logical, intent(in) :: calc_v          !< Whether the vertical component is calculated (.false.: GzV_ = 0)

    real(RP) :: Fx(elem%Np), Fy(elem%Np), Fz(elem%Np), LiftDelFlx(elem%Np)
    real(RP) :: vh(elem%Np), vv(elem%Np)
    real(RP) :: del_flux(elem%NfpTot,lmesh%Ne,3)

    integer :: ke

    !------------------------------------------------------------------------------

    call PROF_rapstart('ND_grad_face', 3)
    call cal_del_gradDiffVar( del_flux,                                       & ! (out)
      Varh_, Varv_, DDENS_, DENS_hyd_,                                        & ! (in)
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3), & ! (in)
      lmesh%vmapM, lmesh%vmapP,                                               & ! (in)
      lmesh, elem, is_bound, divide_dens_flag )                                 ! (in)
    call PROF_rapend('ND_grad_face', 3)

    call PROF_rapstart('ND_grad_mat', 3)
    !$omp parallel do private(Fx, Fy, Fz, LiftDelFlx, vh, vv)
    do ke=lmesh%NeS, lmesh%NeE

      if (divide_dens_flag) then
        vh(:) = Varh_(:,ke) / (DDENS_(:,ke) + DENS_hyd_(:,ke))
        vv(:) = Varv_(:,ke) / (DDENS_(:,ke) + DENS_hyd_(:,ke))
      else
        vh(:) = Varh_(:,ke)
        vv(:) = Varv_(:,ke)      
      end if

      call elemop%Dx( vh, Fx )
      call elemop%Lift( lmesh%Fscale(:,ke) * del_flux(:,ke,1), LiftDelFlx )
      GxV_(:,ke) = lmesh%Escale(:,ke,1,1) * Fx(:) + LiftDelFlx(:)

      call elemop%Dy( vh, Fy )
      call elemop%Lift( lmesh%Fscale(:,ke) * del_flux(:,ke,2), LiftDelFlx )
      GyV_(:,ke) = lmesh%Escale(:,ke,2,2) * Fy(:) + LiftDelFlx(:)

      if ( calc_v ) then
        call elemop%Dz( vv, Fz )
        call elemop%Lift( lmesh%Fscale(:,ke) * del_flux(:,ke,3), LiftDelFlx )
        GzV_(:,ke) = lmesh%Escale(:,ke,3,3) * Fz(:) + LiftDelFlx(:)
      else
        GzV_(:,ke) = 0.0_RP
      end if
    end do
    call PROF_rapend('ND_grad_mat', 3)

    return
  end subroutine numdiff_cal_flx

!OCL SERIAL  
  subroutine cal_del_gradDiffVar( del_flux, & ! (out)
    VARh_, VARv_, DDENS_, DENS_hyd_,        & ! (in)
    nx, ny, nz, vmapM, vmapP, lmesh, elem,  & ! (in)
    is_bound, divide_dens_flag              ) ! (in)
    
    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    real(RP), intent(out) :: del_flux(elem%NfpTot*lmesh%Ne,3)
    real(RP), intent(in) :: Varh_(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: Varv_(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: DDENS_(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: DENS_hyd_(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nx(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: ny(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)
    logical, intent(in) :: is_bound(elem%NfpTot*lmesh%Ne)
    logical, intent(in) :: divide_dens_flag
    
    integer :: i, iP, iM
    real(RP) :: delVarh, delVarv
    real(RP) :: weight_P, weight_M
    !------------------------------------------------------------------------

    !$omp parallel do private(iM, iP, delVarh, delVarv,  weight_P, weight_M)
    do i=1, elem%NfpTot*lmesh%Ne
      iM = vmapM(i); iP = vmapP(i)

      if (divide_dens_flag) then
        weight_P = 1.0_RP / (DDENS_(iP) + DENS_hyd_(iP))
        weight_M = 1.0_RP / (DDENS_(iM) + DENS_hyd_(iM))
      else
        weight_M = 1.0_RP
        weight_P = 1.0_RP
      end if

      delVarh = 0.5_RP * (Varh_(iP) * weight_P - Varh_(iM) * weight_M)
      delVarv = 0.5_RP * (Varv_(iP) * weight_P - Varv_(iM) * weight_M)
      if (is_bound(i)) then
        del_flux(i,1) = delVarh * nx(i)
        del_flux(i,2) = delVarh * ny(i)
        del_flux(i,3) = delVarv * nz(i)  
      else
        del_flux(i,1) = ( 1.0_RP - sign(1.0_RP,nx(i)) ) * delVarh * nx(i)
        del_flux(i,2) = ( 1.0_RP - sign(1.0_RP,ny(i)) ) * delVarh * ny(i)
        del_flux(i,3) = ( 1.0_RP - sign(1.0_RP,nz(i)) ) * delVarv * nz(i)  
      end if
    end do

    return
  end subroutine cal_del_gradDiffVar

  !------------------------------------------------
end module scale_atm_dyn_dgm_nonhydro3d_numdiff
