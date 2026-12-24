!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / DGM driver (tracer advection)
!!
!! @par Description
!!      Driver module for tracer advection based on DGM 
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_driver_trcadv3d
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
  use scale_tracer, only: QA

  use scale_timeint_rk, only: TimeInt_RK
  use scale_sparsemat, only: SparseMat

  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmesh_base, only: LocalMeshBase
  use scale_localmesh_2d, only: LocalMesh2D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_element_base, only: &
    ElementBase, ElementBase2D, ElementBase3D
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D

  use scale_meshfield_base, only: &
    MeshFieldBase, MeshField2D, MeshField3D
  use scale_localmeshfield_base, only: &
      LocalMeshFieldBaseList

  use scale_element_modalfilter, only: &
    ModalFilter

  use scale_model_var_manager, only: &
    ModelVarManager, VariableInfo
  use scale_model_mesh_manager, only: ModelMesh3D

  use scale_atm_dyn_dgm_driver_base, only: &
    AtmDynDGMDriver_base3D, AtmDynDGMDriver_base3D_Init, AtmDynDGMDriver_base3D_Final

  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    PRGVAR_NUM, &
    DENS_VID => PRGVAR_DDENS_ID, THERM_VID => PRGVAR_THERM_ID,&
    MOMX_VID => PRGVAR_MOMX_ID, MOMY_VID => PRGVAR_MOMY_ID,   &
    MOMZ_VID => PRGVAR_MOMZ_ID,                               &
    AUXVAR_NUM, &
    PRESHYD_VID => AUXVAR_PRESHYDRO_ID, DENSHYD_VID => AUXVAR_DENSHYDRO_ID,                 &
    CPTOT_VID => AUXVAR_CPtot_ID, CVTOT_VID => AUXVAR_CVtot_ID, RTOT_VID => AUXVAR_Rtot_ID, &
    PRES_VID => AUXVAR_PRES_ID, &
    PHYTEND_NUM1 => PHYTEND_NUM
  
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd

  use scale_atm_dyn_dgm_trcadvect3d_heve, only: &
    atm_dyn_dgm_trcadvect3d_heve_Init,                 &
    atm_dyn_dgm_trcadvect3d_heve_Final,                &    
    atm_dyn_dgm_trcadvect3d_heve_prep_massflux,        &
    atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef,        &
    atm_dyn_dgm_trcadvect3d_heve_cal_tend,             &
    atm_dyn_dgm_trcadvect3d_TMAR,                      &
    atm_dyn_dgm_trcadvect3d_save_massflux,             &
    atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest

  use scale_atm_dyn_dgm_driver_nonhydro3d, only: &
    AtmDynDGMDriver_nonhydro3d
    
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !

  type, extends(AtmDynDGMDriver_base3D), public :: AtmDynDGMDriver_trcadv3d
    integer :: EQS_TYPEID
    logical :: ONLY_TRACERADV_FLAG
    type(SparseMat) :: FaceIntMat    

    ! Limiter
    logical :: disable_limiter
    type(MeshField3D) :: alphaDensM, alphaDensP ! coeffcient with stabilizion terms in numerical flux (element boundary data)
    ! Quantities determined only by the time-averaged mass flux (common to all the tracers and RK stages):
    ! normal mass flux (interior and exterior sides) and J(iM) * Fscale (element boundary data),
    ! and the contravariant mass flux multiplied by Gsqrt
    type(MeshField3D) :: bnd_momflx_M, bnd_momflx_P, bnd_JFscale
    type(MeshField3D) :: CFLX_x, CFLX_y, CFLX_z

    ! Work variables of the advected tracers, which are set up at the first call of Update
    ! (the tracers are registered after the initialization of this object).
    ! The RK stages are advanced for all the advected tracers together
    ! so that the halo data of the tracers and FCT coefficients are exchanged at once.
    logical :: is_setup_trcbuf = .false.
    character(len=H_SHORT) :: tint_type_name
    real(DP) :: dtsec
    class(ModelMesh3D), pointer :: model_mesh3D => null()
    integer :: QADV                              !< Number of the advected tracers
    integer, allocatable :: adv_list(:)          !< (QADV) Tracer index of each advected tracer
    type(MeshField3D), allocatable :: QTRC_ADV(:)    !< (QADV) Tracer (mixing ratio) at the RK stages
    type(ModelVarManager) :: QTRCADV_manager
    integer :: QTRCADV_commid
    type(MeshField3D), allocatable :: FCTCOEF_ADV(:) !< (QADV) FCT coefficients
    type(ModelVarManager) :: FCTCOEFADV_manager
    integer :: FCTCOEFADV_commid
    ! Numerical flux at the element boundaries calculated with the FCT coefficients and reused in the tendency
    ! (element boundary data): numerical flux and the sign of the net flux through the face
    type(MeshField3D), allocatable :: bnd_numflux(:)  !< (QADV)
    type(MeshField3D), allocatable :: bnd_upw_sign(:) !< (QADV)

    ! 
    type(MeshField3D), allocatable :: TRCVARS3D(:)
    type(ModelVarManager) :: TRCVAR3D_manager
    integer :: TRCVAR3D_commid

    type(MeshField3D), allocatable :: AUXTRC_FLUX_VARS3D(:)
    type(ModelVarManager) :: AUXTRC_FLUX_VAR3D_manager
    integer :: AUXTRC_FLUX_VAR3D_commid    

    ! element-wise modal filter
    logical :: MODALFILTER_FLAG
    type(ModalFilter) :: modal_filter_3d

    ! boundary_condition
    type(AtmDynBnd), pointer :: boundary_cond

    ! Diagnostics of the tendencies of rho*QV (sums over the calls of Update since the last reset)
    !  diag_qv_adv   : tracer advection with the FCT limiter, the numerical flux and the modal filter
    !                  (the physics tendency RHOQ_tp, which is integrated in the tracer update, is excluded)
    !  diag_qv_negfix: negative fixer applied after the tracer advection
    !  diag_qv_phys  : physics tendency RHOQ_tp actually used in the tracer update (MP, BL, surface flux, ...;
    !                  computed at the end of the previous model step)
    logical :: diag_qv_flag = .false.
    integer :: diag_qv_iq   = -1
    integer :: diag_qv_count = 0
    type(MeshField3D) :: diag_qv_adv
    type(MeshField3D) :: diag_qv_negfix
    type(MeshField3D) :: diag_qv_phys
    type(MeshField3D) :: diag_qv_work  ! work array: rho*QV before an update
    type(MeshField3D) :: diag_rhot_negfix ! change in the thermodynamic variable (DRHOT) by the negative fixer
    type(MeshField3D) :: diag_rhot_work   ! work array: DRHOT before the negative fixer

    ! Split of the advection tendency of rho*QV (diag_qv_split_flag; requires diag_qv_flag). With the tendencies
    ! T_i of the RK stages i and the Butcher weights b_i (sum_i b_i T_i * dt = change of rho*QV in a step):
    !  diag_qv_rkadv  : sum_i b_i T_i - RHOQ_tp (advection before the modal filter; rkadv + mfilter = adv)
    !  diag_qv_fct    : sum_i b_i ( T_i - T_i(R=1) ), contribution of the FCT limiter (fct_coef R)
    !  diag_qv_dissh  : sum_i b_i ( T_i(R=1) - T_i(R=1, alpha_h=0) ), dissipative part of the numerical flux
    !                   (alpha * jump) at the horizontal faces
    !  diag_qv_dissv  : the same at the vertical faces
    !  diag_qv_mfilter: tracer modal filter (change of rho*QV / dt)
    ! The remaining part rkadv - fct - dissh - dissv is the advection with the central numerical flux.
    ! The stage tendencies are evaluated at the actual stage states, so the solution is not changed.
    logical :: diag_qv_split_flag = .false.
    type(MeshField3D) :: diag_qv_rkadv
    type(MeshField3D) :: diag_qv_fct
    type(MeshField3D) :: diag_qv_dissh
    type(MeshField3D) :: diag_qv_dissv
    type(MeshField3D) :: diag_qv_mfilter

    ! Negative fixer: if .true., the change in the potential energy of an element is removed uniformly in temperature
    logical :: negfix_pe_uniform = .false.
    ! Negative fixer: if .true., the added (removed) water mass carries its enthalpy instead of its internal energy
    logical :: negfix_add_enthalpy = .false.
    ! Negative fixer: if .true., the added water mass is taken from the same vertical column of nodes in the element
    logical :: negfix_column = .false.

  contains
    procedure :: Init => AtmDynDGMDriver_trcadv3d_Init
    procedure :: Final => AtmDynDGMDriver_trcadv3d_Final
    procedure :: Update => AtmDynDGMDriver_trcadv3d_update
    procedure :: Reset_diag_qv => AtmDynDGMDriver_trcadv3d_reset_diag_qv
  end type AtmDynDGMDriver_trcadv3d

  type :: MeshField3DPtr
    class(MeshField3D), pointer :: ptr => null()
  end type MeshField3DPtr

  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public, parameter :: EQS_TYPEID_TRCADV3D_HEVE             = 1
  
  !-
  integer, public, parameter :: AUXTRCVARS3D_NUM         = 1
  integer, public, parameter :: AUXTRCVARS3D_FCTCOEF_ID  = 1

  type(VariableInfo), public :: ATMOS_DYN_AUXTRCVARS3D_VINFO(AUXTRCVARS3D_NUM)
  DATA ATMOS_DYN_AUXTRCVARS3D_VINFO / &
    VariableInfo( AUXTRCVARS3D_FCTCOEF_ID, 'TRCADV_FCTCOEF', '',  &
                  '1',  3, 'XYZ',  ''                          )  / 

  !-
  integer, public, parameter :: TRCVARS3D_NUM         = 3
  integer, public, parameter :: TRCVARS3D_TRCADV_ID   = 1
  integer, public, parameter :: TRCVARS3D_DENS_ID     = 2
  integer, public, parameter :: TRCVARS3D_DENS0_ID    = 3

  type(VariableInfo), public :: ATMOS_DYN_TRCVARS3D_VINFO(TRCVARS3D_NUM)
  DATA ATMOS_DYN_TRCVARS3D_VINFO / &
    VariableInfo( TRCVARS3D_TRCADV_ID, 'TRCADV', '',     '1',  3, 'XYZ',  '' ), &
    VariableInfo( TRCVARS3D_DENS_ID  ,   'DENS', '', 'kg/m3',  3, 'XYZ',  '' ), & 
    VariableInfo( TRCVARS3D_DENS0_ID  ,  'DENS0', '', 'kg/m3',  3, 'XYZ',  '' ) / 

  !-
  integer, public, parameter :: MASS_FLUX_NUM   = 3
  integer, public, parameter :: MASSFLX_Z_ID    = 1  
  integer, public, parameter :: MASSFLX_X_ID    = 2
  integer, public, parameter :: MASSFLX_Y_ID    = 3

  type(VariableInfo), public :: ATMOS_DYN_MASS_FLUX_VINFO(MASS_FLUX_NUM)
  DATA ATMOS_DYN_MASS_FLUX_VINFO / &
    VariableInfo( MASSFLX_Z_ID, 'MASSFLX_Z', 'flux in z-direction',  &
                  'kg/s/m2',  3, 'XYZ',  ''                     ),   &
    VariableInfo( MASSFLX_X_ID, 'MASSFLX_X', 'flux in x-direction',  &
                  'kg/s/m2',  3, 'XYZ',  ''                     ),   & 
    VariableInfo( MASSFLX_Y_ID, 'MASSFLX_Y', 'flux in y-direction',  &
                  'kg/s/m2',  3, 'XYZ',  ''                     )    / 

  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  private :: setup_modalfilter
  private :: setup_trcbuf
  private :: diag_qv_split_stage

contains
!OCL SERIAL  
  subroutine AtmDynDGMDriver_trcadv3d_Init( this, &
    eqs_type_name, tint_type_name, dtsec,               &
    modal_filter_flag, disable_limiter,                 &
    model_mesh3D, boundary_cond, ONLY_TRACERADV_FLAG,   &
    diag_qv_flag, negfix_pe_uniform, negfix_add_enthalpy, diag_qv_split_flag, negfix_column )

    use scale_localmeshfield_base, only: LOCAL_MESHFIELD_TYPE_NODES_FACEVAL
    implicit none

    class(AtmDynDGMDriver_trcadv3d), intent(inout) :: this
    character(len=*), intent(in) :: eqs_type_name
    character(len=*), intent(in) :: tint_type_name
    real(DP), intent(in) :: dtsec
    logical, intent(in) :: modal_filter_flag
    logical, intent(in) :: disable_limiter
    class(ModelMesh3D), intent(inout), target :: model_mesh3D
    class(AtmDynBnd), intent(in), target :: boundary_cond
    logical, intent(in) :: ONLY_TRACERADV_FLAG
    logical, intent(in), optional :: diag_qv_flag !< Flag whether the tendencies of rho*QV by the tracer advection and the negative fixer are diagnosed
    logical, intent(in), optional :: diag_qv_split_flag !< Flag whether the advection tendency of rho*QV is split into FCT, numerical dissipation (h/v) and modal filter (requires diag_qv_flag)
    logical, intent(in), optional :: negfix_pe_uniform !< Flag whether the negative fixer removes the change in the potential energy of an element uniformly in temperature
    logical, intent(in), optional :: negfix_column !< Flag whether the negative fixer takes the added water mass from the same vertical column of nodes in the element
    logical, intent(in), optional :: negfix_add_enthalpy !< Flag whether the water mass added by the negative fixer carries its enthalpy (cp*T) instead of its internal energy (cv*T)

    class(MeshBase3D), pointer :: mesh3D
    class(HexahedralElement), pointer :: refElem3D
    class(ElementBase), pointer :: refElem

    integer :: iv
    integer :: ldomID
    !-----------------------------------------------------------------------------

    mesh3D => model_mesh3D%ptr_mesh

    call AtmDynDGMDriver_base3D_Init( this, &
      1,                                    &
      tint_type_name, dtsec,                &
      mesh3D                                )

    select case(eqs_type_name)
    !-- HEVE ------------------
    case("TRCADV3D_HEVE")
    case default
        LOG_ERROR("AtmDynDGMDriver_trcadv3d_Init",*) 'Invalid EQS_TYPE in namelist PARAM_ATMOS_DYN. Check!'
        call PRC_abort  
    end select
    
    this%ONLY_TRACERADV_FLAG = ONLY_TRACERADV_FLAG
    this%disable_limiter = disable_limiter

    !- Initialize a module for tracer equations
    call atm_dyn_dgm_trcadvect3d_heve_Init( mesh3D, this%FaceIntMat ) 


    !- Initialize 3D auxiliary variables for tracer advection

    call this%TRCVAR3D_manager%Init()
    allocate( this%TRCVARS3D(TRCVARS3D_NUM) )

    do iv = 1, TRCVARS3D_NUM
      call this%TRCVAR3D_manager%Regist( &
        ATMOS_DYN_TRCVARS3D_VINFO(iv), mesh3D,     & ! (in) 
        this%TRCVARS3D(iv),                        & ! (inout)
        .false., fill_zero=.true.                  ) ! (in)
    end do

    iv = TRCVARS3D_TRCADV_ID
    call model_mesh3D%Create_communicator( &
      1, 0, 0,                         & ! (in) 
      this%TRCVAR3D_manager,           & ! (in)
      this%TRCVARS3D(iv:iv),           & ! (in)
      this%TRCVAR3D_commid             ) ! (out)
      
    !- Initialize variables to store time-averaged 3D mass flux

    call this%AUXTRC_FLUX_VAR3D_manager%Init()
    allocate( this%AUXTRC_FLUX_VARS3D(MASS_FLUX_NUM) )
    
    do iv = 1, MASS_FLUX_NUM
      call this%AUXTRC_FLUX_VAR3D_manager%Regist(  &
        ATMOS_DYN_MASS_FLUX_VINFO(iv), mesh3D,     & ! (in) 
        this%AUXTRC_FLUX_VARS3D(iv),               & ! (inout)
        .false., fill_zero=.true.                  ) ! (in)
    end do

    call model_mesh3D%Create_communicator( &
      1, 1, 0,                           & ! (in) 
      this%AUXTRC_FLUX_VAR3D_manager,    & ! (in)
      this%AUXTRC_FLUX_VARS3D(:),        & ! (in)
      this%AUXTRC_FLUX_VAR3D_commid      ) ! (out)

    !- The work variables of the advected tracers are set up at the first call of Update
    this%is_setup_trcbuf = .false.
    this%tint_type_name = tint_type_name
    this%dtsec = dtsec
    this%model_mesh3D => model_mesh3D

    !-
      
    call this%alphaDensM%Init( "alphaDensM", "kg/m3.m/s", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
    call this%alphaDensP%Init( "alphaDensP", "kg/m3.m/s", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
    call this%bnd_momflx_M%Init( "bnd_momflx_M", "", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
    call this%bnd_momflx_P%Init( "bnd_momflx_P", "", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
    call this%bnd_JFscale %Init( "bnd_JFscale",  "", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
    call this%CFLX_x%Init( "CFLX_x", "", mesh3D )
    call this%CFLX_y%Init( "CFLX_y", "", mesh3D )
    call this%CFLX_z%Init( "CFLX_z", "", mesh3D )
    !$omp parallel do
    do ldomID=1, mesh3D%LOCAL_MESH_NUM
      this%alphaDensM%local(ldomID)%face_val(:,:) = 0.0_RP
      this%alphaDensP%local(ldomID)%face_val(:,:) = 0.0_RP
    end do
  
    !- initialize an object to manage boundary conditions
    this%boundary_cond => boundary_cond


    !- initialize an object to manage modal filter
    this%MODALFILTER_FLAG = modal_filter_flag
    if (this%MODALFILTER_FLAG) then
      refElem => mesh3D%refElem
      select type(refElem)
      class is (HexahedralElement)
        refElem3D => refElem
      end select

      call setup_modalfilter( this, refElem3D, model_mesh3D%element3D_operation )
    end if

    !- initialize the diagnostics of the tendencies of rho*QV
    this%diag_qv_flag = .false.
    if ( present(diag_qv_flag) ) this%diag_qv_flag = diag_qv_flag
    if ( this%diag_qv_flag ) then
      call this%diag_qv_adv   %Init( "DYN_QV_t_adv",    "kg/m3/s", mesh3D )
      call this%diag_qv_negfix%Init( "DYN_QV_t_negfix", "kg/m3/s", mesh3D )
      call this%diag_qv_phys  %Init( "DYN_QV_t_phys",   "kg/m3/s", mesh3D )
      call this%diag_qv_work  %Init( "DYN_QV_work",     "kg/m3",   mesh3D )
      call this%diag_rhot_negfix%Init( "DYN_RHOT_t_negfix", "kg/m3.K/s", mesh3D )
      call this%diag_rhot_work  %Init( "DYN_RHOT_work",     "kg/m3.K",   mesh3D )
      this%diag_qv_split_flag = .false.
      if ( present(diag_qv_split_flag) ) this%diag_qv_split_flag = diag_qv_split_flag
      if ( this%diag_qv_split_flag ) then
        call this%diag_qv_rkadv  %Init( "DYN_QV_t_rkadv",   "kg/m3/s", mesh3D )
        call this%diag_qv_fct    %Init( "DYN_QV_t_fct",     "kg/m3/s", mesh3D )
        call this%diag_qv_dissh  %Init( "DYN_QV_t_dissh",   "kg/m3/s", mesh3D )
        call this%diag_qv_dissv  %Init( "DYN_QV_t_dissv",   "kg/m3/s", mesh3D )
        call this%diag_qv_mfilter%Init( "DYN_QV_t_mfilter", "kg/m3/s", mesh3D )
        LOG_INFO("AtmDynDGMDriver_trcadv3d_Init",*) 'Split the advection tendency of rho*QV (FCT, numerical dissipation h/v, modal filter)'
      end if
      call this%Reset_diag_qv()
      LOG_INFO("AtmDynDGMDriver_trcadv3d_Init",*) 'Diagnose the tendencies of rho*QV by the tracer advection and the negative fixer'
    end if

    this%negfix_pe_uniform = .false.
    if ( present(negfix_pe_uniform) ) this%negfix_pe_uniform = negfix_pe_uniform
    if ( this%negfix_pe_uniform ) then
      LOG_INFO("AtmDynDGMDriver_trcadv3d_Init",*) 'Negative fixer: the change in the potential energy of an element is removed uniformly in temperature'
    end if
    this%negfix_add_enthalpy = .false.
    if ( present(negfix_add_enthalpy) ) this%negfix_add_enthalpy = negfix_add_enthalpy
    if ( this%negfix_add_enthalpy ) then
      LOG_INFO("AtmDynDGMDriver_trcadv3d_Init",*) 'Negative fixer: the added water mass carries its enthalpy (cp*T)'
    end if
    this%negfix_column = .false.
    if ( present(negfix_column) ) this%negfix_column = negfix_column
    if ( this%negfix_column ) then
      LOG_INFO("AtmDynDGMDriver_trcadv3d_Init",*) 'Negative fixer: the added water mass is taken from the same vertical column of nodes'
    end if

    return
  end subroutine AtmDynDGMDriver_trcadv3d_Init

!> Reset the sums of the diagnosed tendencies of rho*QV
!OCL SERIAL
  subroutine AtmDynDGMDriver_trcadv3d_reset_diag_qv( this )
    implicit none
    class(AtmDynDGMDriver_trcadv3d), intent(inout) :: this

    integer :: n
    integer :: ke
    class(LocalMesh3D), pointer :: lcmesh3D
    !-----------------------------------------------------------------------------

    if ( .not. this%diag_qv_flag ) return

    do n=1, this%diag_qv_adv%mesh%LOCAL_MESH_NUM
      lcmesh3D => this%diag_qv_adv%mesh%lcmesh_list(n)
      !$omp parallel do
      do ke=lcmesh3D%NeS, lcmesh3D%NeE
        this%diag_qv_adv   %local(n)%val(:,ke) = 0.0_RP
        this%diag_qv_negfix%local(n)%val(:,ke) = 0.0_RP
        this%diag_qv_phys  %local(n)%val(:,ke) = 0.0_RP
        this%diag_rhot_negfix%local(n)%val(:,ke) = 0.0_RP
      end do
      if ( this%diag_qv_split_flag ) then
        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          this%diag_qv_rkadv  %local(n)%val(:,ke) = 0.0_RP
          this%diag_qv_fct    %local(n)%val(:,ke) = 0.0_RP
          this%diag_qv_dissh  %local(n)%val(:,ke) = 0.0_RP
          this%diag_qv_dissv  %local(n)%val(:,ke) = 0.0_RP
          this%diag_qv_mfilter%local(n)%val(:,ke) = 0.0_RP
        end do
      end if
    end do
    this%diag_qv_count = 0

    return
  end subroutine AtmDynDGMDriver_trcadv3d_reset_diag_qv

!OCL SERIAL
  subroutine AtmDynDGMDriver_trcadv3d_update( this, &
    TRC_VARS, PROG_VARS, AUX_VARS, PHYTENDS,             &
    element_operation,                                   &
    Dx, Dy, Dz, Sx, Sy, Sz, Lift, mesh3D,                &
    dyn_driver                                           )

    use scale_tracer, only: &
      TRACER_ADVC, TRACER_NAME
    use scale_atm_dyn_dgm_modalfilter, only: &
      atm_dyn_dgm_tracer_modalfilter_apply
    implicit none

    class(AtmDynDGMDriver_trcadv3d), intent(inout) :: this
    class(MeshBase3D), intent(in), target :: mesh3D
    class(ModelVarManager), intent(inout) :: TRC_VARS
    class(ModelVarManager), intent(inout) :: PROG_VARS
    class(ModelVarManager), intent(inout) :: AUX_VARS
    class(ModelVarManager), intent(inout) :: PHYTENDS
    class(ElementOperationBase3D), intent(in) :: element_operation
    type(SparseMat), intent(in) :: Dx, Dy, Dz
    type(SparseMat), intent(in) :: Sx, Sy, Sz
    type(SparseMat), intent(in) :: Lift
    class(AtmDynDGMDriver_nonhydro3d), intent(inout) :: dyn_driver

    integer :: rkstage
    integer :: tintbuf_ind
    real(RP) :: dt
    real(RP) :: dttmp_trc

    class(LocalMesh3D), pointer :: lcmesh3D
    integer :: n
    integer :: ke

    class(MeshField3D), pointer :: DDENS, MOMX, MOMY, MOMZ, THERM
    class(MeshField3D), pointer :: DENS_hyd, PRES_hyd, Rtot, CVtot, CPtot, PRES
    class(MeshField3D), pointer :: QTRC, RHOQ_tp

    class(MeshField3D), pointer :: QTRC_tmp, DDENS_TRC, DDENS0_TRC
    class(MeshField3D), pointer :: MFLX_x_tavg, MFLX_y_tavg, MFLX_z_tavg

    integer :: iq, iqa
    type(MeshField3DPtr) :: QTRC_list(QA), RHOQ_tp_list(QA)
    logical :: is_diag_split
    real(RP) :: dt_diag
    real(RP), allocatable :: rhoq_save(:,:)
    !-----------------------------------------------------------------------------
    
    !-- prepairation

    if ( this%diag_qv_flag .and. this%diag_qv_iq < 0 ) then
      do iq = 1, QA
        if ( trim(TRACER_NAME(iq)) == 'QV' ) this%diag_qv_iq = iq
      end do
      if ( this%diag_qv_iq < 0 ) then
        LOG_ERROR("AtmDynDGMDriver_trcadv3d_update",*) 'QV is not found in the tracers, although the diagnostics of QV is requested.'
        call PRC_abort
      end if
    end if

    call PROF_rapstart( 'ATM_DYN_trc_update_pre', 2)
    call PROG_VARS%Get3D(DENS_VID , DDENS)
    call PROG_VARS%Get3D(THERM_VID, THERM)

    call AUX_VARS%Get3D( PRESHYD_VID, PRES_hyd )
    call AUX_VARS%Get3D( DENSHYD_VID, DENS_hyd )
    call AUX_VARS%Get3D( PRES_VID, PRES )
    call AUX_VARS%Get3D( RTOT_VID, Rtot )
    call AUX_VARS%Get3D( CVTOT_VID, CVtot )
    call AUX_VARS%Get3D( CPTOT_VID, CPtot )

    call this%TRCVAR3D_manager%Get3D( TRCVARS3D_TRCADV_ID, QTRC_tmp )
    call this%TRCVAR3D_manager%Get3D(  TRCVARS3D_DENS_ID,  DDENS_TRC )
    call this%TRCVAR3D_manager%Get3D( TRCVARS3D_DENS0_ID, DDENS0_TRC )

    call this%AUXTRC_FLUX_VAR3D_manager%Get3D( MASSFLX_Z_ID, MFLX_z_tavg )
    call this%AUXTRC_FLUX_VAR3D_manager%Get3D( MASSFLX_X_ID, MFLX_x_tavg )
    call this%AUXTRC_FLUX_VAR3D_manager%Get3D( MASSFLX_Y_ID, MFLX_y_tavg )

    if ( this%ONLY_TRACERADV_FLAG ) then
      call PROG_VARS%Get3D(MOMZ_VID , MOMZ)
      call PROG_VARS%Get3D(MOMX_VID , MOMX)
      call PROG_VARS%Get3D(MOMY_VID , MOMY)

      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)

        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          DDENS0_TRC %local(n)%val(:,ke) = DDENS%local(n)%val(:,ke) 
          DDENS_TRC  %local(n)%val(:,ke) = DDENS%local(n)%val(:,ke)
          MFLX_z_tavg%local(n)%val(:,ke) = MOMZ%local(n)%val(:,ke)
          MFLX_x_tavg%local(n)%val(:,ke) = MOMX%local(n)%val(:,ke)
          MFLX_y_tavg%local(n)%val(:,ke) = MOMY%local(n)%val(:,ke)
        end do
        call atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest( &
          this%alphaDensM%local(n)%face_val, this%alphaDensP%local(n)%face_val,            & ! (inout)
          DDENS%local(n)%val, MOMX%local(n)%val, MOMY%local(n)%val, MOMZ%local(n)%val,     & ! (in)
          DENS_hyd%local(n)%val,                                                           & ! (in)
          lcmesh3D%Gsqrt,                                                                  & ! (in)
          lcmesh3D%normal_fn(:,:,1), lcmesh3D%normal_fn(:,:,2), lcmesh3D%normal_fn(:,:,3), & ! (in)
          lcmesh3D%VMapM, lcmesh3D%VMapP, lcmesh3D, lcmesh3D%refElem3D                     ) ! (in)
      end do
    end if

    !* Exchange halo data of mass flux

    call PROF_rapstart( 'ATM_DYN_exchange_mflx', 3)
    call this%AUXTRC_FLUX_VAR3D_manager%MeshFieldComm_Exchange()
    call PROF_rapend( 'ATM_DYN_exchange_mflx', 3)

    call PROF_rapstart( 'ATM_DYN_applyBC_mflux', 3)
    do n=1, mesh3D%LOCAL_MESH_NUM
      lcmesh3D => mesh3D%lcmesh_list(n)

      call this%boundary_cond%ApplyBC_PROGVARS_lc( n, & ! (in)
        DDENS_TRC%local(n)%val(:,:), MFLX_x_tavg%local(n)%val, MFLX_y_tavg%local(n)%val, MFLX_z_tavg%local(n)%val, THERM%local(n)%val, & ! (inout)
        DENS_hyd%local(n)%val, PRES_hyd%local(n)%val,                                                                                  & ! (in)
        lcmesh3D%Gsqrt(:,:), lcmesh3D%GsqrtH(:,:), lcmesh3D%GIJ(:,:,1,1), lcmesh3D%GIJ(:,:,1,2), lcmesh3D%GIJ(:,:,2,2),                & ! (in)
        lcmesh3D%GI3(:,:,1), lcmesh3D%GI3(:,:,2),                                                                                      & ! (in)
        lcmesh3D%normal_fn(:,:,1), lcmesh3D%normal_fn(:,:,2), lcmesh3D%normal_fn(:,:,3),                                               & ! (in)
        lcmesh3D%vmapM, lcmesh3D%vmapP, lcmesh3D%vmapB, lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D   ) ! (in)
    end do
    call PROF_rapend( 'ATM_DYN_applyBC_mflux', 3)

    !* Quantities determined only by the mass flux (common to all the tracers and RK stages)
    do n=1, mesh3D%LOCAL_MESH_NUM
      lcmesh3D => mesh3D%lcmesh_list(n)
      call atm_dyn_dgm_trcadvect3d_heve_prep_massflux( &
        this%bnd_momflx_M%local(n)%face_val, this%bnd_momflx_P%local(n)%face_val,     & ! (out)
        this%bnd_JFscale%local(n)%face_val,                                           & ! (out)
        this%CFLX_x%local(n)%val, this%CFLX_y%local(n)%val, this%CFLX_z%local(n)%val, & ! (out)
        MFLX_x_tavg%local(n)%val, MFLX_y_tavg%local(n)%val, MFLX_z_tavg%local(n)%val, & ! (in)
        lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D  ) ! (in)
    end do

    call PROF_rapend( 'ATM_DYN_trc_update_pre', 2)

    !-- Tracer advection ------------------------------------------------

    call PROF_rapstart( 'ATM_DYN_trc_update', 2)

    if ( .not. this%is_setup_trcbuf ) call setup_trcbuf( this )

    dt = this%tint(1)%Get_deltime()

    if ( this%diag_qv_flag ) then ! rho*QV before the update (density at the beginning of the dynamical step)
      call TRC_VARS%Get3D( this%diag_qv_iq, QTRC )
      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)
        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          this%diag_qv_work%local(n)%val(:,ke) = &
            ( DENS_hyd%local(n)%val(:,ke) + DDENS0_TRC%local(n)%val(:,ke) ) * QTRC%local(n)%val(:,ke)
        end do
      end do
    end if

    !* Advected tracers
    !  The RK stages are advanced for all the advected tracers together,
    !  so that the halo data of the tracers and FCT coefficients are exchanged at once at each stage.

    do iqa = 1, this%QADV
      iq = this%adv_list(iqa)
      call TRC_VARS%Get3D( iq, QTRC_list(iqa)%ptr )
      call PHYTENDS%Get3D( PHYTEND_NUM1 + iq, RHOQ_tp_list(iqa)%ptr )

      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)

        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          this%QTRC_ADV(iqa)%local(n)%val(:,ke) = QTRC_list(iqa)%ptr%local(n)%val(:,ke)
        end do            
      end do
    end do

    if ( this%QADV > 0 ) then
      do rkstage=1, this%tint(1)%nstage

        call PROF_rapstart( 'ATM_DYN_exchange_trc', 3)
        call this%QTRCADV_manager%MeshFieldComm_Exchange()
        call PROF_rapend( 'ATM_DYN_exchange_trc', 3)

        do iqa = 1, this%QADV
          do n=1, mesh3D%LOCAL_MESH_NUM
            lcmesh3D => mesh3D%lcmesh_list(n)

            dt = this%tint(n)%Get_deltime()
            dttmp_trc = dt * this%tint(n)%coef_gam_ex(rkstage+1,rkstage) &
                         / this%tint(n)%coef_sig_ex(rkstage+1,rkstage)

            call atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef( &
              this%FCTCOEF_ADV(iqa)%local(n)%val,                                           & ! (out)
              this%bnd_numflux(iqa)%local(n)%face_val,                                      & ! (out)
              this%bnd_upw_sign(iqa)%local(n)%face_val,                                     & ! (out)
              this%QTRC_ADV(iqa)%local(n)%val,                                              & ! (in)
              this%bnd_momflx_M%local(n)%face_val, this%bnd_momflx_P%local(n)%face_val,     & ! (in)
              this%bnd_JFscale%local(n)%face_val,                                           & ! (in)
              RHOQ_tp_list(iqa)%ptr%local(n)%val,                                           & ! (in)
              this%alphaDensM%local(n)%face_val, this%alphaDensP%local(n)%face_val,         & ! (in)
              DENS_hyd%local(n)%val, DDENS_TRC%local(n)%val, DDENS0_TRC%local(n)%val,       & ! (in)
              this%tint(n)%coef_c_ex(rkstage), dttmp_trc,                                   & ! (in) 
              this%FaceIntMat,                                                              & ! (in)
              lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D, & ! (in)
              this%disable_limiter                                                          ) ! (in)
          end do
        end do

        call PROF_rapstart( 'ATM_DYN_exchange_trc', 3)
        call this%FCTCOEFADV_manager%MeshFieldComm_Exchange()
        call PROF_rapend( 'ATM_DYN_exchange_trc', 3)

        do iqa = 1, this%QADV
          iq = this%adv_list(iqa)
          is_diag_split = this%diag_qv_flag .and. this%diag_qv_split_flag .and. ( iq == this%diag_qv_iq )

          do n=1, mesh3D%LOCAL_MESH_NUM
            lcmesh3D => mesh3D%lcmesh_list(n)

            tintbuf_ind = this%tint(n)%tend_buf_indmap(rkstage)

            call PROF_rapstart( 'ATM_DYN_update_caltend_ex_trc', 3)  
            call atm_dyn_dgm_trcadvect3d_heve_cal_tend( &        
              this%tint(n)%tend_buf2D_ex(:,:,iq,tintbuf_ind),                               & ! (out)
              this%QTRC_ADV(iqa)%local(n)%val,                                              & ! (in)
              this%CFLX_x%local(n)%val, this%CFLX_y%local(n)%val, this%CFLX_z%local(n)%val, & ! (in) 
              this%bnd_numflux(iqa)%local(n)%face_val, this%bnd_momflx_M%local(n)%face_val, & ! (in)
              this%bnd_upw_sign(iqa)%local(n)%face_val,                                     & ! (in)
              this%FCTCOEF_ADV(iqa)%local(n)%val,                                           & ! (in)
              RHOQ_tp_list(iqa)%ptr%local(n)%val,                                           & ! (in)
              element_operation,                                                            & ! (in)
              lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D  ) ! (in)
            if ( is_diag_split ) then
              call diag_qv_split_stage( this, n, iqa, &
                this%tint(n)%tend_buf2D_ex(:,:,iq,tintbuf_ind), this%tint(n)%coef_b_ex(rkstage), & ! (in)
                RHOQ_tp_list(iqa)%ptr%local(n)%val, element_operation, lcmesh3D                  ) ! (in)
            end if
            call PROF_rapend( 'ATM_DYN_update_caltend_ex_trc', 3)

            call PROF_rapstart( 'ATM_DYN_update_advance_trc', 3)                
            call this%tint(n)%Advance_trcvar( &
              rkstage, this%QTRC_ADV(iqa)%local(n)%val, iq,                          &
              1, lcmesh3D%refElem%Np, lcmesh3D%NeS, lcmesh3D%NeE,                    &
              DDENS_TRC%local(n)%val, DDENS0_TRC%local(n)%val, DENS_hyd%local(n)%val ) 
            call PROF_rapend( 'ATM_DYN_update_advance_trc', 3)

            if ( rkstage == this%tint(1)%nstage .and. this%MODALFILTER_FLAG ) then
              if ( is_diag_split ) then ! rho*QV before the modal filter
                allocate( rhoq_save(lcmesh3D%refElem3D%Np,lcmesh3D%NeA) )
                !$omp parallel do
                do ke=lcmesh3D%NeS, lcmesh3D%NeE
                  rhoq_save(:,ke) = ( DENS_hyd%local(n)%val(:,ke) + DDENS_TRC%local(n)%val(:,ke) ) &
                                  * this%QTRC_ADV(iqa)%local(n)%val(:,ke)
                end do
              end if
              call PROF_rapstart( 'ATM_DYN_update_qtrc_modalfilter', 3)
              call atm_dyn_dgm_tracer_modalfilter_apply( &
                this%QTRC_ADV(iqa)%local(n)%val,                                   & ! (inout)
                DENS_hyd%local(n)%val, DDENS_TRC%local(n)%val, DDENS%local(n)%val, & ! (in)
                lcmesh3D, lcmesh3D%refElem3D, element_operation                    ) ! (in)
              call PROF_rapend( 'ATM_DYN_update_qtrc_modalfilter', 3)
              if ( is_diag_split ) then ! (rho*QV after - before the modal filter) / dt
                dt_diag = this%tint(n)%Get_deltime()
                !$omp parallel do
                do ke=lcmesh3D%NeS, lcmesh3D%NeE
                  this%diag_qv_mfilter%local(n)%val(:,ke) = this%diag_qv_mfilter%local(n)%val(:,ke) &
                    + ( ( DENS_hyd%local(n)%val(:,ke) + DDENS_TRC%local(n)%val(:,ke) )               &
                        * this%QTRC_ADV(iqa)%local(n)%val(:,ke) - rhoq_save(:,ke) ) / dt_diag
                end do
                deallocate( rhoq_save )
              end if
            end if

            if (  rkstage == this%tint(1)%nstage &
            .and. this%ONLY_TRACERADV_FLAG       &            
            .and. ( .not. this%disable_limiter ) ) then

              call PROF_rapstart( 'ATM_DYN_update_trc_TMAR', 3)             
              call atm_dyn_dgm_trcadvect3d_TMAR( &
                this%QTRC_ADV(iqa)%local(n)%val,                                             & ! (inout)
                DENS_hyd%local(n)%val, DDENS_TRC%local(n)%val,                               & ! (in)
                lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D ) ! (in)
              call PROF_rapend( 'ATM_DYN_update_trc_TMAR', 3)  
            end if

          end do
        end do
      end do ! end for RK loop
    end if

    do iqa = 1, this%QADV
      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)
        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          QTRC_list(iqa)%ptr%local(n)%val(:,ke) = ( DENS_hyd%local(n)%val(:,ke) + DDENS_TRC%local(n)%val(:,ke) ) &
                                                / ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) )     &
                                                * this%QTRC_ADV(iqa)%local(n)%val(:,ke)
        end do            
      end do
    end do

    !* Tracers which are not advected (only the tendencies with the physics are applied)

    do iq = 1, QA
      if ( TRACER_ADVC(iq) ) cycle
    
      call TRC_VARS%Get3D( iq, QTRC )
      call PHYTENDS%Get3D( PHYTEND_NUM1 + iq, RHOQ_tp )

      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)

        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          QTRC_tmp%local(n)%val(:,ke) = QTRC%local(n)%val(:,ke)
        end do            
      end do

      do rkstage=1, this%tint(1)%nstage
        do n=1, mesh3D%LOCAL_MESH_NUM
          lcmesh3D => mesh3D%lcmesh_list(n)

          tintbuf_ind = this%tint(n)%tend_buf_indmap(rkstage)

          call PROF_rapstart( 'ATM_DYN_update_caltend_ex_trc', 3)  
          !$omp parallel do
          do ke=lcmesh3D%NeS, lcmesh3D%NeE
            this%tint(n)%tend_buf2D_ex(:,ke,iq,tintbuf_ind) = RHOQ_tp%local(n)%val(:,ke)
          end do
          call PROF_rapend( 'ATM_DYN_update_caltend_ex_trc', 3)

          call PROF_rapstart( 'ATM_DYN_update_advance_trc', 3)                
          call this%tint(n)%Advance_trcvar( &
            rkstage, QTRC_tmp%local(n)%val, iq,                                    &
            1, lcmesh3D%refElem%Np, lcmesh3D%NeS, lcmesh3D%NeE,                    &
            DDENS_TRC%local(n)%val, DDENS0_TRC%local(n)%val, DENS_hyd%local(n)%val ) 
          call PROF_rapend( 'ATM_DYN_update_advance_trc', 3)

          if ( rkstage == this%tint(1)%nstage .and. this%MODALFILTER_FLAG ) then
            call PROF_rapstart( 'ATM_DYN_update_qtrc_modalfilter', 3)
            call atm_dyn_dgm_tracer_modalfilter_apply( &
              QTRC_tmp%local(n)%val,                                             & ! (inout)
              DENS_hyd%local(n)%val, DDENS_TRC%local(n)%val, DDENS%local(n)%val, & ! (in)
              lcmesh3D, lcmesh3D%refElem3D, element_operation                    ) ! (in)
            call PROF_rapend( 'ATM_DYN_update_qtrc_modalfilter', 3)
          end if
        end do
      end do ! end for RK loop

      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)
        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          QTRC%local(n)%val(:,ke) = ( DENS_hyd%local(n)%val(:,ke) + DDENS_TRC%local(n)%val(:,ke) ) &
                                  / ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) )     &
                                  * QTRC_tmp%local(n)%val(:,ke)
        end do            
      end do

    end do ! end do for iq

    if ( this%diag_qv_flag ) then ! (rho*QV after - before) / dt - physics tendency
      call TRC_VARS%Get3D( this%diag_qv_iq, QTRC )
      call PHYTENDS%Get3D( PHYTEND_NUM1 + this%diag_qv_iq, RHOQ_tp )
      do n=1, mesh3D%LOCAL_MESH_NUM
        lcmesh3D => mesh3D%lcmesh_list(n)
        dt_diag = this%tint(n)%Get_deltime()
        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          this%diag_qv_adv%local(n)%val(:,ke) = this%diag_qv_adv%local(n)%val(:,ke)                     &
            + ( ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) ) * QTRC%local(n)%val(:,ke)   &
                - this%diag_qv_work%local(n)%val(:,ke) ) / dt_diag                                      &
            - RHOQ_tp%local(n)%val(:,ke)
          this%diag_qv_phys%local(n)%val(:,ke) = this%diag_qv_phys%local(n)%val(:,ke) &
            + RHOQ_tp%local(n)%val(:,ke)
        end do
      end do
    end if

    ! Update pressure
    call update_pressure_specific_heat( PRES, Rtot, CVtot, CPtot, & ! (inout)
      TRC_VARS, PROG_VARS, AUX_VARS, dyn_driver, mesh3D           ) ! (in)

    ! Negative fixer
    if (         .not. this%disable_limiter       & 
         .and. ( .not. this%ONLY_TRACERADV_FLAG ) ) then

      if ( this%diag_qv_flag ) then ! rho*QV before the negative fixer
        call TRC_VARS%Get3D( this%diag_qv_iq, QTRC )
        do n=1, mesh3D%LOCAL_MESH_NUM
          lcmesh3D => mesh3D%lcmesh_list(n)
          !$omp parallel do
          do ke=lcmesh3D%NeS, lcmesh3D%NeE
            this%diag_qv_work%local(n)%val(:,ke) = &
              ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) ) * QTRC%local(n)%val(:,ke)
            this%diag_rhot_work%local(n)%val(:,ke) = THERM%local(n)%val(:,ke)
          end do
        end do
      end if

      call PROF_rapstart( 'ATM_DYN_trc_negative_fixer', 2)          
      call fix_negative_val( &
        TRC_VARS, DDENS, THERM, PRES, CVtot, CPtot, Rtot,               & ! (inout)
        DENS_hyd, PRES_hyd, dt, mesh3D, dyn_driver%Is_THERMVAR_RHOT(),  & ! (in)
        this%negfix_pe_uniform, this%negfix_add_enthalpy,               & ! (in)
        this%negfix_column                                              ) ! (in)
      call PROF_rapend( 'ATM_DYN_trc_negative_fixer', 2)

      if ( this%diag_qv_flag ) then ! (rho*QV after - before the negative fixer) / dt
        do n=1, mesh3D%LOCAL_MESH_NUM
          lcmesh3D => mesh3D%lcmesh_list(n)
          dt_diag = this%tint(n)%Get_deltime()
          !$omp parallel do
          do ke=lcmesh3D%NeS, lcmesh3D%NeE
            this%diag_qv_negfix%local(n)%val(:,ke) = this%diag_qv_negfix%local(n)%val(:,ke)               &
              + ( ( DENS_hyd%local(n)%val(:,ke) + DDENS%local(n)%val(:,ke) ) * QTRC%local(n)%val(:,ke)   &
                  - this%diag_qv_work%local(n)%val(:,ke) ) / dt_diag
            this%diag_rhot_negfix%local(n)%val(:,ke) = this%diag_rhot_negfix%local(n)%val(:,ke) &
              + ( THERM%local(n)%val(:,ke) - this%diag_rhot_work%local(n)%val(:,ke) ) / dt_diag
          end do
        end do
      end if
    end if

    if ( this%diag_qv_flag ) this%diag_qv_count = this%diag_qv_count + 1

    call PROF_rapend( 'ATM_DYN_trc_update', 2)

    return
  end subroutine AtmDynDGMDriver_trcadv3d_update

!> Set up the work variables of the advected tracers and the temporal integrator for all the tracers
!!
!! This is called at the first call of Update, because the tracers are registered
!! after the initialization of this object.
!OCL SERIAL
  subroutine setup_trcbuf( this )
    use scale_tracer, only: &
      TRACER_ADVC, TRACER_NAME
    use scale_localmeshfield_base, only: LOCAL_MESHFIELD_TYPE_NODES_FACEVAL
    implicit none
    class(AtmDynDGMDriver_trcadv3d), intent(inout) :: this

    class(MeshBase3D), pointer :: mesh3D
    class(LocalMesh3D), pointer :: lcmesh3D
    type(VariableInfo) :: vinfo
    integer :: iq, iqa
    integer :: n
    !-----------------------------------------------------------------------------

    mesh3D => this%model_mesh3D%ptr_mesh

    this%QADV = 0
    do iq=1, QA
      if ( TRACER_ADVC(iq) ) this%QADV = this%QADV + 1
    end do
    allocate( this%adv_list(this%QADV) )
    iqa = 0
    do iq=1, QA
      if ( TRACER_ADVC(iq) ) then
        iqa = iqa + 1
        this%adv_list(iqa) = iq
      end if
    end do

    allocate( this%QTRC_ADV(this%QADV), this%FCTCOEF_ADV(this%QADV) )
    allocate( this%bnd_numflux(this%QADV), this%bnd_upw_sign(this%QADV) )

    if ( this%QADV > 0 ) then
      call this%QTRCADV_manager%Init()
      call this%FCTCOEFADV_manager%Init()

      do iqa=1, this%QADV
        iq = this%adv_list(iqa)
        vinfo = VariableInfo( iqa, 'TRCADV_'//trim(TRACER_NAME(iq)), '', '1', 3, 'XYZ', '' )
        call this%QTRCADV_manager%Regist( &
          vinfo, mesh3D, this%QTRC_ADV(iqa), .false., fill_zero=.true. )

        vinfo = VariableInfo( iqa, 'FCTCOEF_'//trim(TRACER_NAME(iq)), '', '1', 3, 'XYZ', '' )
        call this%FCTCOEFADV_manager%Regist( &
          vinfo, mesh3D, this%FCTCOEF_ADV(iqa), .false., fill_zero=.true. )

        call this%bnd_numflux(iqa) %Init( "bnd_numflux",  "", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
        call this%bnd_upw_sign(iqa)%Init( "bnd_upw_sign", "", mesh3D, LOCAL_MESHFIELD_TYPE_NODES_FACEVAL )
      end do

      call this%model_mesh3D%Create_communicator( &
        this%QADV, 0, 0,                      & ! (in) 
        this%QTRCADV_manager,                 & ! (in)
        this%QTRC_ADV(:),                     & ! (in)
        this%QTRCADV_commid                   ) ! (out)

      call this%model_mesh3D%Create_communicator( &
        this%QADV, 0, 0,                      & ! (in) 
        this%FCTCOEFADV_manager,              & ! (in)
        this%FCTCOEF_ADV(:),                  & ! (in)
        this%FCTCOEFADV_commid                ) ! (out)
    end if

    !- The temporal integrator is set up again for all the tracers (variable index = tracer index)
    do n=1, mesh3D%LOCAL_MESH_NUM
      lcmesh3D => mesh3D%lcmesh_list(n)
      call this%tint(n)%Final()
      call this%tint(n)%Init( this%tint_type_name, this%dtsec, max(QA,1), 2, &
        (/ lcmesh3D%refElem%Np, lcmesh3D%NeA /) )
    end do

    LOG_INFO("AtmDynDGMDriver_trcadv3d_setup_trcbuf",*) 'Number of the advected tracers: ', this%QADV, ' / ', QA

    this%is_setup_trcbuf = .true.
    return
  end subroutine setup_trcbuf

!OCL SERIAL
  subroutine AtmDynDGMDriver_trcadv3d_Final( this )
    implicit none

    class(AtmDynDGMDriver_trcadv3d), intent(inout) :: this

    integer :: iq
    !-----------------------------------------------------------------------------

    call atm_dyn_dgm_trcadvect3d_heve_Final()

    if ( this%diag_qv_flag ) then
      call this%diag_qv_adv   %Final()
      call this%diag_qv_negfix%Final()
      call this%diag_qv_phys  %Final()
      call this%diag_qv_work  %Final()
      call this%diag_rhot_negfix%Final()
      call this%diag_rhot_work  %Final()
      if ( this%diag_qv_split_flag ) then
        call this%diag_qv_rkadv  %Final()
        call this%diag_qv_fct    %Final()
        call this%diag_qv_dissh  %Final()
        call this%diag_qv_dissv  %Final()
        call this%diag_qv_mfilter%Final()
      end if
    end if

    nullify( this%boundary_cond )
    
    call this%TRCVAR3D_manager%Final()
    deallocate( this%TRCVARS3D )

    if ( this%is_setup_trcbuf ) then
      if ( this%QADV > 0 ) then
        call this%QTRCADV_manager%Final()
        call this%FCTCOEFADV_manager%Final()
        do iq=1, this%QADV
          call this%bnd_numflux(iq)%Final()
          call this%bnd_upw_sign(iq)%Final()
        end do
      end if
      deallocate( this%QTRC_ADV, this%FCTCOEF_ADV, this%bnd_numflux, this%bnd_upw_sign, this%adv_list )
    end if
    nullify( this%model_mesh3D )

    call this%AUXTRC_FLUX_VAR3D_manager%Final()
    deallocate( this%AUXTRC_FLUX_VARS3D )

    call this%alphaDensM%Final()
    call this%alphaDensP%Final()
    call this%bnd_momflx_M%Final()
    call this%bnd_momflx_P%Final()
    call this%bnd_JFscale%Final()
    call this%CFLX_x%Final()
    call this%CFLX_y%Final()
    call this%CFLX_z%Final()

    if ( this%MODALFILTER_FLAG ) then
      call this%modal_filter_3d%Final()
    end if
    
    call this%FaceIntMat%Final()
    call AtmDynDGMDriver_base3D_Final( this )   

    return
  end subroutine AtmDynDGMDriver_trcadv3d_Final

!-- private
!> Accumulate the split of the advection tendency of rho*QV at one RK stage (see diag_qv_split_flag)
!!
!! This must be called after the numerical flux of the stage is calculated and before the tracer is advanced.
!OCL SERIAL
  subroutine diag_qv_split_stage( this, n, iqa, &
    tend, b_rk, RHOQ_tp, element_operation, lcmesh3D )
    implicit none
    class(AtmDynDGMDriver_trcadv3d), intent(inout) :: this
    integer, intent(in) :: n
    integer, intent(in) :: iqa !< Index of QV in the advected tracers
    class(LocalMesh3D), intent(in) :: lcmesh3D
    real(RP), intent(in) :: tend(lcmesh3D%refElem3D%Np,lcmesh3D%NeA)    !< tendency of the stage (with fct_coef)
    real(RP), intent(in) :: b_rk                                        !< Butcher weight b of the stage
    real(RP), intent(in) :: RHOQ_tp(lcmesh3D%refElem3D%Np,lcmesh3D%NeA)
    class(ElementOperationBase3D), intent(in) :: element_operation

    real(RP), allocatable :: fct_one(:,:), t1(:,:), t2(:,:), alphM(:,:), alphP(:,:)
    real(RP), allocatable :: fct_dummy(:,:), numflux(:,:), upw_sign(:,:)
    integer :: Np, NfpTot, nfh, ke
    !-----------------------------------------------------------------------------

    Np = lcmesh3D%refElem3D%Np
    NfpTot = lcmesh3D%refElem3D%NfpTot
    nfh = lcmesh3D%refElem3D%Nfaces_h * lcmesh3D%refElem3D%Nfp_h

    allocate( fct_one(Np,lcmesh3D%NeA), t1(Np,lcmesh3D%NeA), t2(Np,lcmesh3D%NeA) )
    allocate( alphM(NfpTot,lcmesh3D%Ne), alphP(NfpTot,lcmesh3D%Ne) )
    allocate( fct_dummy(Np,lcmesh3D%NeA), numflux(NfpTot,lcmesh3D%Ne), upw_sign(NfpTot,lcmesh3D%Ne) )
    fct_one(:,:) = 1.0_RP
    t1(:,:) = 0.0_RP; t2(:,:) = 0.0_RP

    associate( aM => this%alphaDensM%local(n)%face_val, aP => this%alphaDensP%local(n)%face_val, &
               QTRC_ => this%QTRC_ADV(iqa)%local(n)%val, momM => this%bnd_momflx_M%local(n)%face_val,     &
               CFLX_x => this%CFLX_x%local(n)%val, CFLX_y => this%CFLX_y%local(n)%val,                    &
               CFLX_z => this%CFLX_z%local(n)%val, lm2D => lcmesh3D%lcmesh2D )

    ! without the FCT limiter
    call atm_dyn_dgm_trcadvect3d_heve_cal_tend( t1, &
      QTRC_, CFLX_x, CFLX_y, CFLX_z, this%bnd_numflux(iqa)%local(n)%face_val, momM,  &
      this%bnd_upw_sign(iqa)%local(n)%face_val, fct_one, RHOQ_tp, element_operation, &
      lcmesh3D, lcmesh3D%refElem3D, lm2D, lm2D%refElem2D )
    !$omp parallel do
    do ke=lcmesh3D%NeS, lcmesh3D%NeE
      this%diag_qv_rkadv%local(n)%val(:,ke) = this%diag_qv_rkadv%local(n)%val(:,ke) &
                                            + b_rk * ( tend(:,ke) - RHOQ_tp(:,ke) )
      this%diag_qv_fct  %local(n)%val(:,ke) = this%diag_qv_fct  %local(n)%val(:,ke) &
                                            + b_rk * ( tend(:,ke) - t1(:,ke) )
    end do

    ! without the dissipation at the horizontal faces
    alphM(:,:) = aM(:,1:lcmesh3D%Ne); alphP(:,:) = aP(:,1:lcmesh3D%Ne)
    alphM(1:nfh,:) = 0.0_RP; alphP(1:nfh,:) = 0.0_RP
    call cal_tend_nofct( t2 )
    !$omp parallel do
    do ke=lcmesh3D%NeS, lcmesh3D%NeE
      this%diag_qv_dissh%local(n)%val(:,ke) = this%diag_qv_dissh%local(n)%val(:,ke) &
                                            + b_rk * ( t1(:,ke) - t2(:,ke) )
    end do

    ! without the dissipation at the vertical faces
    alphM(:,:) = aM(:,1:lcmesh3D%Ne); alphP(:,:) = aP(:,1:lcmesh3D%Ne)
    alphM(nfh+1:NfpTot,:) = 0.0_RP; alphP(nfh+1:NfpTot,:) = 0.0_RP
    call cal_tend_nofct( t2 )
    !$omp parallel do
    do ke=lcmesh3D%NeS, lcmesh3D%NeE
      this%diag_qv_dissv%local(n)%val(:,ke) = this%diag_qv_dissv%local(n)%val(:,ke) &
                                            + b_rk * ( t1(:,ke) - t2(:,ke) )
    end do

    end associate
    deallocate( fct_one, t1, t2, alphM, alphP )
    deallocate( fct_dummy, numflux, upw_sign )

    return
  contains
    !> Tendency without the FCT limiter for the coefficients of the dissipation alphM and alphP
    subroutine cal_tend_nofct( tend_ )
      real(RP), intent(inout) :: tend_(Np,lcmesh3D%NeA)
      !------------------
      ! Only the numerical flux is needed: the density and time step are not referred to if the limiter is disabled.
      call atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef( &
        fct_dummy, numflux, upw_sign,                                                      & ! (out)
        this%QTRC_ADV(iqa)%local(n)%val, this%bnd_momflx_M%local(n)%face_val,              & ! (in)
        this%bnd_momflx_P%local(n)%face_val, this%bnd_JFscale%local(n)%face_val,           & ! (in)
        RHOQ_tp, alphM, alphP, fct_one, fct_one, fct_one, 0.0_RP, 1.0_RP, this%FaceIntMat, & ! (in)
        lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D,      & ! (in)
        disable_limiter=.true.                                                             ) ! (in)
      call atm_dyn_dgm_trcadvect3d_heve_cal_tend( tend_, &
        this%QTRC_ADV(iqa)%local(n)%val,                                                 & ! (in)
        this%CFLX_x%local(n)%val, this%CFLX_y%local(n)%val, this%CFLX_z%local(n)%val,    & ! (in)
        numflux, this%bnd_momflx_M%local(n)%face_val, upw_sign, fct_one, RHOQ_tp,        & ! (in)
        element_operation,                                                               & ! (in)
        lcmesh3D, lcmesh3D%refElem3D, lcmesh3D%lcmesh2D, lcmesh3D%lcmesh2D%refElem2D     ) ! (in)
      return
    end subroutine cal_tend_nofct
  end subroutine diag_qv_split_stage

!OCL SERIAL
  subroutine fix_negative_val( &
    TRC_VARS, DDENS, THERM, PRES, CVtot, CPtot, Rtot, & ! (inout)
    DENS_hyd, PRES_hyd, dt, mesh3D, IS_THERMVAR_RHOT, & ! (in)
    pe_uniform, add_enthalpy, column_fix              ) ! (in)
    use scale_atmos_hydrometeor, only: &
      QLA, QIA
    use scale_atm_phy_cloud_dgm_common, only: &
      atm_phy_cloud_dgm_common_negative_fixer
    implicit none
    class(ModelVarManager), intent(inout) :: TRC_VARS
    class(MeshField3D), intent(inout) :: DDENS
    class(MeshField3D), intent(inout) :: THERM
    class(MeshField3D), intent(inout) :: PRES
    class(MeshField3D), intent(inout) :: CVtot
    class(MeshField3D), intent(inout) :: CPtot
    class(MeshField3D), intent(inout) :: Rtot
    class(MeshField3D), intent(inout) :: DENS_hyd
    class(MeshField3D), intent(inout) :: PRES_hyd
    real(RP), intent(in) :: dt
    class(MeshBase3D), intent(in), target :: mesh3D
    logical, intent(in) :: IS_THERMVAR_RHOT
    logical, intent(in) :: pe_uniform
    logical, intent(in) :: add_enthalpy
    logical, intent(in) :: column_fix

    class(LocalMesh3D), pointer :: lcmesh3D
    integer :: n

    integer :: iq

    integer :: trcid_list(QA)
    type(LocalMeshFieldBaseList) :: lc_qtrc(QA)
    !---------------------------------------------------------------

    do iq=1, QA 
      trcid_list(iq) = iq
    end do

    do n=1, mesh3D%LOCAL_MESH_NUM
      call TRC_VARS%GetLocalMeshFieldList( trcid_list, n, lc_qtrc )
      lcmesh3D => mesh3D%lcmesh_list(n)

      if ( IS_THERMVAR_RHOT ) then
        call atm_phy_cloud_dgm_common_negative_fixer( &
          lc_qtrc, DDENS%local(n)%val, PRES%local(n)%val,            & ! (inout)
          CVtot%local(n)%val, CPtot%local(n)%val, Rtot%local(n)%val, & ! (inout)
          DENS_hyd%local(n)%val, PRES_hyd%local(n)%val,              & ! (in)
          dt, lcmesh3D, lcmesh3D%refElem3D, QA, QLA, QIA,            & ! (in)
          DRHOT=THERM%local(n)%val, pe_uniform=pe_uniform,           & ! (inout)
          add_enthalpy=add_enthalpy, column_fix=column_fix           ) ! (in)
      else
        call atm_phy_cloud_dgm_common_negative_fixer( &
          lc_qtrc, DDENS%local(n)%val, PRES%local(n)%val,            & ! (inout)
          CVtot%local(n)%val, CPtot%local(n)%val, Rtot%local(n)%val, & ! (inout)
          DENS_hyd%local(n)%val, PRES_hyd%local(n)%val,              & ! (in)
          dt, lcmesh3D, lcmesh3D%refElem3D, QA, QLA, QIA,            & ! (in)
          pe_uniform=pe_uniform, add_enthalpy=add_enthalpy,          & ! (in)
          column_fix=column_fix                                      ) ! (in)
      end if     
    end do

    return
  end subroutine fix_negative_val

  subroutine update_pressure_specific_heat( &
    PRES, Rtot, CVtot, CPtot,                         &
    TRC_VARS, PROG_VARS, AUX_VARS, dyn_driver, mesh3D )

    use scale_tracer, only: &
      TRACER_MASS, TRACER_R, TRACER_CV, TRACER_CP    
    use scale_atmos_thermodyn, only: &
      ATMOS_THERMODYN_specific_heat
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      atm_dyn_dgm_nonhydro3d_common_calc_pressure      
    implicit none

    class(MeshField3D), intent(inout) :: PRES
    class(MeshField3D), intent(inout) :: Rtot
    class(MeshField3D), intent(inout) :: CVtot
    class(MeshField3D), intent(inout) :: CPtot
    class(ModelVarManager), intent(inout) :: TRC_VARS
    class(ModelVarManager), intent(inout) :: PROG_VARS
    class(ModelVarManager), intent(inout) :: AUX_VARS
    class(AtmDynDGMDriver_nonhydro3d), intent(inout) :: dyn_driver
    class(MeshBase3D), intent(in), target :: mesh3D

    integer :: n
    integer :: ke
    integer :: iq

    class(LocalMesh3D), pointer :: lcmesh3D
    class(ElementBase3D), pointer :: elem3D

    real(RP), allocatable :: q_tmp(:,:)
    real(RP), allocatable :: qdry(:)

    integer :: trcid_list(QA)
    type(LocalMeshFieldBaseList) :: lc_qtrc(QA)
    !---------------------------------------------------------------

    do iq=1, QA 
      trcid_list(iq) = iq
    end do

    do n=1, mesh3D%LOCAL_MESH_NUM
      call TRC_VARS%GetLocalMeshFieldList( trcid_list, n, lc_qtrc )
      
      lcmesh3D => mesh3D%lcmesh_list(n)
      elem3D => lcmesh3D%refElem3D
      allocate( q_tmp(elem3D%Np,QA), qdry(elem3D%Np) )

      !$omp parallel do private(ke, iq, q_tmp, qdry)
      do ke = lcmesh3D%NeS, lcmesh3D%NeE
        do iq = 1, QA
          q_tmp(:,iq) = lc_qtrc(iq)%ptr%val(:,ke)
        end do
        call ATMOS_THERMODYN_specific_heat( &
          elem3D%Np, 1, elem3D%Np, QA,                                                      & ! (in)
          q_tmp(:,:), TRACER_MASS(:), TRACER_R(:), TRACER_CV(:), TRACER_CP(:),              & ! (in)
          qdry, Rtot%local(n)%val(:,ke), CVtot%local(n)%val(:,ke), CPtot%local(n)%val(:,ke) ) ! (out)
      end do
      deallocate(q_tmp, qdry)      
    end do

    call dyn_driver%calc_pressure( PRES, PROG_VARS, AUX_VARS )

    return
  end subroutine update_pressure_specific_heat

  !-- Setup modal filter
!OCL SERIAL
  subroutine setup_modalfilter( this, refElem3D, element_operation )
    use scale_element_line, only: LineElement
    implicit none

    class(AtmDynDGMDriver_trcadv3d), target, intent(inout) :: this
    class(HexahedralElement), target, intent(in) :: refElem3D
    class(ElementOperationBase3D), intent(inout) :: element_operation

    real(RP) :: MF_ETAC_h  = 2.0_RP/3.0_RP
    real(RP) :: MF_ALPHA_h = 36.0_RP
    integer  :: MF_ORDER_h = 16
    real(RP) :: MF_ETAC_v  = 2.0_RP/3.0_RP
    real(RP) :: MF_ALPHA_v = 36.0_RP
    integer  :: MF_ORDER_v = 16

    namelist /PARAM_ATMOS_DYN_TRACER_MODALFILTER/ &
      MF_ETAC_h, MF_ALPHA_h, MF_ORDER_h,   &
      MF_ETAC_v, MF_ALPHA_v, MF_ORDER_v    

    integer :: ierr

    type(LineElement) :: elemV1D
    !---------------------------------------------------------------

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_TRACER_MODALFILTER,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("ATMOS_DYN_TRCADV3D_setup_modalfilter",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
      LOG_ERROR("ATMOS_DYN_TRCADV3D_setup_modalfilter",*) 'Invalid names in namelist PARAM_ATMOS_DYN_TRACER_MODALFILTER. Check!'
      call PRC_abort
    endif

    LOG_NML(PARAM_ATMOS_DYN_TRACER_MODALFILTER)

    call this%modal_filter_3d%Init( &
        refElem3D,                           & ! (in)
        MF_ETAC_h, MF_ALPHA_h, MF_ORDER_h,   & ! (in)
        MF_ETAC_v, MF_ALPHA_v, MF_ORDER_v    ) ! (in)

    call element_operation%Setup_ModalFilter_tracer( &
      MF_ETAC_h, MF_ALPHA_h, MF_ORDER_h,   & ! (in)
      MF_ETAC_v, MF_ALPHA_v, MF_ORDER_v    ) ! (in)

    return
  end subroutine setup_modalfilter

end module scale_atm_dyn_dgm_driver_trcadv3d