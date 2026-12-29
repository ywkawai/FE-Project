!-------------------------------------------------------------------------------
!> module Atmosphere component
!!
!! @par Description
!!          Atmosphere component module
!!
!! @author Yuta Kawai, Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module mod_atmos_component
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_prc

  use scale_mesh_base, only: MeshBase
  use scale_mesh_base2d, only: MeshBase2D
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmesh_2d, only: LocalMesh2D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_localmeshfield_base, only: &
    LocalMeshFieldBase, LocalMeshFieldBaseList
  use scale_model_component, only: ModelComponent
  use scale_model_mesh_manager, only: ModelMesh3D

  use mod_atmos_mesh, only: AtmosMesh
  use mod_atmos_mesh_rm, only: AtmosMeshRM
  use mod_atmos_mesh_gm, only: AtmosMeshGM

  use mod_atmos_vars, only: &
    AtmosVars, AtmosVarsContainer, &
    ATM_VARS_CONTAINER_PRIMARY_ID

  use mod_atmos_dyn, only: AtmosDyn
  use mod_atmos_phy_sfc, only: AtmosPhySfc
  use mod_atmos_phy_tb , only: AtmosPhyTb
  use mod_atmos_phy_mp , only: AtmosPhyMp
  use mod_atmos_phy_mac, only: AtmosPhyMac
  use mod_atmos_phy_rd , only: AtmosPhyRd
  use mod_atmos_phy_cp , only: AtmosPhyCp
  use mod_atmos_phy_bl, only: AtmosPhyBl
  use mod_cpl_component, only: CouplerComponent

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !

  !> Derived type to manage atmospheric component
  type, extends(ModelComponent), public :: AtmosComponent
    type(AtmosVars) :: vars             !< Object to mange variables with atmospheric component

    character(len=H_SHORT) :: mesh_type !< Type name of mesh atmospheric component
    class(AtmosMesh), pointer :: mesh   !< Pointer of mesh atmospheric component
    type(AtmosMeshRM) :: mesh_rm        !< Object to manage mesh for the case of regional mode
    type(AtmosMeshGM) :: mesh_gm        !< Object to manage mesh for the case of global mode

    type(AtmosDyn) :: dyn_proc          !< Object to manage dynamical process
    type(AtmosPhySfc) :: phy_sfc_proc   !< Object to manage surface process
    type(AtmosPhyTb ) :: phy_tb_proc    !< Object to manage sub-grid scale turbulence process
    type(AtmosPhyMp ) :: phy_mp_proc    !< Object to manage cloud microphysics process
    type(AtmosPhyMac) :: phy_mac_proc   !< Object to manage cloud macrophysics process
    type(AtmosPhyRd ) :: phy_rd_proc    !< Object to manage radiation process
    type(AtmosPhyCp ) :: phy_cp_proc    !< Object to manage cumulus parameterization process
    type(AtmosPhyBl ) :: phy_bl_proc    !< Object to manage PBL turbulence parameterization process

    type(CouplerComponent), pointer :: coupler_ptr !< Pointer of coupler component
  contains
    procedure, public :: setup => Atmos_setup 
    procedure, public :: check_gpu_support => Atmos_check_gpu_support
    procedure, public :: setup_vars => Atmos_setup_vars  
    procedure, public :: set_coupler => Atmos_set_coupler  
    procedure, public :: calc_tendency => Atmos_calc_tendency
    procedure, public :: calc_tendency_from_sflux => Atmos_calc_tendency_from_sflux
    procedure, public :: update => Atmos_update
    procedure, public :: set_surface => Atmos_set_surface
    procedure, public :: get_surface => Atmos_get_surface
    procedure, public :: finalize => Atmos_finalize
  end type AtmosComponent

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  !-----------------------------------------------------------------------------
contains

  !> Setup an object to mange atmospheric component
!OCL SERIAL
  subroutine Atmos_setup( this )
    use scale_const, only: &
      UNDEF8 => CONST_UNDEF8
    
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_dry,   &
      ATMOS_HYDROMETEOR_regist    
    use scale_atmos_thermodyn, only: &
      ATMOS_THERMODYN_setup
    use scale_atmos_saturation, only: &
      ATMOS_SATURATION_setup

    use scale_file_history_meshfield, only: &
      FILE_HISTORY_meshfield_setup  
    use scale_time_manager, only: &
      TIME_manager_Regist_component

    implicit none
    
    class(AtmosComponent), intent(inout), target :: this

    logical :: ACTIVATE_FLAG = .true. !< Flag whether atmospheric component is activated

    real(DP) :: TIME_DT                             = UNDEF8  !< Timestep value of atmospheric component
    character(len=H_SHORT) :: TIME_DT_UNIT          = 'SEC'   !< Timestep unit of atmospheric component
    real(DP) :: TIME_DT_RESTART                     = UNDEF8  !< Timestep value when outputting restart file for atmospheric component
    character(len=H_SHORT) :: TIME_DT_RESTART_UNIT  = 'SEC'   !< Timestep unit when outputting restart file for atmospheric component

    logical :: ATMOS_DYN_DO     = .true.  !< Flag whether dynamics process is considered
    logical :: ATMOS_PHY_SF_DO  = .false. !< Flag whether surface process is considered
    logical :: ATMOS_PHY_TB_DO  = .false. !< Flag whether SGS turbulent process is considered
    logical :: ATMOS_PHY_MP_DO  = .false. !< Flag whether cloud microphysics process is considered
    logical :: ATMOS_PHY_MAC_DO = .false. !< Flag whether cloud macrophysics process is considered
    logical :: ATMOS_PHY_RD_DO  = .false. !< Flag whether radiation process is considered
    logical :: ATMOS_PHY_CP_DO  = .false. !< Flag whether cumulus parameterization process is considered
    logical :: ATMOS_PHY_BL_DO  = .false. !< Flag whether PBL turbulence parameterization process is considered
    character(len=H_SHORT) :: ATMOS_MESH_TYPE = 'REGIONAL'  !< Name of mesh type for atmospheric component ('REGIONAL' or 'GLOBAL')

    logical :: ATMOS_USE_QV    = .false. !< Flag whether QV is used although cloud microphysics is not considered


    namelist / PARAM_ATMOS / &
      ACTIVATE_FLAG,         &
      TIME_DT,               &
      TIME_DT_UNIT,          &
      TIME_DT_RESTART,       &
      TIME_DT_RESTART_UNIT,  &
      ATMOS_MESH_TYPE,       &
      ATMOS_DYN_DO,          &
      ATMOS_PHY_SF_DO,       &
      ATMOS_PHY_TB_DO,       &
      ATMOS_PHY_MP_DO,       &    
      ATMOS_PHY_MAC_DO,      &
      ATMOS_PHY_RD_DO,       &
      ATMOS_PHY_CP_DO,       &
      ATMOS_PHY_BL_DO,       &
      ATMOS_USE_QV
    
    integer :: ierr
    !--------------------------------------------------
    call PROF_rapstart( 'ATM_setup', 1)
    LOG_INFO('AtmosComponent_setup',*) 'Atmosphere model components '
    
    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("ATMOS_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
      LOG_ERROR("ATM_setup",*) 'Not appropriate names in namelist PARAM_ATMOS. Check!'
      call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS)

    !************************************************
    call this%ModelComponent_Init('ATMOS', ACTIVATE_FLAG )
    if ( .not. ACTIVATE_FLAG ) return

    !- Setup time manager

    call this%time_manager%Init( this%GetComponentName(), &
      TIME_DT, TIME_DT_UNIT,                              &
      TIME_DT_RESTART, TIME_DT_RESTART_UNIT               ) 
    
    call TIME_manager_Regist_component( this%time_manager )
    
    !- Setup mesh & file I/O for atmospheric component

    this%mesh_type = ATMOS_MESH_TYPE
    select case( this%mesh_type )
    case('REGIONAL')
      call this%mesh_rm%Init()
      call FILE_HISTORY_meshfield_setup( mesh3d_=this%mesh_rm%mesh )
      this%mesh => this%mesh_rm
    case('GLOBAL')
      call this%mesh_gm%Init()
      call FILE_HISTORY_meshfield_setup( meshCubedSphere3D_=this%mesh_gm%mesh )
      this%mesh => this%mesh_gm
    case default
      LOG_ERROR("ATM_setup",*) 'Unsupported type of mesh is specified. Check!', this%mesh_type
      call PRC_abort    
    end select
    
    !- setup common tools for atmospheric model

    call ATMOS_THERMODYN_setup
    call ATMOS_SATURATION_setup

    !- Setup each processes in atmospheric model ------------------------------------

    !- Setup the module for atmosphere / physics / surface
    call this%phy_sfc_proc%ModelComponentProc_Init( 'AtmosPhysSfc', ATMOS_PHY_SF_DO )
    call this%phy_sfc_proc%setup( this%mesh, this%time_manager )
    
    !- Setup the module for atmosphere / physics / cloud microphysics
    call this%phy_mp_proc%ModelComponentProc_Init( 'AtmosPhysMp', ATMOS_PHY_MP_DO )
    call this%phy_mp_proc%setup( this%mesh, this%time_manager )

    !- Setup the module for atmosphere / physics / cloud macrophysics
    call this%phy_mac_proc%ModelComponentProc_Init( 'AtmosPhysMac', ATMOS_PHY_MAC_DO )
    call this%phy_mac_proc%setup( this%mesh, this%time_manager )

    !-- Regist qv if needed
    if ( ATMOS_HYDROMETEOR_dry .and. ATMOS_USE_QV ) then
      LOG_INFO("ATMOS_setup",*) "Regist QV"
      call ATMOS_HYDROMETEOR_regist( 0, 0,                                 & ! (in)
        (/'QV'/),                                                          & ! (in)
        (/'Ratio of Water Vapor mass to total mass (Specific humidity)'/), & ! (in)
        (/'kg/kg'/),                                                       & ! (in)
        this%phy_mp_proc%vars%QS                                           ) ! (out)
      
      this%phy_mp_proc%vars%QA = 1
      this%phy_mp_proc%vars%QE = this%phy_mp_proc%vars%QS    
    end if

    !- Setup the module for atmosphere / dynamics 
    call this%dyn_proc%ModelComponentProc_Init( 'AtmosDyn', ATMOS_DYN_DO )
    call this%dyn_proc%setup( this%mesh, this%time_manager )

    !- Setup the module for atmosphere / physics / turbulence
    call this%phy_tb_proc%ModelComponentProc_Init( 'AtmosPhysTb', ATMOS_PHY_TB_DO )
    call this%phy_tb_proc%setup( this%mesh, this%time_manager )
    call this%phy_tb_proc%SetDynBC( this%dyn_proc%dyncore_driver%boundary_cond )

    !- Setup the module for atmosphere / physics / radiation
    call this%phy_rd_proc%ModelComponentProc_Init( 'AtmosPhysRd', ATMOS_PHY_RD_DO )
    call this%phy_rd_proc%setup( this%mesh, this%time_manager )

    !- Setup the module for atmosphere / physics / cumulus parameterization
    call this%phy_cp_proc%ModelComponentProc_Init( 'AtmosPhysCp', ATMOS_PHY_CP_DO )
    call this%phy_cp_proc%setup( this%mesh, this%time_manager )

    !- Setup the module for atmosphere / physics / PBL turbulence parameterization
    call this%phy_bl_proc%ModelComponentProc_Init( 'AtmosPhysBl', ATMOS_PHY_BL_DO )
    call this%phy_bl_proc%setup( this%mesh, this%time_manager )
    call this%phy_bl_proc%SetDynBC( this%dyn_proc%dyncore_driver%boundary_cond )

    !- Setup

    LOG_NEWLINE
    LOG_INFO('AtmosComponent_setup',*) 'Finish setup of each atmospheric component.'

    call PROF_rapend( 'ATM_setup', 1)

    return
  end subroutine Atmos_setup

  !> Stop with an error message if a feature which does not run on GPUs is used in an OpenACC build
  !!
  !! This is for the temporal integration, and must be called after all the tracers are registered.
  !! Without this check, some of the features abort without any message, and others give wrong results.
!OCL SERIAL
  subroutine Atmos_check_gpu_support( this )
#ifdef _OPENACC
    use scale_tracer, only: QA
#endif
    implicit none
    class(AtmosComponent), intent(in) :: this

#ifdef _OPENACC
    logical :: is_supported
#endif
    !----------------------------------------------------------

#ifdef _OPENACC
    if ( .not. this%IsActivated() ) return
    is_supported = .true.

    if ( this%dyn_proc%IsActivated() ) then
      if ( this%dyn_proc%EQS_TYPE /= 'NONE' .and. index( this%dyn_proc%EQS_TYPE, '_GPU' ) == 0 ) then
        call not_supported( 'EQS_TYPE = '//trim(this%dyn_proc%EQS_TYPE)//' (choose a type with _GPU)' )
      end if
      if ( this%dyn_proc%CALC_NUMDIFF_FLAG ) call not_supported( 'numerical diffusion (NUMDIFF_FLAG)' )
    end if
    if ( QA > 0 ) call not_supported( 'tracers, which include water vapor and hydrometeors' )

    if ( this%phy_sfc_proc%IsActivated() ) call not_supported( 'surface process (ATMOS_PHY_SF_DO)' )
    if ( this%phy_tb_proc %IsActivated() ) call not_supported( 'SGS turbulence (ATMOS_PHY_TB_DO)' )
    if ( this%phy_mp_proc %IsActivated() ) call not_supported( 'cloud microphysics (ATMOS_PHY_MP_DO)' )
    if ( this%phy_mac_proc%IsActivated() ) call not_supported( 'cloud macrophysics (ATMOS_PHY_MAC_DO)' )
    if ( this%phy_rd_proc %IsActivated() ) call not_supported( 'radiation (ATMOS_PHY_RD_DO)' )
    if ( this%phy_cp_proc %IsActivated() ) call not_supported( 'cumulus parameterization (ATMOS_PHY_CP_DO)' )
    if ( this%phy_bl_proc %IsActivated() ) call not_supported( 'PBL turbulence (ATMOS_PHY_BL_DO)' )

    if ( .not. is_supported ) then
      LOG_ERROR("ATM_check_gpu_support",*) 'The above features are not supported on GPUs yet.'
      LOG_ERROR_CONT(*) 'Turn them off, or build without SCALE_ENABLE_OPENACC to run on CPUs.'
      call PRC_abort
    end if
#endif
    return
#ifdef _OPENACC
  contains
    subroutine not_supported( feature )
      implicit none
      character(*), intent(in) :: feature
      !--------------------------------------------------------
      LOG_ERROR("ATM_check_gpu_support",*) 'Not supported on GPUs: ', feature
      is_supported = .false.
      return
    end subroutine not_supported
#endif
  end subroutine Atmos_check_gpu_support

  !> Setup variables with the atmospheric component
!OCL SERIAL
  subroutine Atmos_setup_vars( this )
    use mod_atmos_phy_sfc_vars, only: &
      SFCTEMP_ID => ATMOS_PHY_SF_SVAR_TEMP_ID, &
      SFC_ALB_ID => ATMOS_PHY_SF_SVAR_ALB_ID
    implicit none
    class(AtmosComponent), intent(inout) :: this
    !----------------------------------------------------------

    call PROF_rapstart( 'ATM_setup_vars', 1)

    LOG_INFO('AtmosComponent_setup_vars',*) 'Atmosphere model components '

    call this%vars%Init( this%mesh )

    !- Cloud microphysics component
    if ( this%phy_mp_proc%IsActivated() ) then
      call this%phy_mp_proc%vars%Setup( this%mesh )
      call this%phy_mp_proc%Set_primary_atmvars_container( this%vars%container )

      call this%vars%Regist_physvar_manager( mp_AUXVARS2D_manager=this%phy_mp_proc%vars%auxvars2D_manager )
      call this%vars%Setup_container( this%phy_mp_proc%atm_var_container_typeid, this%mesh )
    end if
    !- Cloud macrophysics component
    if ( this%phy_mac_proc%IsActivated() ) then
      call this%phy_mac_proc%vars%Setup( this%mesh )

      call this%vars%Regist_physvar_manager( mac_AUXVARS2D_manager=this%phy_mac_proc%vars%auxvars2D_manager )
      call this%vars%Setup_container( this%phy_mac_proc%atm_var_container_typeid, this%mesh )
    end if
    !- Surface component
    if ( this%phy_sfc_proc%IsActivated() ) then
      call this%phy_sfc_proc%vars%Setup( this%mesh )
      call this%phy_sfc_proc%Set_primary_atmvars_container( this%vars%container )
      
      call this%vars%Setup_container( this%phy_sfc_proc%atm_var_container_typeid, this%mesh )
    end if
    !- Turbulence component
    if ( this%phy_tb_proc%IsActivated() ) then
      call this%phy_tb_proc%vars%Setup( this%mesh )
    end if
    !- Radiation component
    if ( this%phy_rd_proc%IsActivated() ) then
      if ( .not. this%phy_sfc_proc%IsActivated() ) then
        LOG_ERROR('ATM_setup_vars',*) 'ATMOS_PHY_RD_DO requires ATMOS_PHY_SF_DO to provide SFC_TEMP.'
        call PRC_abort
      end if
      call this%phy_rd_proc%vars%Setup( this%mesh )
      call this%phy_rd_proc%SetSfcVars( this%phy_sfc_proc%vars%SFC_VARS(SFCTEMP_ID), &
                                        this%phy_sfc_proc%vars%SFC_VARS(SFC_ALB_ID) )
    end if
    !- Cumulus parameterization component
    if ( this%phy_cp_proc%IsActivated() ) then
      call this%phy_cp_proc%vars%Setup( this%mesh )
      call this%vars%Regist_physvar_manager( cp_AUXVARS2D_manager=this%phy_cp_proc%vars%auxvars2D_manager )

      if ( this%phy_mp_proc%IsActivated() ) then
        call this%phy_mp_proc%Set_CP_tends_manager( this%phy_cp_proc%vars%tends_manager )
      end if
      if ( this%phy_mac_proc%IsActivated() ) then
        call this%phy_mac_proc%Set_CP_tends_manager( this%phy_cp_proc%vars%tends_manager )
      end if
    end if
    !- PBL component
    if ( this%phy_bl_proc%IsActivated() ) then
      call this%phy_bl_proc%vars%Setup( this%mesh )
    end if

    call PROF_rapend( 'ATM_setup_vars', 1)
    return
  end subroutine Atmos_setup_vars

  !> Set coupler component to the atmospheric component
!OCL SERIAL
  subroutine Atmos_set_coupler( this, coupler )
    implicit none
    class(AtmosComponent), intent(inout) :: this
    class(CouplerComponent), target, intent(inout) :: coupler
    !----------------------------------------------------------
    this%coupler_ptr => coupler

    if ( this%phy_sfc_proc%IsActivated() ) then
      call this%phy_sfc_proc%set_coupler_flag( coupler%IsActivated() )
    end if
    return
  end subroutine Atmos_set_coupler

  !> Calculate tendencies with the atmospheric component
!OCL SERIAL
  subroutine Atmos_calc_tendency( this, force )
    use scale_tracer, only: QA
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      PHYTEND_NUM1 => PHYTEND_NUM, &
      DENS_tp => PHYTEND_DENS_ID,  &
      MOMX_tp => PHYTEND_MOMX_ID,  &
      MOMY_tp => PHYTEND_MOMY_ID,  &
      MOMZ_tp => PHYTEND_MOMZ_ID,  &
      RHOT_tp =>  PHYTEND_RHOT_ID, &
      RHOH_p => PHYTEND_RHOH_ID    
    use mod_atmos_vars, only: &
      AtmosVars_GetLocalMeshPhyTends

    implicit none
    class(AtmosComponent), intent(inout) :: this
    logical, intent(in) :: force

    class(MeshBase), pointer :: mesh
    class(LocalMesh3D), pointer :: lcmesh
    type(LocalMeshFieldBaseList) :: tp_list(PHYTEND_NUM1)
    type(LocalMeshFieldBaseList) :: tp_qtrc(QA)

    integer :: tm_process_id
    logical :: is_update
    integer :: n
    integer :: v
    integer :: iq
    integer :: ke, p
    integer :: Np

    class(AtmosVarsContainer), pointer :: vars_primary_container
    class(AtmosVarsContainer), pointer :: vars_container
    
    !------------------------------------------------------------------
    
    call PROF_rapstart( 'ATM_tendency', 1)
    !LOG_INFO('AtmosComponent_calc_tendency',*)

    call this%mesh%GetModelMesh( mesh )
    call this%vars%Get_container( ATM_VARS_CONTAINER_PRIMARY_ID, & ! (in)
      vars_primary_container ) ! (out)
    
    !########## Get Surface Boundary from coupler ##########    
    call this%Get_surface()
    
    
    !########## calculate tendency ##########

    !* Exchange halo data ( for physics )
    call PROF_rapstart( 'ATM_exchange_prgv', 2)
    call this%vars%container%PROGVARS_manager%MeshFieldComm_Exchange()
    if ( QA > 0 ) call this%vars%container%QTRCVARS_manager%MeshFieldComm_Exchange()
    call PROF_rapend( 'ATM_exchange_prgv', 2)


    !- Reset tendencies of physics

    do n=1, mesh%LOCAL_MESH_NUM
      call AtmosVars_GetLocalMeshPhyTends( n, mesh, this%vars%container%PHYTENDS_manager , & ! (in)
        tp_list(DENS_tp)%ptr, tp_list(MOMX_tp)%ptr, tp_list(MOMY_tp)%ptr,                  & ! (out)
        tp_list(MOMZ_tp)%ptr, tp_list(RHOT_tp)%ptr, tp_list(RHOH_p )%ptr, tp_qtrc,         & ! (out)
        lcmesh                                                                             ) ! (out)

      Np = lcmesh%refElem%Np
#ifdef _OPENACC
      do v=1, PHYTEND_NUM1
        call reset_tend_gpu( tp_list(v)%ptr%val, Np, lcmesh%NeS, lcmesh%NeE )
      end do
      do iq=1, QA
        call reset_tend_gpu( tp_qtrc(iq)%ptr%val, Np, lcmesh%NeS, lcmesh%NeE )
      end do
#else
      !$omp parallel private(v,iq,ke)
      !$omp do collapse(2)
      do v=1, PHYTEND_NUM1
        do ke=lcmesh%NeS, lcmesh%NeE
          do p=1, Np
            tp_list(v)%ptr%val(p,ke) = 0.0_RP
          end do
        end do
      end do
      if ( QA > 0 ) then
        !$omp do collapse(2)
        do iq=1, QA
          do ke=lcmesh%NeS, lcmesh%NeE
            do p=1, Np
              tp_qtrc(iq)%ptr%val(p,ke) = 0.0_RP
            end do
          end do
        end do
        !$omp end do
      end if
      !$omp end parallel
#endif
    end do
    !$acc wait(1)

    !- Preprocessing for variables before calculating physics tendencies

    call PROF_rapstart('ATM_PreOptrForPhys', 1)
    call this%vars%PreprocOperationForPhys( this%dyn_proc%dyncore_driver )
    call PROF_rapend('ATM_PreOptrForPhys', 1)

    !- Cumulus parameterization

    if ( this%phy_cp_proc%IsActivated() ) then
      call PROF_rapstart('ATM_Cumulus', 1)
      tm_process_id = this%phy_cp_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( this%phy_cp_proc%atm_var_container_typeid, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_cp_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_Cumulus', 1)
    end if

    !- Cloud Microphysics

    if ( this%phy_mp_proc%IsActivated() ) then
      call PROF_rapstart('ATM_Microphysics', 1)
      tm_process_id = this%phy_mp_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( this%phy_mp_proc%atm_var_container_typeid, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_mp_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_Microphysics', 1)
    end if
    
    !- Cloud Macrophysics

    if ( this%phy_mac_proc%IsActivated() ) then
      call PROF_rapstart('ATM_Macrophysics', 1)
      tm_process_id = this%phy_mac_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( this%phy_mac_proc%atm_var_container_typeid, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_mac_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_Macrophysics', 1)
    end if

    !- Radiation

    if ( this%phy_rd_proc%IsActivated() ) then
      call PROF_rapstart('ATM_Radiation', 1)
      tm_process_id = this%phy_rd_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( this%phy_rd_proc%atm_var_container_typeid, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_rd_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_Radiation', 1)
    end if

    !- Turbulence

    if ( this%phy_tb_proc%IsActivated() ) then
      call PROF_rapstart('ATM_Turbulence', 1)
      tm_process_id = this%phy_tb_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( ATM_VARS_CONTAINER_PRIMARY_ID, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_tb_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_Turbulence', 1)
    end if


    if ( .not. this%coupler_ptr%IsActivated() ) then
    
      !- Surface flux
      
      if ( this%phy_sfc_proc%IsActivated() ) then
        call PROF_rapstart('ATM_SurfaceFlux', 1)
        tm_process_id = this%phy_sfc_proc%tm_process_id
        is_update = this%time_manager%Do_process(tm_process_id) .or. force

        call this%vars%Get_container( this%phy_sfc_proc%atm_var_container_typeid, & ! (in)
          vars_container ) ! (out)
        
        call this%phy_sfc_proc%calc_tendency( &
          this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
          vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
        call PROF_rapend('ATM_SurfaceFlux', 1)
      end if
      
      !- Planetary boundary layer

      if ( this%phy_bl_proc%IsActivated() ) then
        call PROF_rapstart('ATM_PBL', 1)
        tm_process_id = this%phy_bl_proc%tm_process_id
        is_update = this%time_manager%Do_process(tm_process_id) .or. force

        call this%vars%Get_container( this%phy_bl_proc%atm_var_container_typeid, & ! (in)
          vars_container ) ! (out)
        
        call this%phy_bl_proc%calc_tendency( &
          this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
          vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
        call PROF_rapend('ATM_PBL', 1)
      end if

    end if

    !* setup surface condition
    call this%set_surface( countup=.true. )

    call PROF_rapend( 'ATM_tendency', 1)
    return  
#ifdef _OPENACC
  contains
    !> Set zero to a tendency array of physics in the elements NeS_:NeE_ (GPU version)
    subroutine reset_tend_gpu( val, Np_, NeS_, NeE_ )
      implicit none
      real(RP), intent(inout) :: val(:,:)
      integer, intent(in) :: Np_, NeS_, NeE_

      integer :: ke_, p_
      !------------------------------------------------------------------
      !$acc parallel loop gang present(val) async(1)
      do ke_=NeS_, NeE_
        !$acc loop vector
        do p_=1, Np_
          val(p_,ke_) = 0.0_RP
        end do
      end do
      return
    end subroutine reset_tend_gpu
#endif
  end subroutine Atmos_calc_tendency

!> Calculate tendencies with surface flux based on surface quantities managed by coupler component
!OCL SERIAL
  subroutine Atmos_calc_tendency_from_sflux( this, force )
    use scale_tracer, only: QA
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      PHYTEND_NUM1 => PHYTEND_NUM, &
      DENS_tp => PHYTEND_DENS_ID,  &
      MOMX_tp => PHYTEND_MOMX_ID,  &
      MOMY_tp => PHYTEND_MOMY_ID,  &
      MOMZ_tp => PHYTEND_MOMZ_ID,  &
      RHOT_tp =>  PHYTEND_RHOT_ID, &
      RHOH_p => PHYTEND_RHOH_ID    
    use mod_atmos_vars, only: &
      AtmosVars_GetLocalMeshPhyTends

    implicit none
    class(AtmosComponent), intent(inout) :: this
    logical, intent(in) :: force

    integer :: tm_process_id
    logical :: is_update

    class(AtmosVarsContainer), pointer :: vars_primary_container
    class(AtmosVarsContainer), pointer :: vars_container
    !------------------------------------------------------------

    if ( .not. this%coupler_ptr%IsActivated() ) return

    call this%vars%Get_container( ATM_VARS_CONTAINER_PRIMARY_ID, & ! (in)
      vars_primary_container ) ! (out)

    !########## Get Surface Boundary from coupler ##########    
    call this%Get_surface()

    !- Surface flux
    
    if ( this%phy_sfc_proc%IsActivated() ) then
      call PROF_rapstart('ATM_SurfaceFlux', 1)
      tm_process_id = this%phy_sfc_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( this%phy_sfc_proc%atm_var_container_typeid, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_sfc_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_SurfaceFlux', 1)
    end if
    
    !- Planetary boundary layer

    if ( this%phy_bl_proc%IsActivated() ) then
      call PROF_rapstart('ATM_PBL', 1)
      tm_process_id = this%phy_bl_proc%tm_process_id
      is_update = this%time_manager%Do_process(tm_process_id) .or. force

      call this%vars%Get_container( this%phy_bl_proc%atm_var_container_typeid, & ! (in)
        vars_container ) ! (out)
      
      call this%phy_bl_proc%calc_tendency( &
        this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
        vars_container%AUXVARS_manager, vars_primary_container%PHYTENDS_manager, is_update   )
      call PROF_rapend('ATM_PBL', 1)
    end if
    return
  end subroutine Atmos_calc_tendency_from_sflux

  !> Update variables with the atmospheric component
!OCL SERIAL
  subroutine Atmos_update( this )
    implicit none
    class(AtmosComponent), intent(inout) :: this
    
    integer :: tm_process_id
    logical :: is_update
    integer :: inner_itr

    class(AtmosVarsContainer), pointer :: vars_container    
    !--------------------------------------------------
    call PROF_rapstart( 'ATM_update', 1)

    !########## Dynamics ########## 

    call this%vars%Get_container( ATM_VARS_CONTAINER_PRIMARY_ID, & ! (in)
      vars_container ) ! (out)
        
    if ( this%dyn_proc%IsActivated() ) then
      call PROF_rapstart('ATM_Dynamics', 1)
      tm_process_id = this%dyn_proc%tm_process_id
      is_update = this%time_manager%Do_process( tm_process_id )

      LOG_PROGRESS(*) 'atmosphere / dynamics'   
      do inner_itr=1, this%time_manager%Get_process_inner_itr_num( tm_process_id )
        call this%dyn_proc%update( &
          this%mesh, vars_container%PROGVARS_manager, vars_container%QTRCVARS_manager, &
          vars_container%AUXVARS_manager, vars_container%PHYTENDS_manager, is_update   )
      end do
      call PROF_rapend('ATM_Dynamics', 1)
    end if
    
    !########## Calculate diagnostic variables ##########  

    call vars_container%Calc_diagnostics()
    call vars_container%AUXVARS_manager%MeshFieldComm_Exchange()

    !########## Adjustment ##########
    ! Microphysics
    ! Aerosol
    ! Lightning

    !########## Reference State ###########

    !#### Check values #################################
    call this%vars%Check()

    call PROF_rapend('ATM_update', 1)
    return  
  end subroutine Atmos_update

  !> Set atmospheric quantites to coupler component
!OCL SERIAL
  subroutine Atmos_set_surface( this, countup )
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_dry, &
      I_QV    
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      PRGVAR_DDENS_ID, PRGVAR_MOMZ_ID, PRGVAR_MOMX_ID, PRGVAR_MOMY_ID, &
      AUXVAR_DENSHYDRO_ID, AUXVAR_Rtot_ID, AUXVAR_PRES_ID
    use mod_atmos_vars, only: &
      AtmosVars_GetLocalMeshSfcVar
    use mod_atmos_vars_container, only: &
      PREC_ENGI_ID => ATMOS_AUXVARS2D_PREC_ENGI_ID
    use mod_atmos_phy_mp_vars, only: &
      AtmosPhyMpVars_GetLocalMeshFields_sfcflx
    use mod_atmos_phy_mac_vars, only: &
      AtmosPhyMacVars_GetLocalMeshFields_sfcflx
    use mod_atmos_phy_cp_vars, only: &
      AtmosPhyCpVars_GetLocalMeshFields_sfcflx
    use mod_atmos_phy_rd_vars, only: &
      RD_SFLX_LW_dif_ID => ATMOS_PHY_RD_AUX2D_SFLX_LW_dn_ID, &
      RD_SFLX_SW_dir_ID => ATMOS_PHY_RD_AUX2D_SFLX_SW_dn_ID
    use mod_cpl_component, only: CouplerComponent
    implicit none
    class(AtmosComponent), intent(inout) :: this
    logical, intent(in) :: countup

    class(MeshBase), pointer :: mesh
    class(MeshBase2D), pointer :: mesh2D
    class(LocalMesh2D), pointer :: lcmesh
    integer :: n
    integer :: ke

    class(LocalMeshFieldBase), pointer :: PREC, PREC_ENGI
    class(LocalMeshFieldBase), pointer :: SFLX_rain_MP, SFLX_snow_MP, SFLX_ENGI_MP
    class(LocalMeshFieldBase), pointer :: SFLX_rain_CP, SFLX_snow_CP, SFLX_ENGI_CP
    class(LocalMeshFieldBase), pointer :: SFLX_rain_MAC, SFLX_snow_MAC, SFLX_ENGI_MAC

    integer :: iq
    !--------------------------------------------------

    call PROF_rapstart( 'ATM_sfc_exch', 1)

    call this%mesh%GetModelMesh( mesh )  
    select type(mesh)
    class is (MeshBase3D)
      call mesh%GetMesh2D( mesh2D )
    end select

    !- Sum up precipitation and energy fluxes from cloud microphysics and cumulus parameterization components

    do n=1, mesh2D%LOCAL_MESH_NUM
      call AtmosVars_GetLocalMeshSfcVar( n, &
        mesh2D, this%vars%container%AUXVARS2D_manager, & ! (in)
        PREC, PREC_ENGI, lcmesh                        ) ! (out)

      !$omp parallel do private(ke)
      do ke=lcmesh%NeS, lcmesh%NeE
        PREC     %val(:,ke) = 0.0_RP
        PREC_ENGI%val(:,ke) = 0.0_RP
      end do

      if ( this%phy_mp_proc%IsActivated() ) then
        call AtmosPhyMpVars_GetLocalMeshFields_sfcflx( n, &
          mesh2D, this%phy_mp_proc%vars%auxvars2D_manager, & ! (in)
          SFLX_rain_MP, SFLX_snow_MP, SFLX_ENGI_MP         ) ! (out)

        !$omp parallel do private(ke)
        do ke=lcmesh%NeS, lcmesh%NeE
          PREC     %val(:,ke) = PREC     %val(:,ke) + SFLX_rain_MP%val(:,ke) + SFLX_snow_MP%val(:,ke)
          PREC_ENGI%val(:,ke) = PREC_ENGI%val(:,ke) + SFLX_ENGI_MP%val(:,ke)
        end do
      end if

      if ( this%phy_mac_proc%IsActivated() ) then
        call AtmosPhyMacVars_GetLocalMeshFields_sfcflx( n, &
          mesh2D, this%phy_mac_proc%vars%auxvars2D_manager, & ! (in)
          SFLX_rain_MAC, SFLX_snow_MAC, SFLX_ENGI_MAC       ) ! (out)

        !$omp parallel do private(ke)
        do ke=lcmesh%NeS, lcmesh%NeE
          PREC     %val(:,ke) = PREC     %val(:,ke) + SFLX_rain_MAC%val(:,ke) + SFLX_snow_MAC%val(:,ke)
          PREC_ENGI%val(:,ke) = PREC_ENGI%val(:,ke) + SFLX_ENGI_MAC%val(:,ke)
        end do
      end if

      if ( this%phy_cp_proc%IsActivated() ) then
        call AtmosPhyCpVars_GetLocalMeshFields_sfcflx( n, &
          mesh2D, this%phy_cp_proc%vars%auxvars2D_manager, & ! (in)
          SFLX_rain_CP, SFLX_snow_CP, SFLX_ENGI_CP         ) ! (out)

        !$omp parallel do private(ke)
        do ke=lcmesh%NeS, lcmesh%NeE
          PREC     %val(:,ke) = PREC     %val(:,ke) + SFLX_rain_CP%val(:,ke) + SFLX_snow_CP%val(:,ke)
          PREC_ENGI%val(:,ke) = PREC_ENGI%val(:,ke) + SFLX_ENGI_CP%val(:,ke)
        end do
      end if
    end do

    if ( this%coupler_ptr%IsActivated() ) then
      if ( ATMOS_HYDROMETEOR_dry ) then
        iq = 0
      else
        iq = I_QV
      end if    
      call this%coupler_ptr%vars%PutAtm( &
        this%vars%container%PROG_VARS(PRGVAR_DDENS_ID),     &
        this%vars%container%PROG_VARS(PRGVAR_MOMZ_ID),      &
        this%vars%container%PROG_VARS(PRGVAR_MOMX_ID),      &
        this%vars%container%PROG_VARS(PRGVAR_MOMY_ID),      &
        this%vars%container%QTRC_VARS(iq),                  &
        this%vars%container%AUX_VARS(AUXVAR_PRES_ID),       &
        this%vars%container%AUX_VARS(AUXVAR_Rtot_ID),       &
        this%vars%container%AUX_VARS(AUXVAR_DENSHYDRO_ID),  &
        this%phy_rd_proc%vars%auxvars2D(RD_SFLX_SW_dir_ID), &
        this%phy_rd_proc%vars%auxvars2D(RD_SFLX_LW_dif_ID), &
        this%vars%container%AUX_VARS2D(PREC_ENGI_ID),       &
        countup )
    end if

    call PROF_rapend( 'ATM_sfc_exch', 1)

    return
  end subroutine Atmos_set_surface

  !> Get surface quantities from coupler component
!OCL SERIAL
  subroutine Atmos_get_surface( this )
    use mod_atmos_vars, only: &
      AtmosVars_GetLocalMeshSfcVar
    use mod_atmos_phy_sfc_vars, only: &
      SFCTEMP_ID => ATMOS_PHY_SF_SVAR_TEMP_ID, &
      SFCALB_ID => ATMOS_PHY_SF_SVAR_ALB_ID,   &
      SFLX_MW_ID => ATMOS_PHY_SF_SFLX_MW_ID,   &
      SFLX_MU_ID => ATMOS_PHY_SF_SFLX_MU_ID,   &
      SFLX_MV_ID => ATMOS_PHY_SF_SFLX_MV_ID,   &
      SFLX_SH_ID => ATMOS_PHY_SF_SFLX_SH_ID,   &
      SFLX_LH_ID => ATMOS_PHY_SF_SFLX_LH_ID,   &
      SFLX_QV_ID => ATMOS_PHY_SF_SFLX_QV_ID
    use mod_cpl_component, only: CouplerComponent      
    implicit none
    class(AtmosComponent), intent(inout), target :: this
    !--------------------------------------------------

    if ( .not. this%coupler_ptr%IsActivated() ) return

    call PROF_rapstart( 'ATM_sfc_exch', 1)
    call this%coupler_ptr%vars%Get_SFC_ATM( &
      this%phy_sfc_proc%vars%SFC_VARS(SFCTEMP_ID), &
      this%phy_sfc_proc%vars%SFC_VARS(SFCALB_ID),  &
      this%phy_sfc_proc%vars%SFC_FLX(SFLX_MW_ID),  &
      this%phy_sfc_proc%vars%SFC_FLX(SFLX_MU_ID),  &
      this%phy_sfc_proc%vars%SFC_FLX(SFLX_MV_ID),  &
      this%phy_sfc_proc%vars%SFC_FLX(SFLX_SH_ID),  &
      this%phy_sfc_proc%vars%SFC_FLX(SFLX_LH_ID),  &
      this%phy_sfc_proc%vars%SFC_FLX(SFLX_QV_ID)   )
    call PROF_rapend( 'ATM_sfc_exch', 1)
    return
  end subroutine Atmos_get_surface

  !> Finalize an object to manage the atmospheric component
!OCL SERIAL
  subroutine Atmos_finalize( this )
    implicit none
    class(AtmosComponent), intent(inout) :: this
    !--------------------------------------------------

    LOG_INFO('AtmosComponent_finalize',*)

    if ( .not. this%IsActivated() ) return

    call this%dyn_proc%finalize()
    call this%phy_sfc_proc%finalize()
    call this%phy_tb_proc%finalize()
    call this%phy_mp_proc%finalize()
    call this%phy_mac_proc%finalize()
    call this%phy_rd_proc%finalize()
    call this%phy_cp_proc%finalize()
    call this%phy_bl_proc%finalize()
    call this%vars%Final()

    select case( this%mesh_type )
    case('REGIONAL')
      call this%mesh_rm%Final()
    case('GLOBAL')
      call this%mesh_gm%Final()
    end select  
    this%mesh => null()

    call this%time_manager%Final()

    return  
  end subroutine Atmos_finalize

end module mod_atmos_component