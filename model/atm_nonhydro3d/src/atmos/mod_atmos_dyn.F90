!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics
!!
!! @par Description
!!          Module for atmosphere dynamical process
!!
!! @author Yuta Kawai, Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module mod_atmos_dyn
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !  
  use scale_precision
  use scale_prc
  use scale_io
  use scale_prof
  use scale_const, only: &
    UNDEF8 => CONST_UNDEF8

  use scale_sparsemat, only: SparseMat
  use scale_timeint_rk, only: TimeInt_RK
  
  use scale_mesh_base, only: MeshBase
  use scale_mesh_base2d, only: MeshBase2D
  use scale_mesh_base3d, only: MeshBase3D

  use scale_localmesh_base, only: LocalMeshBase
  use scale_localmesh_2d, only: LocalMesh2D
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_element_base, only: &
    ElementBase, ElementBase2D, ElementBase3D
    
  use scale_meshfield_base, only: MeshFieldBase
  use scale_localmeshfield_base, only: &
    LocalMeshFieldBase, LocalMeshFieldBaseList

  use scale_model_mesh_manager, only: ModelMeshBase
  use scale_model_var_manager, only: ModelVarManager
  use scale_model_component_proc, only:  ModelComponentProc

  use scale_atm_dyn_dgm_driver_nonhydro3d, only: AtmDynDGMDriver_nonhydro3d
  use scale_atm_dyn_dgm_driver_trcadv3d, only: AtmDynDGMDriver_trcadv3d

  use scale_atm_dyn_dgm_nonhydro3d_numdiff, only: AtmDyn_Nonhydro3D_Numdiff
  
  use mod_atmos_mesh, only: AtmosMesh
  use mod_atmos_vars, only: &
    AtmosVars_GetLocalMeshPrgVar,        &
    AtmosVars_GetLocalMeshPrgVars,       &
    AtmosVars_GetLocalMeshQTRCVar,       &
    AtmosVars_GetLocalMeshQTRCPhyTend
  use mod_atmos_dyn_vars, only: &
    AtmosDynVars,                      &
    AtmosDynAuxVars_GetLocalMeshFields

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !

  !> Derived type to manage a component of atmospheric dynamics
  !!
  type, extends(ModelComponentProc), public :: AtmosDyn
    type(AtmDynDGMDriver_nonhydro3d) :: dyncore_driver !< A driver object to manage a dry atmospheric dynamical core
    type(AtmDynDGMDriver_trcadv3d) :: trcadv_driver    !< A driver object to manage a tracer advection

    type(AtmosDynVars) :: dyn_vars                     !< An object to manage variables in a component of atmospheric dynamics

    ! explicit numerical diffusion
    logical :: CALC_NUMDIFF_FLAG                       !< Flag whether explicit numerical diffusion terms are added
    type(AtmDyn_Nonhydro3D_Numdiff) :: numdiff

  contains
    procedure, public :: setup => AtmosDyn_setup 
    procedure, public :: calc_tendency => AtmosDyn_calc_tendency
    procedure, public :: update => AtmosDyn_update
    procedure, public :: finalize => AtmosDyn_finalize
    procedure, public :: history => AtmosDyn_history
  end type AtmosDyn

  !-----------------------------------------------------------------------------
  !++ Public parameters & variables
  !-----------------------------------------------------------------------------

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: setup_coriolis_parameter

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  !-----------------------------------------------------------------------------

contains

!> Setup an object to manage a component of atmospheric dynamics
!!
!! @param model_mesh Object to manage computational mesh of atmospheric model 
!! @param tm_parent_comp Object to mange a temporal scheme in a parent component
!!
!OCL SERIAL
  subroutine AtmosDyn_setup( this, model_mesh, tm_parent_comp )
    use mod_atmos_mesh, only: AtmosMesh
    use scale_time_manager, only: TIME_manager_component

    implicit none

    class(AtmosDyn), intent(inout) :: this
    class(ModelMeshBase), target, intent(in) :: model_mesh
    class(TIME_manager_component), intent(inout) :: tm_parent_comp

    character(len=H_MID) :: EQS_TYPE             = "NONHYDRO3D_HEVE" !< Type of governing equations
    character(len=H_SHORT) :: TINTEG_TYPE        = 'ERK_SSP_3s3o'    !< Type of temporal scheme for a dry dynamical core
    character(len=H_SHORT) :: TINTEG_TYPE_TRACER = 'ERK_SSP_3s3o'    !< Type of temporal scheme for tracer advection equations
    real(DP) :: TIME_DT                          = UNDEF8            !< Timestep for a atmospheric dynamical core
    character(len=H_SHORT) :: TIME_DT_UNIT       = 'SEC'             !< Unit of timestep
    
    logical :: MODALFILTER_FLAG           = .false. !< Flag to set whether a modal filtering is used
    logical :: NUMDIFF_FLAG               = .false. !< Flag to set whether we calculate explicit numerical diffusion terms, which is available for a regional dynamical core mode
    logical :: SPONGELAYER_FLAG           = .false. !< Flag to set whether a sponge layer is applied
    logical :: ONLY_TRACERADV_FLAG        = .false. !< Flag to set whether we only treat tracer advection equations considering advection test cases
    logical :: TRACERADV_DISABLE_LIMITER  = .false. !< Flag to disable limiters for ensuring non-negative values
    logical :: TRACERADV_MODALFILTER_FLAG = .false. !< Flag to whether a modal filtering is used for tracer variables
    logical :: TRACERADV_DIAG_QV          = .false. !< Flag to diagnose the tendencies of rho*QV by the tracer advection (DYN_QV_t_adv), the negative fixer (DYN_QV_t_negfix) and the physics used in the tracer update (DYN_QV_t_phys) for the history output
    logical :: TRACERADV_DIAG_QV_ADVSPLIT = .false. !< Flag to split DYN_QV_t_adv into DYN_QV_t_rkadv (= adv - mfilter), DYN_QV_t_fct (FCT limiter), DYN_QV_t_dissh / DYN_QV_t_dissv (dissipative part of the numerical flux at the horizontal / vertical faces) and DYN_QV_t_mfilter (tracer modal filter); requires TRACERADV_DIAG_QV, about 4 times the cost of the QV advection
    logical :: TRACERADV_NEGFIX_PE_UNIFORM = .false. !< Flag whether the negative fixer after the tracer advection removes the change in the potential energy of an element uniformly in temperature (.false.: Delta(rho)*g*z is removed at each node)
    logical :: TRACERADV_NEGFIX_COLUMN = .false. !< Flag whether the negative fixer after the tracer advection takes the water mass added by the truncation of negative values from the same vertical column of nodes in the element (.false.: rescaling over the whole element)
    logical :: TRACERADV_NEGFIX_ADD_ENTHALPY = .false. !< Flag whether the water mass added (removed) by the negative fixer carries its enthalpy cp*T (.false.: internal energy cv*T); with TRACERADV_NEGFIX_PE_UNIFORM the potential temperature is kept approximately unchanged
    logical :: HIDE_MPI_COMM_FLAG         = .false.
    
    namelist / PARAM_ATMOS_DYN /       &
      EQS_TYPE,                        &
      TINTEG_TYPE,                     &
      TINTEG_TYPE_TRACER,              &      
      TIME_DT,                         &
      TIME_DT_UNIT,                    &
      MODALFILTER_FLAG,                &
      NUMDIFF_FLAG,                    &
      SPONGELAYER_FLAG,                &
      ONLY_TRACERADV_FLAG,             &
      TRACERADV_DISABLE_LIMITER,       &
      TRACERADV_MODALFILTER_FLAG,      &
      TRACERADV_DIAG_QV,               &
      TRACERADV_DIAG_QV_ADVSPLIT,      &
      TRACERADV_NEGFIX_PE_UNIFORM,     &
      TRACERADV_NEGFIX_ADD_ENTHALPY,   &
      TRACERADV_NEGFIX_COLUMN,         &
      HIDE_MPI_COMM_FLAG
    
    class(AtmosMesh), pointer     :: atm_mesh
    class(MeshBase), pointer      :: ptr_mesh
    class(LocalMeshBase), pointer :: ptr_lcmesh
    class(ElementBase3D), pointer :: elem3D
    integer :: n
    real(DP) :: dtsec

    class(MeshBase3D), pointer :: mesh3D

    integer :: ierr
    !--------------------------------------------------

    if (.not. this%IsActivated()) return
    LOG_INFO('AtmosDyn_setup',*)

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("ATMOS_DYN_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
      LOG_ERROR("ATMOS_DYN_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN. Check!'
      call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_DYN)
    
    !- get mesh --------------------------------------------------

    call model_mesh%GetModelMesh( ptr_mesh )
    select type(model_mesh)
    class is (AtmosMesh)
      atm_mesh => model_mesh
    end select
    mesh3D => atm_mesh%ptr_mesh

    !- Setup the temporal integrator

    call tm_parent_comp%Regist_process( 'ATMOS_DYN', TIME_DT, TIME_DT_UNIT, & ! (in)
      this%tm_process_id )                                                    ! (out)

    dtsec = tm_parent_comp%process_list(this%tm_process_id)%dtsec

    !- initialize the variables 
    call this%dyn_vars%Init( model_mesh )

    call setup_coriolis_parameter( this%dyn_vars, atm_mesh )

    !- Initialize a module for 3D dynamical core 
    call this%dyncore_driver%Init( EQS_TYPE, &
      TINTEG_TYPE, dtsec,                    &
      SPONGELAYER_FLAG, MODALFILTER_FLAG,    &
      HIDE_MPI_COMM_FLAG, &
      atm_mesh )

    !- Initialize a module for tracer equations
    call this%trcadv_driver%Init( "TRCADV3D_HEVE", &
      TINTEG_TYPE_TRACER, dtsec,                                        &
      TRACERADV_MODALFILTER_FLAG, TRACERADV_DISABLE_LIMITER,            &
      atm_mesh, this%dyncore_driver%boundary_cond, ONLY_TRACERADV_FLAG, &
      diag_qv_flag=TRACERADV_DIAG_QV,                                   &
      diag_qv_split_flag=TRACERADV_DIAG_QV_ADVSPLIT,                    &
      negfix_pe_uniform=TRACERADV_NEGFIX_PE_UNIFORM,                    &
      negfix_add_enthalpy=TRACERADV_NEGFIX_ADD_ENTHALPY,                &
      negfix_column=TRACERADV_NEGFIX_COLUMN                             )

    !- Setup the numerical diffusion
    this%CALC_NUMDIFF_FLAG = NUMDIFF_FLAG
    if (this%CALC_NUMDIFF_FLAG) call this%numdiff%Init( atm_mesh, dtsec )

    return
  end subroutine AtmosDyn_setup


!> Calculate tendencies associated with atmospheric dynamics
!!
!! Because the tendencies with atmospheric dynamical cores are treated in AtmosDyn_update,
!! no calculation is performed in this subroutine.
!!
!! @param model_mesh Object to manage computational mesh of atmospheric model 
!! @param prgvars_list Object to mange prognostic variables with atmospheric dynamical core
!! @param trcvars_list Object to mange auxiliary variables 
!! @param forcing_list Object to mange forcing terms
!! @param is_update Flag to specify whether the tendencies are updated in this call
!!
!OCL SERIAL  
  subroutine AtmosDyn_calc_tendency( this, model_mesh, prgvars_list, trcvars_list, auxvars_list, forcing_list, is_update )
    implicit none
    
    class(AtmosDyn), intent(inout) :: this
    class(ModelMeshBase), intent(in) :: model_mesh
    class(ModelVarManager), intent(inout) :: prgvars_list
    class(ModelVarManager), intent(inout) :: trcvars_list    
    class(ModelVarManager), intent(inout) :: auxvars_list
    class(ModelVarManager), intent(inout) :: forcing_list
    logical, intent(in) :: is_update
    !--------------------------------------------------
    if (.not. this%IsActivated()) return
    !LOG_INFO('AtmosDyn_tendency',*)

    return  
  end subroutine AtmosDyn_calc_tendency


!> Update variables with a component of atmospheric dynamics
!! The tendencies with atmospheric dynamical cores are evaluated and the prognostic variables is updated.
!!
!! @param model_mesh Object to manage computational mesh of atmospheric model 
!! @param prgvars_list Object to mange prognostic variables with atmospheric dynamical core
!! @param trcvars_list Object to mange auxiliary variables 
!! @param forcing_list Object to mange forcing terms
!! @param is_update Flag to speicfy whether the tendencies are updated in this call
!!
!OCL SERIAL
  subroutine AtmosDyn_update( this, model_mesh, prgvars_list, trcvars_list, auxvars_list, forcing_list, is_update )
    use scale_tracer, only: &
      QA
    use scale_const, only: &
      GRAV => CONST_GRAV,  &
      Rdry => CONST_Rdry,  &
      CPdry => CONST_CPdry, &
      CVdry => CONST_CVdry, &
      PRES00 => CONST_PRE00

    use scale_meshfield_base, only: &
      MeshField2D, MeshField3D
    use scale_atm_dyn_dgm_nonhydro3d_common, only: &
      PRGVAR_NUM, &
      PRGVAR_DDENS_ID
    use scale_atm_dyn_dgm_driver_trcadv3d, only: &
      TRCDDENS_ID => TRCVARS3D_DENS_ID, TRCDDENS0_ID => TRCVARS3D_DENS0_ID, &
      MASSFLX_Z_TAVG => MASSFLX_Z_ID, MASSFLX_X_TAVG => MASSFLX_X_ID, MASSFLX_Y_TAVG => MASSFLX_Y_ID

    use mod_atmos_dyn_vars, only: &
      ATMOS_DYN_AUXVARS2D_CORIOLIS_ID
      
    implicit none

    class(AtmosDyn), intent(inout) :: this
    class(ModelMeshBase), intent(in) :: model_mesh
    class(ModelVarManager), intent(inout) :: prgvars_list
    class(ModelVarManager), intent(inout) :: trcvars_list    
    class(ModelVarManager), intent(inout) :: auxvars_list
    class(ModelVarManager), intent(inout) :: forcing_list
    logical, intent(in) :: is_update

    class(MeshBase), pointer :: mesh
    class(MeshBase3D), pointer :: mesh3D
    class(MeshField3D), pointer :: tmpvar
    !--------------------------------------------------
    
    call PROF_rapstart( 'ATM_DYN_update', 1)   

    call model_mesh%GetModelMesh( mesh )
    select type(mesh)
    class is (MeshBase3D)
      mesh3D => mesh
    end select

    if ( .not. this%trcadv_driver%ONLY_TRACERADV_FLAG ) then

      call PROF_rapstart( 'ATM_DYN_core', 2)

      call this%dyncore_driver%Update( &
        prgvars_list, auxvars_list, forcing_list,                                  & ! (inout)
        this%trcadv_driver%TRCVARS3D(TRCDDENS_ID),                                 & ! (inout)
        this%trcadv_driver%TRCVARS3D(TRCDDENS0_ID),                                & ! (inout)
        this%trcadv_driver%AUXTRC_FLUX_VARS3D(MASSFLX_X_TAVG),                     & ! (inout)
        this%trcadv_driver%AUXTRC_FLUX_VARS3D(MASSFLX_Y_TAVG),                     & ! (inout)
        this%trcadv_driver%AUXTRC_FLUX_VARS3D(MASSFLX_Z_TAVG),                     & ! (inout)
        this%trcadv_driver%alphaDensM, this%trcadv_driver%alphaDensP,              & ! (inout)
        this%dyn_vars%AUX_VARS2D(ATMOS_DYN_AUXVARS2D_CORIOLIS_ID),                 & ! (in)
        model_mesh%element3D_operation,                                            & ! (in)
        model_mesh%DOptrMat(1), model_mesh%DOptrMat(2), model_mesh%DOptrMat(3),    & ! (in)
        model_mesh%SOptrMat(1), model_mesh%SOptrMat(2), model_mesh%SOptrMat(3),    & ! (in)
        model_mesh%LiftOptrMat, mesh3D                                             ) ! (in)

      call PROF_rapend( 'ATM_DYN_core', 2)

      call prgvars_list%Get3D( 3, tmpvar )
    end if

    !-- Tracer advection (prepair) ------------------------------------------------

    if ( QA > 0 ) then
      call PROF_rapstart( 'ATM_DYN_qtracer', 2)

      call this%trcadv_driver%Update( &
        trcvars_list, prgvars_list, auxvars_list, forcing_list,                 & ! (inout)
        model_mesh%element3D_operation,                                         & ! (in)
        model_mesh%DOptrMat(1), model_mesh%DOptrMat(2), model_mesh%DOptrMat(3), & ! (in)
        model_mesh%SOptrMat(1), model_mesh%SOptrMat(2), model_mesh%SOptrMat(3), & ! (in)
        model_mesh%LiftOptrMat, mesh3D,                                         & ! (in)
        this%dyncore_driver                                                     ) ! (in)
      
      call PROF_rapend( 'ATM_DYN_qtracer', 2)     
    end if

    !-- numerical diffusion for dynamical variables -----------------------------

    if ( this%CALC_NUMDIFF_FLAG ) then      
      call PROF_rapstart( 'ATM_DYN_numfilter', 2)
      call this%numdiff%Apply( prgvars_list, &
        auxvars_list, this%dyncore_driver%boundary_cond, &
        model_mesh%element3D_operation, mesh3D,                                    & ! (in)
        TRC_VARS=trcvars_list,                                                   & ! (inout)
        is_therm_rhot=this%dyncore_driver%Is_THERMVAR_RHOT()                       ) ! (in)
      call PROF_rapend( 'ATM_DYN_numfilter', 2)
    end if

    !---------------------------
    call PROF_rapend( 'ATM_DYN_update', 1)

    return  
  end subroutine AtmosDyn_update

!> Finalize an object to manage a component of atmospheric dynamics
!!
!OCL SERIAL
  subroutine AtmosDyn_finalize( this )
    implicit none
    class(AtmosDyn), intent(inout) :: this

    integer :: n
    !--------------------------------------------------
    if (.not. this%IsActivated()) return
    LOG_INFO('AtmosDyn_finalize',*)

    call this%dyncore_driver%Final()
    call this%trcadv_driver%Final()

    if (this%CALC_NUMDIFF_FLAG) call this%numdiff%Final()

    call this%dyn_vars%Final()

    return  
  end subroutine AtmosDyn_finalize  

!> Put the diagnosed tendencies of rho*QV by the tracer advection and the negative fixer to the history
!!
!! The tendencies are summed over the dynamical steps in a model time step (TIME_DT of PARAM_TIME) by the
!! tracer advection driver. This subroutine is called once per model time step: it puts the mean over the
!! dynamical steps and resets the sums, so that a time average (HISTORY_ITEM taverage=.true.) includes all
!! the dynamical steps. A second put in the same model time step would get no weight in the time average.
!!
!OCL SERIAL
  subroutine AtmosDyn_history( this )
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_in
    implicit none
    class(AtmosDyn), intent(inout) :: this

    integer :: n
    integer :: ke
    real(RP) :: rcount
    class(LocalMesh3D), pointer :: lcmesh3D
    !--------------------------------------------------

    if (.not. this%IsActivated()) return
    if ( .not. this%trcadv_driver%diag_qv_flag ) return
    if ( this%trcadv_driver%diag_qv_count == 0 ) return

    rcount = 1.0_RP / real( this%trcadv_driver%diag_qv_count, kind=RP )
    associate( adv => this%trcadv_driver%diag_qv_adv, negfix => this%trcadv_driver%diag_qv_negfix, &
               phys => this%trcadv_driver%diag_qv_phys, negfix_t => this%trcadv_driver%diag_rhot_negfix )
    do n=1, adv%mesh%LOCAL_MESH_NUM
      lcmesh3D => adv%mesh%lcmesh_list(n)
      !$omp parallel do
      do ke=lcmesh3D%NeS, lcmesh3D%NeE
        adv   %local(n)%val(:,ke) = adv   %local(n)%val(:,ke) * rcount
        negfix%local(n)%val(:,ke) = negfix%local(n)%val(:,ke) * rcount
        phys  %local(n)%val(:,ke) = phys  %local(n)%val(:,ke) * rcount
        negfix_t%local(n)%val(:,ke) = negfix_t%local(n)%val(:,ke) * rcount
      end do
    end do
    call FILE_HISTORY_meshfield_in( adv,    "tendency of rho*QV by the tracer advection (incl. FCT limiter and modal filter, excl. physics)" )
    call FILE_HISTORY_meshfield_in( negfix, "tendency of rho*QV by the negative fixer after the tracer advection" )
    call FILE_HISTORY_meshfield_in( phys,   "physics tendency of rho*QV used in the tracer update (MP, BL, surface flux)" )
    call FILE_HISTORY_meshfield_in( negfix_t, "tendency of the thermodynamic variable (rho*theta) by the negative fixer after the tracer advection" )
    end associate

    if ( this%trcadv_driver%diag_qv_split_flag ) then
      associate( rkadv => this%trcadv_driver%diag_qv_rkadv, fct => this%trcadv_driver%diag_qv_fct,     &
                 dissh => this%trcadv_driver%diag_qv_dissh, dissv => this%trcadv_driver%diag_qv_dissv, &
                 mfilter => this%trcadv_driver%diag_qv_mfilter )
      do n=1, rkadv%mesh%LOCAL_MESH_NUM
        lcmesh3D => rkadv%mesh%lcmesh_list(n)
        !$omp parallel do
        do ke=lcmesh3D%NeS, lcmesh3D%NeE
          rkadv  %local(n)%val(:,ke) = rkadv  %local(n)%val(:,ke) * rcount
          fct    %local(n)%val(:,ke) = fct    %local(n)%val(:,ke) * rcount
          dissh  %local(n)%val(:,ke) = dissh  %local(n)%val(:,ke) * rcount
          dissv  %local(n)%val(:,ke) = dissv  %local(n)%val(:,ke) * rcount
          mfilter%local(n)%val(:,ke) = mfilter%local(n)%val(:,ke) * rcount
        end do
      end do
      call FILE_HISTORY_meshfield_in( rkadv,   "tendency of rho*QV by the tracer advection before the modal filter (excl. physics)" )
      call FILE_HISTORY_meshfield_in( fct,     "tendency of rho*QV by the FCT limiter of the tracer advection" )
      call FILE_HISTORY_meshfield_in( dissh,   "tendency of rho*QV by the dissipative part of the numerical flux at the horizontal faces" )
      call FILE_HISTORY_meshfield_in( dissv,   "tendency of rho*QV by the dissipative part of the numerical flux at the vertical faces" )
      call FILE_HISTORY_meshfield_in( mfilter, "tendency of rho*QV by the tracer modal filter" )
      end associate
    end if

    call this%trcadv_driver%Reset_diag_qv()

    return
  end subroutine AtmosDyn_history

  !--- private ---------------

  !> Setup Coriolis parameter
!OCL SERIAL
  subroutine setup_coriolis_parameter( this, atm_mesh )

    use scale_coriolis_param, only: get_coriolis_parameter
    use scale_mesh_cubedom3d, only: MeshCubeDom3D
    implicit none

    class(AtmosDynVars), target, intent(inout) :: this
    class(AtmosMesh), target, intent(in) :: atm_mesh

    class(LocalMeshFieldBase), pointer :: coriolis
    class(LocalMesh3D), pointer :: lcmesh3D
    class(LocalMesh2D), pointer :: lcmesh2D
    integer :: n

    character(len=H_SHORT) :: CORIOLIS_type !< Type of coriolis force: 'PLANE', 'SPHERE'
    real(RP) :: CORIOLIS_f0   = 0.0_RP
    real(RP) :: CORIOLIS_beta = 0.0_RP
    real(RP) :: CORIOLIS_y0

    namelist /PARAM_ATMOS_DYN_CORIOLIS/ &
      CORIOLIS_type,                         &                
      CORIOLIS_f0, CORIOLIS_beta, CORIOLIS_y0
        
    class(MeshBase3D), pointer :: mesh3D
    class(MeshCubeDom3D), pointer :: meshCube
    integer :: ierr
    !---------------------------------------------------------------

    mesh3D => atm_mesh%ptr_mesh

    CORIOLIS_type = 'NONE'

    select type(mesh3D)
    type is (MeshCubeDom3D)
      CORIOLIS_y0 = 0.5_RP*(mesh3D%ymax_gl +  mesh3D%ymin_gl)
    end select

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_CORIOLIS,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("ATMOS_DYN_setup_coriolis",*) 'Not found namelist. Default used.'
    else if( ierr > 0 ) then !--- fatal error
      LOG_ERROR("ATMOS_DYN_setup_coriolis",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN_CORIOLIS. Check!'
      call PRC_abort
    end if
    LOG_NML(PARAM_ATMOS_DYN_CORIOLIS)

    do n = 1, mesh3D%LOCAL_MESH_NUM
      call AtmosDynAuxVars_GetLocalMeshFields( n, mesh3D, this%AUXVARS2D_manager, &
        coriolis, lcmesh3D )
      lcmesh2D => lcmesh3D%lcmesh2D

      call get_coriolis_parameter( &
        coriolis%val(:,lcmesh2D%NeS:lcmesh2D%NeE),                       & ! (out)
        CORIOLIS_type, lcmesh2D%refElem2D%Np * lcmesh2D%Ne,              & ! (in)
        lcmesh2D%pos_en(:,:,2), CORIOLIS_f0, CORIOLIS_beta, CORIOLIS_y0, & ! (in)
        lcmesh3D%lat2D                                                   ) ! (in)
      
      !$acc update device( coriolis%val )
    end do

    return
  end subroutine setup_coriolis_parameter

!--------

!   subroutine cal_MOMZ_tend( &
!     MOMZ_t, MOMZ_t_advx, MOMZ_t_advY, MOMZ_t_advZ, MOMZ_t_lift, MOMZ_t_buoy,     & ! (out)
!      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DENS_hyd, PRES_hyd,                    & ! (in)
!      Dx, Dy, Dz, Sx, Sy, Sz, Lift, lmesh, elem, lmesh2D, elem2D )
 
!      use scale_element_base
!      use scale_sparsemat
!      use scale_const, only: &
!       GRAV => CONST_GRAV,  &
!       Rdry => CONST_Rdry,  &
!       CPdry => CONST_CPdry, &
!       CVdry => CONST_CVdry, &
!       PRES00 => CONST_PRE00
!      use scale_atm_dyn_nonhydro3d, only: IntrpMat_VPOrdM1
!      implicit none
 
!      class(LocalMesh3D), intent(in) :: lmesh
!      class(elementbase3D), intent(in) :: elem
!      class(LocalMesh2D), intent(in) :: lmesh2D
!      class(elementbase2D), intent(in) :: elem2D
!      type(SparseMat), intent(in) :: Dx, Dy, Dz, Sx, Sy, Sz, Lift
!      real(RP), intent(out) :: MOMZ_t(elem%Np,lmesh%NeA)
!      real(RP), intent(out) :: MOMZ_t_advx(elem%Np,lmesh%NeA)
!      real(RP), intent(out) :: MOMZ_t_advy(elem%Np,lmesh%NeA)
!      real(RP), intent(out) :: MOMZ_t_advz(elem%Np,lmesh%NeA)
!      real(RP), intent(out) :: MOMZ_t_lift(elem%Np,lmesh%NeA)
!      real(RP), intent(out) :: MOMZ_t_buoy(elem%Np,lmesh%NeA)

!      real(RP), intent(in)  :: DDENS_(elem%Np,lmesh%NeA)
!      real(RP), intent(in)  :: MOMX_(elem%Np,lmesh%NeA)
!      real(RP), intent(in)  :: MOMY_(elem%Np,lmesh%NeA)
!      real(RP), intent(in)  :: MOMZ_(elem%Np,lmesh%NeA)
!      real(RP), intent(in)  :: DRHOT_(elem%Np,lmesh%NeA)
!      real(RP), intent(in)  :: DENS_hyd(elem%Np,lmesh%NeA)
!      real(RP), intent(in)  :: PRES_hyd(elem%Np,lmesh%NeA)
 
!      real(RP) :: Fx(elem%Np), Fy(elem%Np), Fz(elem%Np), LiftDelFlx(elem%Np)
!      real(RP) :: del_flux(elem%NfpTot,lmesh%Ne)
!      real(RP) :: dens_(elem%Np), RHOT_(elem%Np), dpres_(elem%Np)
!      real(RP) :: pres_(elem%Np), u_(elem%Np), v_(elem%Np), w_(elem%Np)
 
!      integer :: ke
!      !------------------------------------------------------------------------
 
!      call cal_del_flux_dyn( del_flux,                                          & ! (out)
!        DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DENS_hyd, PRES_hyd,                & ! (in)
!        lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3), & ! (in)
!        lmesh%vmapM, lmesh%vmapP,                                               & ! (in)
!        lmesh, elem )                                                             ! (in)
  
!      !-----
!      !$omp parallel do private(RHOT_,pres_,dpres_,dens_,u_,v_,w_,Fx,Fy,Fz,LiftDelFlx)
!      do ke = lmesh%NeS, lmesh%NeE
!        !--
 
!        RHOT_(:) = PRES00/Rdry * (PRES_hyd(:,ke)/PRES00)**(CVdry/CPdry) + DRHOT_(:,ke)
!        pres_(:) = PRES00 * (Rdry*RHOT_(:)/PRES00)**(CPdry/Cvdry)
!        dpres_(:) = pres_(:) - PRES_hyd(:,ke)
!        dens_(:) = DDENS_(:,ke) + DENS_hyd(:,ke)
 
!        u_(:) = MOMX_(:,ke)/dens_(:)
!        v_(:) = MOMY_(:,ke)/dens_(:)
!        w_(:) = MOMZ_(:,ke)/dens_(:)
 
!        !-- MOMZ
!        call sparsemat_matmul(Dx, u_(:)*MOMZ_(:,ke), Fx)
!        call sparsemat_matmul(Dy, v_(:)*MOMZ_(:,ke), Fy)
!        call sparsemat_matmul(Dz, w_(:)*MOMZ_(:,ke), Fz)
!        MOMZ_t_advx(:,ke) = - lmesh%Escale(:,ke,1,1) * Fx(:)
!        MOMZ_t_advy(:,ke) = - lmesh%Escale(:,ke,2,2) * Fy(:)
!        MOMZ_t_advz(:,ke) = - lmesh%Escale(:,ke,3,3) * Fz(:)

!        call sparsemat_matmul(Dz, dpres_(:), Fz)
!        MOMZ_t_buoy(:,ke) = - lmesh%Escale(:,ke,3,3) * Fz(:) &
!                            - matmul(IntrpMat_VPOrdM1, DDENS_(:,ke)) * Grav

!        call sparsemat_matmul(Lift, lmesh%Fscale(:,ke)*del_flux(:,ke), LiftDelFlx)
!        MOMZ_t_lift(:,ke) = - LiftDelFlx(:)

!        MOMZ_t(:,ke) = MOMZ_t_advx(:,ke) +  MOMZ_t_advy(:,ke) +  MOMZ_t_advz(:,ke) &
!                     + MOMZ_t_lift(:,ke) + MOMZ_t_buoy(:,ke)
!      end do
 
!      return
!  end subroutine cal_MOMZ_tend


!  subroutine cal_del_flux_dyn( del_flux, &
!    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DENS_hyd, PRES_hyd,   &
!    nx, ny, nz, vmapM, vmapP, lmesh, elem )

!    use scale_const, only: &
!     GRAV => CONST_GRAV,  &
!     Rdry => CONST_Rdry,  &
!     CPdry => CONST_CPdry, &
!     CVdry => CONST_CVdry, &
!     PRES00 => CONST_PRE00
  
!    implicit none

!    class(LocalMesh3D), intent(in) :: lmesh
!    class(elementbase3D), intent(in) :: elem  
!    real(RP), intent(out) ::  del_flux(elem%NfpTot*lmesh%Ne)
!    real(RP), intent(in) ::  DDENS_(elem%Np*lmesh%NeA)
!    real(RP), intent(in) ::  MOMX_(elem%Np*lmesh%NeA)  
!    real(RP), intent(in) ::  MOMY_(elem%Np*lmesh%NeA)  
!    real(RP), intent(in) ::  MOMZ_(elem%Np*lmesh%NeA)  
!    real(RP), intent(in) ::  DRHOT_(elem%Np*lmesh%NeA)  
!    real(RP), intent(in) ::  DENS_hyd(elem%Np*lmesh%NeA)
!    real(RP), intent(in) ::  PRES_hyd(elem%Np*lmesh%NeA)
!    real(RP), intent(in) :: nx(elem%NfpTot*lmesh%Ne)
!    real(RP), intent(in) :: ny(elem%NfpTot*lmesh%Ne)
!    real(RP), intent(in) :: nz(elem%NfpTot*lmesh%Ne)
!    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
!    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)
   
!    integer :: i, iP, iM
!    real(RP) :: VelP, VelM, alpha
!    real(RP) :: uM, uP, vM, vP, wM, wP, presM, presP, dpresM, dpresP, densM, densP, rhotM, rhotP, rhot_hyd_M, rhot_hyd_P
!    real(RP) :: gamm, rgamm
!    !------------------------------------------------------------------------

!    gamm = CpDry/CvDry
!    rgamm = CvDry/CpDry

!    !$omp parallel do private( &
!    !$omp iM, iP, uM, VelP, VelM, alpha, &
!    !$omp uP, vM, vP, wM, wP, presM, presP, dpresM, dpresP, densM, densP, rhotM, rhotP, rhot_hyd_M, rhot_hyd_P)
!    do i=1, elem%NfpTot*lmesh%Ne
!      iM = vmapM(i); iP = vmapP(i)

!      rhot_hyd_M = PRES00/Rdry * (PRES_hyd(iM)/PRES00)**rgamm
!      rhot_hyd_P = PRES00/Rdry * (PRES_hyd(iP)/PRES00)**rgamm
     
!      rhotM = rhot_hyd_M + DRHOT_(iM)
!      presM = PRES00 * (Rdry*rhotM/PRES00)**gamm
!      dpresM = presM - PRES_hyd(iM)*abs(nz(i))

!      rhotP = rhot_hyd_P + DRHOT_(iP) 
!      presP = PRES00 * (Rdry*rhotP/PRES00)**gamm
!      dpresP = presP - PRES_hyd(iP)*abs(nz(i))

!      densM = DDENS_(iM) + DENS_hyd(iM)
!      densP = DDENS_(iP) + DENS_hyd(iP)

!      VelM = (MOMX_(iM)*nx(i) + MOMY_(iM)*ny(i) + MOMZ_(iM)*nz(i))/densM
!      VelP = (MOMX_(iP)*nx(i) + MOMY_(iP)*ny(i) + MOMZ_(iP)*nz(i))/densP

!      alpha = max( sqrt(gamm*presM/densM) + abs(VelM), sqrt(gamm*presP/densP) + abs(VelP)  )


!      del_flux(i) = 0.5_RP*(                &
!                    ( MOMZ_(iP)*VelP - MOMZ_(iM)*VelM)   &
!                    + ( dpresP - dpresM )*nz(i)          &                    
!                    - alpha*(MOMZ_(iP) - MOMZ_(iM))      )
!    end do

!    return
!  end subroutine cal_del_flux_dyn

end module mod_atmos_dyn