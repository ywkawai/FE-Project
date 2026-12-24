!-------------------------------------------------------------------------------
!> module compare_model_framework_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_model_framework.cpp:
!!        felib_cmp_model_tm_*    TIME_manager_component (one component)
!!        felib_cmp_model_var_*   two fields registered with ModelVarManager on
!!                                a 3D box mesh, with the history and the monitor
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_model_framework_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io, only: H_SHORT
  use scale_const, only: UNDEF8 => CONST_UNDEF8
  use scale_prc, only: PRC_nprocs, PRC_myrank
  use scale_time_manager, only: TIME_manager_component
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_meshfield_base, only: MeshField3D
  use scale_model_var_manager, only: ModelVarManager, VariableInfo
  implicit none
  private

  type(TIME_manager_component), save :: tm

  integer, parameter :: NVAR = 2
  type(HexahedralElement), target, save :: elem
  type(MeshCubeDom3D), target, save :: mesh
  type(MeshField3D), target, save :: vars(NVAR)
  type(ModelVarManager), save :: manager

contains

  !> A unit of time (1: MSEC, 2: SEC, 3: MIN, 4: HOUR, 5: DAY)
  function unit_name( iunit ) result(name)
    integer(c_int), intent(in) :: iunit
    character(len=H_SHORT) :: name
    character(len=4), parameter :: names(5) = (/ 'MSEC', 'SEC ', 'MIN ', 'HOUR', 'DAY ' /)
    name = names(iunit)
    return
  end function unit_name

  !> dt < 0: not given
  function dt_or_undef( dt ) result(r)
    real(c_double), intent(in) :: dt
    real(DP) :: r
    r = real(dt, DP)
    if ( dt < 0.0_c_double ) r = UNDEF8
    return
  end function dt_or_undef

  subroutine felib_cmp_model_tm_init( dt, iunit, dt_restart, iunit_restart ) bind(C, name="felib_cmp_model_tm_init")
    real(c_double), value :: dt, dt_restart
    integer(c_int), value :: iunit, iunit_restart

    call tm%Init( 'COMP', dt_or_undef(dt), unit_name(iunit), dt_or_undef(dt_restart), unit_name(iunit_restart) )
    return
  end subroutine felib_cmp_model_tm_init

  function felib_cmp_model_tm_regist( dt, iunit ) result(id) bind(C, name="felib_cmp_model_tm_regist")
    real(c_double), value :: dt
    integer(c_int), value :: iunit
    integer(c_int) :: id
    integer :: id_

    call tm%Regist_process( 'PROC', dt_or_undef(dt), unit_name(iunit), id_ )
    id = id_
    return
  end function felib_cmp_model_tm_regist

  subroutine felib_cmp_model_tm_check() bind(C, name="felib_cmp_model_tm_check")
    call tm%Check_state()
    return
  end subroutine felib_cmp_model_tm_check

  subroutine felib_cmp_model_tm_get( dtsec, dtsec_restart, dstep, dstep_restart, do_step, do_restart ) &
      bind(C, name="felib_cmp_model_tm_get")
    real(c_double), intent(out) :: dtsec, dtsec_restart
    integer(c_int), intent(out) :: dstep, dstep_restart, do_step, do_restart

    dtsec = tm%dtsec
    dtsec_restart = tm%dtsec_restart
    dstep = tm%dstep
    dstep_restart = tm%dstep_restart
    do_step = merge( 1, 0, tm%do_step )
    do_restart = merge( 1, 0, tm%do_restart )
    return
  end subroutine felib_cmp_model_tm_get

  !> id: from 1
  subroutine felib_cmp_model_tm_get_process( id, dtsec, dstep, inner_itr_num, do_step ) &
      bind(C, name="felib_cmp_model_tm_get_process")
    integer(c_int), value :: id
    real(c_double), intent(out) :: dtsec
    integer(c_int), intent(out) :: dstep, inner_itr_num, do_step

    dtsec = tm%process_list(id)%dtsec
    dstep = tm%process_list(id)%dstep
    inner_itr_num = tm%Get_process_inner_itr_num( int(id) )
    do_step = merge( 1, 0, tm%Do_process( int(id) ) )
    return
  end subroutine felib_cmp_model_tm_get_process

  subroutine felib_cmp_model_tm_final() bind(C, name="felib_cmp_model_tm_final")
    call tm%Final()
    return
  end subroutine felib_cmp_model_tm_final

  !> The mesh of [0,1]x[0,2]x[0,3], and the variables: V1 (history and monitor), V2 (history only)
  subroutine felib_cmp_model_var_init( NeGX, NeGY, NeGZ, PolyOrder_h, PolyOrder_v, NprcX, NprcY, dt ) &
      bind(C, name="felib_cmp_model_var_init")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_setup
    use scale_file_monitor_meshfield, only: &
      FILE_monitor_meshfield_setup, FILE_monitor_meshfield_set_dim
    integer(c_int), value :: NeGX, NeGY, NeGZ, PolyOrder_h, PolyOrder_v, NprcX, NprcY
    real(c_double), value :: dt

    type(VariableInfo) :: info(NVAR)

    call elem%Init( int(PolyOrder_h), int(PolyOrder_v), .false. )
    call mesh%Init( int(NeGX), int(NeGY), int(NeGZ), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, 0.0_RP, 3.0_RP, &
      .true., .true., .false., elem, 1, int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh%Generate()
    call FILE_HISTORY_meshfield_setup( mesh3D_=mesh )
    call FILE_monitor_meshfield_setup( real(dt, DP) )
    call FILE_monitor_meshfield_set_dim( mesh, 'ATM3D' )

    info(1) = VariableInfo( 1, 'V1', 'variable one', 'kg/m3', 3, 'XYZ', '' )
    info(2) = VariableInfo( 2, 'V2', 'variable two', 'm/s',   3, 'XYZ', '' )
    call manager%Init()
    call manager%Regist( info(1), mesh, vars(1), .true., monitor_flag=.true. )
    call manager%Regist( info(2), mesh, vars(2), .true., monitor_flag=.false. )
    return
  end subroutine felib_cmp_model_var_init

  !> Set the values of variable iv (from 1; vals(Np, Ne)).
  subroutine felib_cmp_model_var_set( iv, vals, Np, Ne ) bind(C, name="felib_cmp_model_var_set")
    integer(c_int), value :: iv, Np, Ne
    real(c_double), intent(in) :: vals(Np,Ne)
    class(MeshField3D), pointer :: field

    call manager%Get3D( int(iv), field )
    field%local(1)%val(:,1:Ne) = vals(:,:)
    !$acc update device( field%local(1)%val )
    return
  end subroutine felib_cmp_model_var_set

  subroutine felib_cmp_model_var_put() bind(C, name="felib_cmp_model_var_put")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_put
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_put
    integer :: iv

    do iv = 1, NVAR
      if ( vars(iv)%monitor_id > 0 .and. iv == 1 ) call FILE_monitor_meshfield_put( vars(iv)%monitor_id, vars(iv) )
      call FILE_HISTORY_meshfield_put( vars(iv)%hist_id, vars(iv) )
    end do
    return
  end subroutine felib_cmp_model_var_put

end module compare_model_framework_f
