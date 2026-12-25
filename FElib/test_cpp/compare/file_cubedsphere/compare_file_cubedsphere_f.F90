!-------------------------------------------------------------------------------
!> module compare_file_cubedsphere_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_file_cubedsphere.cpp
!!      (C++ main program), which compares the history, restart and monitor files of
!!      the cubed-sphere meshes written by the C++ layer with those of FElib Fortran:
!!
!!        felib_cmp_fcs_f_init           element, MeshCubedSphereDom2D/3D, fields q and qs
!!        felib_cmp_fcs_f_set / _get     set / get the values of a field on a local mesh
!!        felib_cmp_fcs_f_out_setup      set up the history and the monitor
!!        felib_cmp_fcs_f_out            put the fields to both, write the monitor
!!        felib_cmp_fcs_f_restart_write  write / read the restart file
!!        felib_cmp_fcs_f_restart_read
!!
!!      The time manager and FILE_HISTORY_set_nowdate / _write are called by
!!      the C++ main program through the C binding, in both versions.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_file_cubedsphere_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_element_quadrilateral, only: QuadrilateralElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_base2d, only: MeshBase2D_DIMTYPEID_XY
  use scale_mesh_base3d, only: MeshBase3D_DIMTYPEID_XY, MeshBase3D_DIMTYPEID_XYZ
  use scale_mesh_cubedspheredom2d, only: MeshCubedSphereDom2D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_meshfield_base, only: MeshField2D, MeshField3D
  use scale_file_restart_meshfield, only: &
    FILE_restart_meshfield_component, &
    FILE_restart_meshfield_setup, FILE_restart_meshfield_finalize
  implicit none
  private

  logical, save :: is3d = .false.
  logical, save :: qs2d = .true.    !< qs is a 2D field
  type(QuadrilateralElement), target, save :: elem2D
  type(HexahedralElement), target, save :: elem3D
  type(MeshCubedSphereDom2D), target, save :: mesh2D
  type(MeshCubedSphereDom3D), target, save :: mesh3D
  type(MeshField2D), target, save :: q2, qs2
  type(MeshField3D), target, save :: q3, qs3
  integer, save :: hst_id(2), monit_id(2)
  type(FILE_restart_meshfield_component), save :: rs

contains

  subroutine felib_cmp_fcs_f_init( NeG, NeGZ, PolyOrder_h, PolyOrder_v, RPlanet, zmin, zmax, NLocalMeshPerPrc, qs_h ) &
      bind(C, name="felib_cmp_fcs_f_init")
    integer(c_int), value :: NeG, NeGZ, PolyOrder_h, PolyOrder_v, NLocalMeshPerPrc, qs_h
    real(c_double), value :: RPlanet, zmin, zmax

    is3d = ( NeGZ > 0 )
    qs2d = ( .not. is3d ) .or. ( qs_h /= 0 )
    if ( is3d ) then
      call elem3D%Init( int(PolyOrder_h), int(PolyOrder_v), .false. )
      call mesh3D%Init( int(NeG), int(NeG), int(NeGZ), RPlanet, zmin, zmax, elem3D, int(NLocalMeshPerPrc), &
        shallow_approx=.true. )
      call mesh3D%Generate()
      call q3%Init( "q", "1", mesh3D )
      if ( qs2d ) then
        call qs2%Init( "qs", "K", mesh3D%mesh2D )
      else
        call qs3%Init( "qs", "K", mesh3D )
      end if
    else
      call elem2D%Init( int(PolyOrder_h), .false. )
      call mesh2D%Init( int(NeG), int(NeG), RPlanet, elem2D, int(NLocalMeshPerPrc) )
      call mesh2D%Generate()
      call q2%Init( "q", "1", mesh2D )
      call qs2%Init( "qs", "K", mesh2D )
    end if
    return
  end subroutine felib_cmp_fcs_f_init

  !> The values val(Np, NeA) of field ifield (1: q, 2: qs) on local mesh lcdomID (0-based).
  function local_val( ifield, lcdomID ) result( val )
    integer, intent(in) :: ifield, lcdomID
    real(RP), pointer :: val(:,:)

    if ( ifield == 1 .and. is3d ) then
      val => q3%local(lcdomID+1)%val
    else if ( ifield == 1 ) then
      val => q2%local(lcdomID+1)%val
    else if ( qs2d ) then
      val => qs2%local(lcdomID+1)%val
    else
      val => qs3%local(lcdomID+1)%val
    end if
  end function local_val

  subroutine felib_cmp_fcs_f_set( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_fcs_f_set")
    integer(c_int), value :: ifield, lcdomID, n
    real(c_double), intent(in) :: vals(n)
    real(RP), pointer :: val(:,:)
    integer :: Np, ke

    val => local_val( int(ifield), int(lcdomID) )
    Np = size(val, 1)
    do ke = 1, n / Np
      val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
    end do
    !$acc update device( val )
    return
  end subroutine felib_cmp_fcs_f_set

  subroutine felib_cmp_fcs_f_get( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_fcs_f_get")
    integer(c_int), value :: ifield, lcdomID, n
    real(c_double), intent(out) :: vals(n)
    real(RP), pointer :: val(:,:)
    integer :: Np, ke

    val => local_val( int(ifield), int(lcdomID) )
    !$acc update host( val )
    Np = size(val, 1)
    do ke = 1, n / Np
      vals(1+(ke-1)*Np:ke*Np) = val(:,ke)
    end do
    return
  end subroutine felib_cmp_fcs_f_get

  subroutine felib_cmp_fcs_f_out_setup( dt ) bind(C, name="felib_cmp_fcs_f_out_setup")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_setup
    use scale_file_history, only: FILE_HISTORY_reg
    use scale_file_monitor_meshfield, only: &
      FILE_monitor_meshfield_setup, FILE_monitor_meshfield_set_dim, FILE_monitor_meshfield_reg
    real(c_double), value :: dt

    if ( is3d ) then
      call FILE_HISTORY_meshfield_setup( meshCubedSphere3D_=mesh3D )
      call FILE_HISTORY_reg( "q", "q", "1", hst_id(1), dim_type='XYZ' )
      if ( qs2d ) then
        call FILE_HISTORY_reg( "qs", "qs", "K", hst_id(2), dim_type='XY' )
      else
        call FILE_HISTORY_reg( "qs", "qs", "K", hst_id(2), dim_type='XYZ' )
      end if
    else
      call FILE_HISTORY_meshfield_setup( meshCubedSphere2D_=mesh2D )
      call FILE_HISTORY_reg( "q", "q", "1", hst_id(1), dim_type='XY' )
      call FILE_HISTORY_reg( "qs", "qs", "K", hst_id(2), dim_type='XY' )
    end if

    call FILE_monitor_meshfield_setup( real(dt, DP) )
    if ( is3d ) then
      call FILE_monitor_meshfield_set_dim( mesh3D, 'ATM' )
    else
      call FILE_monitor_meshfield_set_dim( mesh2D, 'ATM' )
    end if
    if ( .not. qs2d ) then
      call FILE_monitor_meshfield_set_dim( mesh3D, 'ATMS' )
    else if ( is3d ) then
      call FILE_monitor_meshfield_set_dim( mesh3D%mesh2D, 'ATMS' )
    else
      call FILE_monitor_meshfield_set_dim( mesh2D, 'ATMS' )
    end if
    call FILE_monitor_meshfield_reg( 'Q',  'q',  '1', monit_id(1), dim_type='ATM',  is_tendency=.false. )
    call FILE_monitor_meshfield_reg( 'QS', 'qs', 'K', monit_id(2), dim_type='ATMS', is_tendency=.false. )
    return
  end subroutine felib_cmp_fcs_f_out_setup

  subroutine felib_cmp_fcs_f_out( nowstep ) bind(C, name="felib_cmp_fcs_f_out")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_put
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_put, FILE_monitor_meshfield_write
    integer(c_int), value :: nowstep

    if ( is3d ) then
      call FILE_HISTORY_meshfield_put( hst_id(1), q3 )
      call FILE_monitor_meshfield_put( monit_id(1), q3 )
    else
      call FILE_HISTORY_meshfield_put( hst_id(1), q2 )
      call FILE_monitor_meshfield_put( monit_id(1), q2 )
    end if
    if ( qs2d ) then
      call FILE_HISTORY_meshfield_put( hst_id(2), qs2 )
      call FILE_monitor_meshfield_put( monit_id(2), qs2 )
    else
      call FILE_HISTORY_meshfield_put( hst_id(2), qs3 )
      call FILE_monitor_meshfield_put( monit_id(2), qs3 )
    end if
    call FILE_monitor_meshfield_write( 'MAIN', int(nowstep) )
    return
  end subroutine felib_cmp_fcs_f_out

  subroutine felib_cmp_fcs_f_out_final() bind(C, name="felib_cmp_fcs_f_out_final")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_finalize
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_final

    call FILE_monitor_meshfield_final()
    call FILE_HISTORY_meshfield_finalize()
    return
  end subroutine felib_cmp_fcs_f_out_final

  subroutine restart_init()
    call FILE_restart_meshfield_setup()
    if ( is3d ) then
      call rs%Init( "ATMOS", 2, meshCubedSphere3D=mesh3D )
    else
      call rs%Init( "ATMOS", 2, meshCubedSphere2D=mesh2D )
    end if
    return
  end subroutine restart_init

  subroutine felib_cmp_fcs_f_restart_write() bind(C, name="felib_cmp_fcs_f_restart_write")
    call restart_init()
    call rs%Create()
    if ( is3d ) then
      call rs%Def_var( q3, "variable q", 1, MeshBase3D_DIMTYPEID_XYZ )
      if ( qs2d ) then
        call rs%Def_var( qs2, "variable qs", 2, MeshBase3D_DIMTYPEID_XY )
      else
        call rs%Def_var( qs3, "variable qs", 2, MeshBase3D_DIMTYPEID_XYZ )
      end if
    else
      call rs%Def_var( q2, "variable q", 1, MeshBase2D_DIMTYPEID_XY )
      call rs%Def_var( qs2, "variable qs", 2, MeshBase2D_DIMTYPEID_XY )
    end if
    call rs%End_def()
    if ( is3d ) then
      call rs%Write_var( 1, q3 )
    else
      call rs%Write_var( 1, q2 )
    end if
    if ( qs2d ) then
      call rs%Write_var( 2, qs2 )
    else
      call rs%Write_var( 2, qs3 )
    end if
    call rs%Close()
    call rs%Final()
    call FILE_restart_meshfield_finalize()
    return
  end subroutine felib_cmp_fcs_f_restart_write

  subroutine felib_cmp_fcs_f_restart_read() bind(C, name="felib_cmp_fcs_f_restart_read")
    call restart_init()
    call rs%Open()
    if ( is3d ) then
      call rs%Read_var( MeshBase3D_DIMTYPEID_XYZ, "q", q3 )
      if ( qs2d ) then
        call rs%Read_var( MeshBase3D_DIMTYPEID_XY, "qs", qs2 )
      else
        call rs%Read_var( MeshBase3D_DIMTYPEID_XYZ, "qs", qs3 )
      end if
    else
      call rs%Read_var( MeshBase2D_DIMTYPEID_XY, "q", q2 )
      call rs%Read_var( MeshBase2D_DIMTYPEID_XY, "qs", qs2 )
    end if
    call rs%Close()
    call rs%Final()
    call FILE_restart_meshfield_finalize()
    return
  end subroutine felib_cmp_fcs_f_restart_read

  subroutine felib_cmp_fcs_f_final() bind(C, name="felib_cmp_fcs_f_final")
    if ( qs2d ) then
      call qs2%Final()
    else
      call qs3%Final()
    end if
    if ( is3d ) then
      call q3%Final()
      call mesh3D%Final()
      call elem3D%Final()
    else
      call q2%Final()
      call mesh2D%Final()
      call elem2D%Final()
    end if
    return
  end subroutine felib_cmp_fcs_f_final

end module compare_file_cubedsphere_f
