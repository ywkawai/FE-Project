!-------------------------------------------------------------------------------
!> module compare_file_monitor_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_file_monitor.cpp
!!      (C++ main program), which compares the monitor files written by the C++
!!      layer (file/scale_file_monitor_meshfield) with those written by
!!      scale_file_monitor_meshfield of FElib Fortran:
!!
!!        felib_cmp_monit_f_init2d  QuadrilateralElement, MeshRectDom2D (Generate),
!!                                  two fields, FILE_monitor_meshfield_setup,
!!                                  _set_dim and _reg
!!        felib_cmp_monit_f_init3d  the same with HexahedralElement and MeshCubeDom3D,
!!                                  and a third field on its horizontal plane (MeshField2D)
!!        felib_cmp_monit_f_set     set the values of a field on a local mesh (from C++)
!!        felib_cmp_monit_f_put     FILE_monitor_meshfield_put of a field
!!        felib_cmp_monit_f_write   FILE_monitor_meshfield_write
!!        felib_cmp_monit_f_final   FILE_monitor_meshfield_final
!!
!!      The time manager is driven by the C++ main program through the C
!!      binding, in both versions.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_file_monitor_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_prc, only: PRC_nprocs, PRC_myrank
  use scale_element_quadrilateral, only: QuadrilateralElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_rectdom2d, only: MeshRectDom2D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_meshfield_base, only: MeshField2D, MeshField3D
  implicit none
  private

  integer, parameter :: NFIELD = 2      !< fields of the mesh: q (Q), qt (QT)
  integer, parameter :: NFIELD_ALL = 3  !< with the field of the horizontal plane (QS; q in 2D)
  integer, parameter :: NITEM = 4       !< with an item that is not requested (QN)
  integer, save :: ndim = 0
  type(QuadrilateralElement), target, save :: elem2D
  type(MeshRectDom2D), target, save :: mesh2D
  type(MeshField2D), target, save :: fields2D(NFIELD)
  type(HexahedralElement), target, save :: elem3D
  type(MeshCubeDom3D), target, save :: mesh3D
  type(MeshField3D), target, save :: fields3D(NFIELD)
  type(MeshField2D), target, save :: field_h       !< on mesh3D%mesh2D
  integer, save :: monit_id(NITEM)

contains

  !> Register the items (the same in 2D and 3D).
  subroutine reg_items( dim_type, dim_type_h )
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_reg
    character(*), intent(in) :: dim_type, dim_type_h

    call FILE_monitor_meshfield_reg( 'Q',  'q',             '1', monit_id(1), dim_type=dim_type, is_tendency=.false. )
    call FILE_monitor_meshfield_reg( 'QT', 'q tendency',    '1', monit_id(2), dim_type=dim_type, is_tendency=.true. )
    call FILE_monitor_meshfield_reg( 'QS', 'q horizontal',  '1', monit_id(3), dim_type=dim_type_h, is_tendency=.false. )
    call FILE_monitor_meshfield_reg( 'QN', 'not requested', '1', monit_id(4), dim_type=dim_type, is_tendency=.false. )
    return
  end subroutine reg_items

  !> Set up a 2D rectangular mesh of [0,1]x[0,2] (periodic), the fields and
  !! the monitor output (dimension type ATM2D). q is also put as QS.
  subroutine felib_cmp_monit_f_init2d( NeGX, NeGY, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY, dt ) &
      bind(C, name="felib_cmp_monit_f_init2d")
    use scale_file_monitor_meshfield, only: &
      FILE_monitor_meshfield_setup, FILE_monitor_meshfield_set_dim
    integer(c_int), value :: NeGX, NeGY, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY
    real(c_double), value :: dt

    ndim = 2
    call elem2D%Init( int(PolyOrder), .false. )
    call mesh2D%Init( int(NeGX), int(NeGY), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, .true., .true., &
      elem2D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh2D%Generate()
    call fields2D(1)%Init( "q", "1", mesh2D )
    call fields2D(2)%Init( "qt", "1", mesh2D )

    call FILE_monitor_meshfield_setup( real(dt, DP) )
    call FILE_monitor_meshfield_set_dim( mesh2D, 'ATM2D' )
    call reg_items( 'ATM2D', 'ATM2D' )
    return
  end subroutine felib_cmp_monit_f_init2d

  !> Set up a 3D box mesh of [0,1]x[0,2]x[0,3] (periodic in x and y), the
  !! fields and the monitor output (dimension types ATM3D and, for the
  !! horizontal plane, ATM2D).
  subroutine felib_cmp_monit_f_init3d( NeGX, NeGY, NeGZ, PolyOrder_h, PolyOrder_v, NLocalMeshPerPrc, NprcX, NprcY, dt ) &
      bind(C, name="felib_cmp_monit_f_init3d")
    use scale_file_monitor_meshfield, only: &
      FILE_monitor_meshfield_setup, FILE_monitor_meshfield_set_dim
    integer(c_int), value :: NeGX, NeGY, NeGZ, PolyOrder_h, PolyOrder_v, NLocalMeshPerPrc, NprcX, NprcY
    real(c_double), value :: dt

    ndim = 3
    call elem3D%Init( int(PolyOrder_h), int(PolyOrder_v), .false. )
    call mesh3D%Init( int(NeGX), int(NeGY), int(NeGZ), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, 0.0_RP, 3.0_RP, &
      .true., .true., .false., elem3D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh3D%Generate()
    call fields3D(1)%Init( "q", "1", mesh3D )
    call fields3D(2)%Init( "qt", "1", mesh3D )
    call field_h%Init( "qs", "1", mesh3D%mesh2D )

    call FILE_monitor_meshfield_setup( real(dt, DP) )
    call FILE_monitor_meshfield_set_dim( mesh3D, 'ATM3D' )
    call FILE_monitor_meshfield_set_dim( mesh3D%mesh2D, 'ATM2D' )
    call reg_items( 'ATM3D', 'ATM2D' )
    return
  end subroutine felib_cmp_monit_f_init3d

  !> Set the values of field ifield (1 or 2; 3 for the field of the horizontal
  !! plane of the 3D mesh) on local mesh lcdomID (0-based; vals(Np, Ne)).
  subroutine felib_cmp_monit_f_set( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_monit_f_set")
    integer(c_int), value :: ifield, lcdomID, n
    real(c_double), intent(in) :: vals(n)

    integer :: Np, Ne, ke, ld

    ld = lcdomID + 1
    if ( ndim == 3 .and. ifield == 3 ) then
      Np = mesh3D%refElem2D%Np
      Ne = mesh3D%mesh2D%lcmesh_list(ld)%Ne
      do ke = 1, Ne
        field_h%local(ld)%val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
      end do
      !$acc update device( field_h%local(ld)%val )
    else if ( ndim == 3 ) then
      Np = elem3D%Np
      Ne = mesh3D%lcmesh_list(ld)%Ne
      do ke = 1, Ne
        fields3D(ifield)%local(ld)%val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
      end do
      !$acc update device( fields3D(ifield)%local(ld)%val )
    else
      Np = elem2D%Np
      Ne = mesh2D%lcmesh_list(ld)%Ne
      do ke = 1, Ne
        fields2D(ifield)%local(ld)%val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
      end do
      !$acc update device( fields2D(ifield)%local(ld)%val )
    end if
    return
  end subroutine felib_cmp_monit_f_set

  !> Put the item iitem (1: Q, 2: QT, 3: QS (q in 2D), 4: QN (q)).
  subroutine felib_cmp_monit_f_put( iitem ) bind(C, name="felib_cmp_monit_f_put")
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_put
    integer(c_int), value :: iitem

    if ( ndim == 3 .and. iitem == 3 ) then
      call FILE_monitor_meshfield_put( monit_id(iitem), field_h )
    else if ( ndim == 3 ) then
      call FILE_monitor_meshfield_put( monit_id(iitem), fields3D(merge(iitem, 1, iitem <= 2)) )
    else
      call FILE_monitor_meshfield_put( monit_id(iitem), fields2D(merge(iitem, 1, iitem <= 2)) )
    end if
    return
  end subroutine felib_cmp_monit_f_put

  !> The ID of the item iitem (to check that QN is not registered).
  function felib_cmp_monit_f_id( iitem ) result(id) bind(C, name="felib_cmp_monit_f_id")
    integer(c_int), value :: iitem
    integer(c_int) :: id
    id = int( monit_id(iitem), c_int )
  end function felib_cmp_monit_f_id

  subroutine felib_cmp_monit_f_write( nowstep ) bind(C, name="felib_cmp_monit_f_write")
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_write
    integer(c_int), value :: nowstep
    call FILE_monitor_meshfield_write( 'MAIN', int(nowstep) )
    return
  end subroutine felib_cmp_monit_f_write

  subroutine felib_cmp_monit_f_final() bind(C, name="felib_cmp_monit_f_final")
    use scale_file_monitor_meshfield, only: FILE_monitor_meshfield_final
    integer :: i

    call FILE_monitor_meshfield_final()
    if ( ndim == 3 ) then
      do i = 1, NFIELD
        call fields3D(i)%Final()
      end do
      call field_h%Final()
      call mesh3D%Final()
      call elem3D%Final()
    else
      do i = 1, NFIELD
        call fields2D(i)%Final()
      end do
      call mesh2D%Final()
      call elem2D%Final()
    end if
    return
  end subroutine felib_cmp_monit_f_final

end module compare_file_monitor_f
