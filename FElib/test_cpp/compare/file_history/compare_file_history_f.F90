!-------------------------------------------------------------------------------
!> module compare_file_history_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_file_history.cpp
!!      (C++ main program), which compares the history files written by the C++
!!      layer (file/scale_file_history_meshfield) with those written by
!!      scale_file_history_meshfield of FElib Fortran:
!!
!!        felib_cmp_hist_f_init1d   LineElement, MeshLineDom1D (Generate), two fields,
!!                                  FILE_HISTORY_meshfield_setup and FILE_HISTORY_reg
!!        felib_cmp_hist_f_init2d   the same with QuadrilateralElement and MeshRectDom2D
!!        felib_cmp_hist_f_init3d   the same with HexahedralElement and MeshCubeDom3D, and
!!                                  a third field on its horizontal plane (MeshField2D)
!!        felib_cmp_hist_f_set      set the values of a field on a local mesh (from C++)
!!        felib_cmp_hist_f_put      FILE_HISTORY_meshfield_put of a field
!!        felib_cmp_hist_f_final    FILE_HISTORY_meshfield_finalize
!!
!!      The time manager and FILE_HISTORY_set_nowdate / _write are called by
!!      the C++ main program through the C binding, in both versions.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_file_history_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_prc, only: PRC_nprocs, PRC_myrank
  use scale_element_line, only: LineElement
  use scale_element_quadrilateral, only: QuadrilateralElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_linedom1d, only: MeshLineDom1D
  use scale_mesh_rectdom2d, only: MeshRectDom2D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_meshfield_base, only: MeshField1D, MeshField2D, MeshField3D
  implicit none
  private

  integer, parameter :: NFIELD = 2      !< fields of the mesh
  integer, parameter :: NFIELD_ALL = 3  !< with the field of the horizontal plane (3D only)
  integer, save :: ndim = 0
  type(LineElement), target, save :: elem1D
  type(MeshLineDom1D), target, save :: mesh1D
  type(MeshField1D), target, save :: fields1D(NFIELD)
  type(QuadrilateralElement), target, save :: elem2D
  type(MeshRectDom2D), target, save :: mesh2D
  type(MeshField2D), target, save :: fields2D(NFIELD)
  type(HexahedralElement), target, save :: elem3D
  type(MeshCubeDom3D), target, save :: mesh3D
  type(MeshField3D), target, save :: fields3D(NFIELD)
  type(MeshField2D), target, save :: field_h       !< on mesh3D%mesh2D
  integer, save :: hst_id(NFIELD_ALL)

contains

  !> Set up a 1D mesh, the fields and the history output.
  !! The fields are "q" (dimension type X) and "qx" (dimension type XT); q is
  !! also put as "qs" (X), the item of the field of the horizontal plane in 3D.
  subroutine felib_cmp_hist_f_init1d( NeG, PolyOrder, NLocalMeshPerPrc ) bind(C, name="felib_cmp_hist_f_init1d")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_setup
    use scale_file_history, only: FILE_HISTORY_reg
    integer(c_int), value :: NeG, PolyOrder, NLocalMeshPerPrc

    ndim = 1
    call elem1D%Init( int(PolyOrder), .false. )
    call mesh1D%Init( int(NeG), 0.0_RP, 1.0_RP, elem1D, int(NLocalMeshPerPrc) )
    call mesh1D%Generate()
    call fields1D(1)%Init( "q", "1", mesh1D )
    call fields1D(2)%Init( "qx", "m", mesh1D )

    call FILE_HISTORY_meshfield_setup( mesh1D )
    call FILE_HISTORY_reg( fields1D(1)%varname, "q", fields1D(1)%unit, hst_id(1), dim_type='X' )
    call FILE_HISTORY_reg( fields1D(2)%varname, "qx", fields1D(2)%unit, hst_id(2), dim_type='XT' )
    call FILE_HISTORY_reg( "qs", "qs", fields1D(1)%unit, hst_id(3), dim_type='X' )
    return
  end subroutine felib_cmp_hist_f_init1d

  !> Set up a 2D rectangular mesh of [0,1]x[0,2] (periodic), the fields and
  !! the history output. The fields are "q" (XY) and "qx" (XYT); q is also put
  !! as "qs" (XY).
  subroutine felib_cmp_hist_f_init2d( NeGX, NeGY, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY ) &
      bind(C, name="felib_cmp_hist_f_init2d")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_setup
    use scale_file_history, only: FILE_HISTORY_reg
    integer(c_int), value :: NeGX, NeGY, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY

    ndim = 2
    call elem2D%Init( int(PolyOrder), .false. )
    call mesh2D%Init( int(NeGX), int(NeGY), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, .true., .true., &
      elem2D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh2D%Generate()
    call fields2D(1)%Init( "q", "1", mesh2D )
    call fields2D(2)%Init( "qx", "m", mesh2D )

    call FILE_HISTORY_meshfield_setup( mesh2D_=mesh2D )
    call FILE_HISTORY_reg( fields2D(1)%varname, "q", fields2D(1)%unit, hst_id(1), dim_type='XY' )
    call FILE_HISTORY_reg( fields2D(2)%varname, "qx", fields2D(2)%unit, hst_id(2), dim_type='XYT' )
    call FILE_HISTORY_reg( "qs", "qs", fields2D(1)%unit, hst_id(3), dim_type='XY' )
    return
  end subroutine felib_cmp_hist_f_init2d

  !> Set up a 3D box mesh of [0,1]x[0,2]x[0,3] (periodic in x and y), the
  !! fields and the history output. The fields are "q" (XYZ), "qx" (XYZT) and
  !! "qs" (XY) on the horizontal plane.
  subroutine felib_cmp_hist_f_init3d( NeGX, NeGY, NeGZ, PolyOrder_h, PolyOrder_v, NLocalMeshPerPrc, NprcX, NprcY ) &
      bind(C, name="felib_cmp_hist_f_init3d")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_setup
    use scale_file_history, only: FILE_HISTORY_reg
    integer(c_int), value :: NeGX, NeGY, NeGZ, PolyOrder_h, PolyOrder_v, NLocalMeshPerPrc, NprcX, NprcY

    ndim = 3
    call elem3D%Init( int(PolyOrder_h), int(PolyOrder_v), .false. )
    call mesh3D%Init( int(NeGX), int(NeGY), int(NeGZ), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, 0.0_RP, 3.0_RP, &
      .true., .true., .false., elem3D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh3D%Generate()
    call fields3D(1)%Init( "q", "1", mesh3D )
    call fields3D(2)%Init( "qx", "m", mesh3D )
    call field_h%Init( "qs", "1", mesh3D%mesh2D )

    call FILE_HISTORY_meshfield_setup( mesh3D_=mesh3D )
    call FILE_HISTORY_reg( fields3D(1)%varname, "q", fields3D(1)%unit, hst_id(1), dim_type='XYZ' )
    call FILE_HISTORY_reg( fields3D(2)%varname, "qx", fields3D(2)%unit, hst_id(2), dim_type='XYZT' )
    call FILE_HISTORY_reg( field_h%varname, "qs", field_h%unit, hst_id(3), dim_type='XY' )
    return
  end subroutine felib_cmp_hist_f_init3d

  !> Set the values of field ifield (1 or 2; 3 for the field of the horizontal
  !! plane of the 3D mesh) on local mesh lcdomID (0-based; vals(Np, Ne)).
  subroutine felib_cmp_hist_f_set( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_hist_f_set")
    integer(c_int), value :: ifield, lcdomID, n
    real(c_double), intent(in) :: vals(n)

    integer :: Np, Ne, ke, ld

    ld = lcdomID + 1
    if ( ndim == 1 ) then
      Np = elem1D%Np
      Ne = mesh1D%lcmesh_list(ld)%Ne
      do ke = 1, Ne
        fields1D(ifield)%local(ld)%val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
      end do
      !$acc update device( fields1D(ifield)%local(ld)%val )
    else if ( ndim == 3 .and. ifield == 3 ) then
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
  end subroutine felib_cmp_hist_f_set

  !> Put field ifield to the history (3: qs; q in 1D and 2D).
  subroutine felib_cmp_hist_f_put( ifield ) bind(C, name="felib_cmp_hist_f_put")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_put
    integer(c_int), value :: ifield

    if ( ndim == 1 ) then
      call FILE_HISTORY_meshfield_put( hst_id(ifield), fields1D(merge(1, ifield, ifield == 3)) )
    else if ( ndim == 3 .and. ifield == 3 ) then
      call FILE_HISTORY_meshfield_put( hst_id(ifield), field_h )
    else if ( ndim == 3 ) then
      call FILE_HISTORY_meshfield_put( hst_id(ifield), fields3D(ifield) )
    else
      call FILE_HISTORY_meshfield_put( hst_id(ifield), fields2D(merge(1, ifield, ifield == 3)) )
    end if
    return
  end subroutine felib_cmp_hist_f_put

  subroutine felib_cmp_hist_f_final() bind(C, name="felib_cmp_hist_f_final")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_finalize
    integer :: i

    call FILE_HISTORY_meshfield_finalize()
    if ( ndim == 1 ) then
      do i = 1, NFIELD
        call fields1D(i)%Final()
      end do
      call mesh1D%Final()
      call elem1D%Final()
    else if ( ndim == 3 ) then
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
  end subroutine felib_cmp_hist_f_final

end module compare_file_history_f
