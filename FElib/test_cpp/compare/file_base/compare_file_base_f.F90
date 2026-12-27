!-------------------------------------------------------------------------------
!> module compare_file_base_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_file_base.cpp
!!      (C++ main program), which compares the netCDF files written and read
!!      by the C++ layer (file/scale_file_base_meshfield) with those of
!!      scale_file_base_meshfield of FElib Fortran:
!!
!!        felib_cmp_fb_f_init1d/2d/3d  the elements, the meshes, the fields and
!!                                     the file object (FILE_base_meshfield%Init,
!!                                     and Register_comp of a second component in 2D/3D)
!!        felib_cmp_fb_f_set / _get    set / get the values of a field on a local mesh
!!        felib_cmp_fb_f_create        Create, Def_Var of all the fields, End_def,
!!                                     Put_GlobalAttribute_time
!!        felib_cmp_fb_f_write         Write_var of a field
!!        felib_cmp_fb_f_open          Open
!!        felib_cmp_fb_f_read          Read_Var of a field (into the field)
!!        felib_cmp_fb_f_read_local    Read_Var of a field with its first local mesh
!!                                     (with OpenACC, both also update the device
!!                                     where FElib Fortran does not: 1D, local mesh)
!!        felib_cmp_fb_f_step_size     Get_VarStepSize
!!        felib_cmp_fb_f_close         Close
!!        felib_cmp_fb_f_final         Final of everything
!!
!!      The fields (ifield) are 1: q, 2: qx (REAL4), 3: qt (with a time
!!      dimension), 4: qs (3D: on the horizontal plane; 1D, 2D: unused),
!!      5: p (the field of the second component; 2D and 3D only).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_file_base_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io, only: H_SHORT, H_LONG
  use scale_prc, only: PRC_nprocs, PRC_myrank
  use scale_element_base, only: ElementBase
  use scale_element_line, only: LineElement
  use scale_element_quadrilateral, only: QuadrilateralElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_linedom1d, only: MeshLineDom1D
  use scale_mesh_rectdom2d, only: MeshRectDom2D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_mesh_base1d, only: MeshBase1D_DIMTYPEID_X
  use scale_mesh_base2d, only: MeshBase2D_DIMTYPEID_XY
  use scale_mesh_base3d, only: MeshBase3D_DIMTYPEID_XY, MeshBase3D_DIMTYPEID_XYZ
  use scale_meshfield_base, only: MeshFieldBase, MeshField1D, MeshField2D, MeshField3D
  use scale_file_base_meshfield, only: FILE_base_meshfield
  implicit none
  private

  integer, parameter :: NFIELD = 5
  integer, save :: ndim = 0
  type(LineElement), target, save :: elem1D
  type(MeshLineDom1D), target, save :: mesh1D
  type(MeshField1D), target, save :: f1D(3)
  type(QuadrilateralElement), target, save :: elem2D
  type(MeshRectDom2D), target, save :: mesh2D, mesh2D_b
  type(MeshField2D), target, save :: f2D(3), p2D
  type(HexahedralElement), target, save :: elem3D
  type(MeshCubeDom3D), target, save :: mesh3D, mesh3D_b
  type(MeshField3D), target, save :: f3D(3), p3D
  type(MeshField2D), target, save :: qs3D            !< on mesh3D%mesh2D
  type(FILE_base_meshfield), save :: file
  integer, save :: comp_b = -1                         !< ID of the second component

contains

  !> 1D: [0,1], NeG elements; one component.
  subroutine felib_cmp_fb_f_init1d( NeG, PolyOrder, NLocalMeshPerPrc ) bind(C, name="felib_cmp_fb_f_init1d")
    integer(c_int), value :: NeG, PolyOrder, NLocalMeshPerPrc

    ndim = 1
    call elem1D%Init( int(PolyOrder), .false. )
    call mesh1D%Init( int(NeG), 0.0_RP, 1.0_RP, elem1D, int(NLocalMeshPerPrc) )
    call mesh1D%Generate()
    call f1D(1)%Init( "q", "1", mesh1D )
    call f1D(2)%Init( "qx", "m", mesh1D )
    call f1D(3)%Init( "qt", "1", mesh1D )
    call file%Init( 3, "MAIN", "", mesh1D=mesh1D )
    return
  end subroutine felib_cmp_fb_f_init1d

  !> 2D: [0,1]x[0,2] (periodic); the second component (postfix "_b") on
  !! [0,2]x[0,1] with NeGX_b x NeGY_b elements.
  subroutine felib_cmp_fb_f_init2d( NeGX, NeGY, NeGX_b, NeGY_b, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY ) &
      bind(C, name="felib_cmp_fb_f_init2d")
    integer(c_int), value :: NeGX, NeGY, NeGX_b, NeGY_b, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY

    ndim = 2
    call elem2D%Init( int(PolyOrder), .false. )
    call mesh2D%Init( int(NeGX), int(NeGY), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, .true., .true., &
      elem2D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh2D%Generate()
    call mesh2D_b%Init( int(NeGX_b), int(NeGY_b), 0.0_RP, 2.0_RP, 0.0_RP, 1.0_RP, .true., .true., &
      elem2D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh2D_b%Generate()
    call f2D(1)%Init( "q", "1", mesh2D )
    call f2D(2)%Init( "qx", "m", mesh2D )
    call f2D(3)%Init( "qt", "1", mesh2D )
    call p2D%Init( "p", "Pa", mesh2D_b )
    call file%Init( 3, "MAIN", "", mesh2D=mesh2D )
    call file%Register_comp( comp_b, "SECOND", 1, "_b", mesh2D=mesh2D_b )
    return
  end subroutine felib_cmp_fb_f_init2d

  !> 3D: [0,1]x[0,2]x[0,3] (periodic in x and y); the second component
  !! (postfix "_b") on [0,2]x[0,1]x[0,1].
  subroutine felib_cmp_fb_f_init3d( NeGX, NeGY, NeGZ, NeGX_b, NeGY_b, NeGZ_b, PolyOrder_h, PolyOrder_v, &
      NLocalMeshPerPrc, NprcX, NprcY ) bind(C, name="felib_cmp_fb_f_init3d")
    integer(c_int), value :: NeGX, NeGY, NeGZ, NeGX_b, NeGY_b, NeGZ_b, PolyOrder_h, PolyOrder_v
    integer(c_int), value :: NLocalMeshPerPrc, NprcX, NprcY

    ndim = 3
    call elem3D%Init( int(PolyOrder_h), int(PolyOrder_v), .false. )
    call mesh3D%Init( int(NeGX), int(NeGY), int(NeGZ), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, 0.0_RP, 3.0_RP, &
      .true., .true., .false., elem3D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh3D%Generate()
    call mesh3D_b%Init( int(NeGX_b), int(NeGY_b), int(NeGZ_b), 0.0_RP, 2.0_RP, 0.0_RP, 1.0_RP, 0.0_RP, 1.0_RP, &
      .true., .true., .false., elem3D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh3D_b%Generate()
    call f3D(1)%Init( "q", "1", mesh3D )
    call f3D(2)%Init( "qx", "m", mesh3D )
    call f3D(3)%Init( "qt", "1", mesh3D )
    call qs3D%Init( "qs", "1", mesh3D%mesh2D )
    call p3D%Init( "p", "Pa", mesh3D_b )
    call file%Init( 4, "MAIN", "", mesh3D=mesh3D )
    call file%Register_comp( comp_b, "SECOND", 1, "_b", mesh3D=mesh3D_b )
    return
  end subroutine felib_cmp_fb_f_init3d

  !> The values val(Np, NeA) of field ifield on local mesh lcdomID (0-based).
  function local_val( ifield, lcdomID ) result( val )
    integer, intent(in) :: ifield, lcdomID
    real(RP), pointer :: val(:,:)
    integer :: ld
    ld = lcdomID + 1
    select case ( ndim )
    case ( 1 )
      val => f1D(ifield)%local(ld)%val
    case ( 2 )
      if ( ifield == 5 ) then
        val => p2D%local(ld)%val
      else
        val => f2D(ifield)%local(ld)%val
      end if
    case default
      if ( ifield == 5 ) then
        val => p3D%local(ld)%val
      else if ( ifield == 4 ) then
        val => qs3D%local(ld)%val
      else
        val => f3D(ifield)%local(ld)%val
      end if
    end select
  end function local_val

  !> Set the values of field ifield on local mesh lcdomID (vals(Np, Ne)).
  subroutine felib_cmp_fb_f_set( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_fb_f_set")
    integer(c_int), value :: ifield, lcdomID, n
    real(c_double), intent(in) :: vals(n)
    real(RP), pointer :: val(:,:)
    integer :: Np, Ne, ke

    val => local_val( int(ifield), int(lcdomID) )
    Np = size(val, 1)
    Ne = n / Np
    do ke = 1, Ne
      val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
    end do
    !$acc update device( val )
    return
  end subroutine felib_cmp_fb_f_set

  !> Get the values of field ifield on local mesh lcdomID (vals(Np, Ne)).
  subroutine felib_cmp_fb_f_get( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_fb_f_get")
    integer(c_int), value :: ifield, lcdomID, n
    real(c_double), intent(out) :: vals(n)
    real(RP), pointer :: val(:,:)
    integer :: Np, Ne, ke

    val => local_val( int(ifield), int(lcdomID) )
    !$acc update host( val )
    Np = size(val, 1)
    Ne = n / Np
    do ke = 1, Ne
      vals(1+(ke-1)*Np:ke*Np) = val(:,ke)
    end do
    return
  end subroutine felib_cmp_fb_f_get

  !> Create the file, define all the variables (q: REAL8, qx: REAL4, qt: with
  !! the time interval timeinv, qs, p) and write the time attributes.
  subroutine felib_cmp_fb_f_create( basename, timeinv, date, subsec ) bind(C, name="felib_cmp_fb_f_create")
    use scale_cbind_scalelib, only: FElib_cbind_cstr_to_fstr
    character(kind=c_char), intent(in) :: basename(*)
    real(c_double), value :: timeinv
    integer(c_int), intent(in) :: date(6)
    real(c_double), value :: subsec
    character(len=H_LONG) :: basename_
    logical :: existed
    integer :: dt_main, dt_h

    call FElib_cbind_cstr_to_fstr( basename, basename_ )
    call file%Create( basename_, "compare_file_base", "REAL8", existed, myrank=PRC_myrank )
    select case ( ndim )
    case ( 1 )
      dt_main = MeshBase1D_DIMTYPEID_X
      call file%Def_Var( f1D(1), "q",  1, dt_main, "REAL8" )
      call file%Def_Var( f1D(2), "qx", 2, dt_main, "REAL4", standard_name="qx_standard" )
      call file%Def_Var( f1D(3), "qt", 3, dt_main, "REAL8", timeinv=real(timeinv, DP) )
    case ( 2 )
      dt_main = MeshBase2D_DIMTYPEID_XY
      call file%Def_Var( f2D(1), "q",  1, dt_main, "REAL8" )
      call file%Def_Var( f2D(2), "qx", 2, dt_main, "REAL4", standard_name="qx_standard" )
      call file%Def_Var( f2D(3), "qt", 3, dt_main, "REAL8", timeinv=real(timeinv, DP) )
      call file%Def_Var( p2D, "p", 1, dt_main, "REAL8", comp_id=comp_b )
    case default
      dt_main = MeshBase3D_DIMTYPEID_XYZ
      dt_h = MeshBase3D_DIMTYPEID_XY
      call file%Def_Var( f3D(1), "q",  1, dt_main, "REAL8" )
      call file%Def_Var( f3D(2), "qx", 2, dt_main, "REAL4", standard_name="qx_standard" )
      call file%Def_Var( f3D(3), "qt", 3, dt_main, "REAL8", timeinv=real(timeinv, DP) )
      call file%Def_Var( qs3D, "qs", 4, dt_h, "REAL8" )
      call file%Def_Var( p3D, "p", 1, dt_main, "REAL8", comp_id=comp_b )
    end select
    call file%End_def()
    call file%Put_GlobalAttribute_time( int(date(:)), real(subsec, DP) )
    return
  end subroutine felib_cmp_fb_f_create

  !> Write field ifield (its variable) for the time interval [sec_str, sec_end].
  subroutine felib_cmp_fb_f_write( ifield, sec_str, sec_end ) bind(C, name="felib_cmp_fb_f_write")
    integer(c_int), value :: ifield
    real(c_double), value :: sec_str, sec_end
    real(DP) :: s, e
    s = real( sec_str, DP ); e = real( sec_end, DP )
    select case ( ndim )
    case ( 1 )
      call file%Write_var1D( int(ifield), f1D(ifield), s, e )
    case ( 2 )
      if ( ifield == 5 ) then
        call file%Write_var2D( 1, p2D, s, e, comp_id=comp_b )
      else
        call file%Write_var2D( int(ifield), f2D(ifield), s, e )
      end if
    case default
      if ( ifield == 5 ) then
        call file%Write_var3D( 1, p3D, s, e, comp_id=comp_b )
      else if ( ifield == 4 ) then
        call file%Write_var2D( 4, qs3D, s, e )
      else
        call file%Write_var3D( int(ifield), f3D(ifield), s, e )
      end if
    end select
    return
  end subroutine felib_cmp_fb_f_write

  subroutine felib_cmp_fb_f_open( basename ) bind(C, name="felib_cmp_fb_f_open")
    use scale_cbind_scalelib, only: FElib_cbind_cstr_to_fstr
    character(kind=c_char), intent(in) :: basename(*)
    character(len=H_LONG) :: basename_
    call FElib_cbind_cstr_to_fstr( basename, basename_ )
    call file%Open( basename_, myrank=PRC_myrank )
    return
  end subroutine felib_cmp_fb_f_open

  !> Read the variable of field ifield into the field (step: from 1; < 1: not given).
  subroutine felib_cmp_fb_f_read( ifield, step ) bind(C, name="felib_cmp_fb_f_read")
    integer(c_int), value :: ifield, step
    character(len=H_SHORT) :: vname
    integer, allocatable :: step_
    if ( step >= 1 ) then
      allocate( step_ )
      step_ = int( step )
    end if
    select case ( ndim )
    case ( 1 )
      vname = f1D(ifield)%varname
      call file%Read_Var( MeshBase1D_DIMTYPEID_X, vname, f1D(ifield), step=step_ )
      ! read_var1d of FElib Fortran does not update the device (read_var2d/3d do)
      call update_device( int(ifield) )
    case ( 2 )
      if ( ifield == 5 ) then
        call file%Read_Var( MeshBase2D_DIMTYPEID_XY, "p", p2D, step=step_, comp_id=comp_b )
      else
        vname = f2D(ifield)%varname
        call file%Read_Var( MeshBase2D_DIMTYPEID_XY, vname, f2D(ifield), step=step_ )
      end if
    case default
      if ( ifield == 5 ) then
        call file%Read_Var( MeshBase3D_DIMTYPEID_XYZ, "p", p3D, step=step_, comp_id=comp_b )
      else if ( ifield == 4 ) then
        call file%Read_Var( MeshBase3D_DIMTYPEID_XY, "qs", qs3D, step=step_ )
      else
        vname = f3D(ifield)%varname
        call file%Read_Var( MeshBase3D_DIMTYPEID_XYZ, vname, f3D(ifield), step=step_ )
      end if
    end select
    return
  end subroutine felib_cmp_fb_f_read

  !> Read the variable of field ifield (1-3) into its first local mesh, at the
  !! offset 0 (one local mesh per process).
  subroutine felib_cmp_fb_f_read_local( ifield ) bind(C, name="felib_cmp_fb_f_read_local")
    integer(c_int), value :: ifield
    character(len=H_SHORT) :: vname
    select case ( ndim )
    case ( 1 )
      vname = f1D(ifield)%varname
      call file%Read_Var( MeshBase1D_DIMTYPEID_X, vname, mesh1D%lcmesh_list(1), 0, f1D(ifield)%local(1)%val )
    case ( 2 )
      vname = f2D(ifield)%varname
      call file%Read_Var( MeshBase2D_DIMTYPEID_XY, vname, mesh2D%lcmesh_list(1), 0, 0, f2D(ifield)%local(1)%val )
    case default
      vname = f3D(ifield)%varname
      call file%Read_Var( MeshBase3D_DIMTYPEID_XYZ, vname, mesh3D%lcmesh_list(1), 0, 0, 0, f3D(ifield)%local(1)%val )
    end select
    ! the reading into an array does not update the device
    call update_device( int(ifield) )
    return
  end subroutine felib_cmp_fb_f_read_local

  !> Copy the values of field ifield on its first local mesh to the device.
  subroutine update_device( ifield )
    integer, intent(in) :: ifield
    real(RP), pointer :: val(:,:)
    val => local_val( ifield, 0 )
    !$acc update device( val )
    return
  end subroutine update_device

  function felib_cmp_fb_f_step_size( ifield ) result( len ) bind(C, name="felib_cmp_fb_f_step_size")
    integer(c_int), value :: ifield
    integer(c_int) :: len
    integer :: len_
    character(len=H_SHORT) :: vname
    select case ( ndim )
    case ( 1 )
      vname = f1D(ifield)%varname
    case ( 2 )
      vname = f2D(ifield)%varname
    case default
      vname = f3D(ifield)%varname
    end select
    call file%Get_VarStepSize( vname, len_ )
    len = int( len_, c_int )
  end function felib_cmp_fb_f_step_size

  subroutine felib_cmp_fb_f_close() bind(C, name="felib_cmp_fb_f_close")
    call file%Close()
    return
  end subroutine felib_cmp_fb_f_close

  subroutine felib_cmp_fb_f_final() bind(C, name="felib_cmp_fb_f_final")
    integer :: i
    call file%Final()
    select case ( ndim )
    case ( 1 )
      do i = 1, 3
        call f1D(i)%Final()
      end do
      call mesh1D%Final()
      call elem1D%Final()
    case ( 2 )
      do i = 1, 3
        call f2D(i)%Final()
      end do
      call p2D%Final()
      call mesh2D_b%Final()
      call mesh2D%Final()
      call elem2D%Final()
    case default
      do i = 1, 3
        call f3D(i)%Final()
      end do
      call qs3D%Final()
      call p3D%Final()
      call mesh3D_b%Final()
      call mesh3D%Final()
      call elem3D%Final()
    end select
    return
  end subroutine felib_cmp_fb_f_final

end module compare_file_base_f
