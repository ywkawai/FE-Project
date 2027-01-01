!-------------------------------------------------------------------------------
!> module compare_file_restart_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_file_restart.cpp
!!      (C++ main program), which compares the restart files written and read
!!      by the C++ layer (file/scale_file_restart_meshfield) with those of
!!      scale_file_restart_meshfield of FElib Fortran:
!!
!!        felib_cmp_rs_f_init2d/3d  FILE_restart_meshfield_setup, the elements,
!!                                  the meshes, the fields and the three
!!                                  components: ATMOS and OCEAN (Init1, the main
!!                                  file), RD (Init2, its own file rd_basename)
!!        felib_cmp_rs_f_set / _get set / get the values of a field on a local mesh
!!        felib_cmp_rs_f_write      for all the components, Create and Def_var,
!!                                  then End_def and Write_var, then Close (as the
!!                                  driver of atm_nonhydro3d)
!!        felib_cmp_rs_f_read       for all the components, Open, Read_Var, Close
!!        felib_cmp_rs_f_final      Final of everything, FILE_restart_meshfield_finalize
!!
!!      The fields (ifield) are 1: a (ATMOS), 2: as (ATMOS; 3D: on the horizontal
!!      plane), 3: sst (OCEAN, on the 2D mesh_b), 4: p (RD).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_file_restart_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io, only: H_LONG
  use scale_prc, only: PRC_nprocs, PRC_myrank
  use scale_element_quadrilateral, only: QuadrilateralElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_rectdom2d, only: MeshRectDom2D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_mesh_base2d, only: MeshBase2D_DIMTYPEID_XY
  use scale_mesh_base3d, only: MeshBase3D_DIMTYPEID_XY, MeshBase3D_DIMTYPEID_XYZ
  use scale_meshfield_base, only: MeshField2D, MeshField3D
  use scale_file_restart_meshfield, only: &
    FILE_restart_meshfield_component, &
    FILE_restart_meshfield_setup, FILE_restart_meshfield_finalize
  implicit none
  private

  integer, save :: ndim = 0
  type(QuadrilateralElement), target, save :: elem2D
  type(HexahedralElement), target, save :: elem3D
  type(MeshRectDom2D), target, save :: mesh2D, mesh2D_b
  type(MeshCubeDom3D), target, save :: mesh3D
  type(MeshField2D), target, save :: a2D, as2D, sst, p2D
  type(MeshField3D), target, save :: a3D, p3D
  type(FILE_restart_meshfield_component), save :: rs_atm, rs_ocn, rs_rd

contains

  !> Init2 of RD: its own file rd_basename (input and output, no time label),
  !! title "RD", data type REAL4.
  subroutine init_rd( rd_basename, mesh2D_rd, mesh3D_rd )
    use scale_cbind_scalelib, only: FElib_cbind_cstr_to_fstr
    character(kind=c_char), intent(in) :: rd_basename(*)
    class(MeshRectDom2D), target, optional, intent(in) :: mesh2D_rd
    class(MeshCubeDom3D), target, optional, intent(in) :: mesh3D_rd
    character(len=H_LONG) :: rd_
    call FElib_cbind_cstr_to_fstr( rd_basename, rd_ )
    call rs_rd%Init( "RD", rd_, .false., rd_, .false., "REAL4", "RD", 1, "", &
      mesh2D=mesh2D_rd, mesh3D=mesh3D_rd )
    return
  end subroutine init_rd

  !> 2D: ATMOS on [0,1]x[0,2] (NeGX x NeGY), OCEAN on [0,2]x[0,1] (NeGX_b x NeGY_b,
  !! postfix "_oc"), RD on the mesh of ATMOS.
  subroutine felib_cmp_rs_f_init2d( NeGX, NeGY, NeGX_b, NeGY_b, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY, &
      rd_basename ) bind(C, name="felib_cmp_rs_f_init2d")
    integer(c_int), value :: NeGX, NeGY, NeGX_b, NeGY_b, PolyOrder, NLocalMeshPerPrc, NprcX, NprcY
    character(kind=c_char), intent(in) :: rd_basename(*)

    ndim = 2
    call FILE_restart_meshfield_setup()
    call elem2D%Init( int(PolyOrder), .false. )
    call mesh2D%Init( int(NeGX), int(NeGY), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, .true., .true., &
      elem2D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh2D%Generate()
    call init_mesh_b( NeGX_b, NeGY_b, NLocalMeshPerPrc, NprcX, NprcY )
    call a2D%Init( "a", "1", mesh2D )
    call as2D%Init( "as", "m", mesh2D )
    call sst%Init( "sst", "K", mesh2D_b )
    call p2D%Init( "p", "Pa", mesh2D )
    call rs_atm%Init( "ATMOS", 2, mesh2D=mesh2D )
    call rs_ocn%Init( "OCEAN", 1, "_oc", mesh2D=mesh2D_b )
    call init_rd( rd_basename, mesh2D_rd=mesh2D )
    return
  end subroutine felib_cmp_rs_f_init2d

  !> 3D: ATMOS on [0,1]x[0,2]x[0,3], OCEAN on the 2D mesh [0,2]x[0,1] (postfix
  !! "_oc"), RD on the mesh of ATMOS.
  subroutine felib_cmp_rs_f_init3d( NeGX, NeGY, NeGZ, NeGX_b, NeGY_b, PolyOrder_h, PolyOrder_v, &
      NLocalMeshPerPrc, NprcX, NprcY, rd_basename ) bind(C, name="felib_cmp_rs_f_init3d")
    integer(c_int), value :: NeGX, NeGY, NeGZ, NeGX_b, NeGY_b, PolyOrder_h, PolyOrder_v
    integer(c_int), value :: NLocalMeshPerPrc, NprcX, NprcY
    character(kind=c_char), intent(in) :: rd_basename(*)

    ndim = 3
    call FILE_restart_meshfield_setup()
    call elem3D%Init( int(PolyOrder_h), int(PolyOrder_v), .false. )
    call elem2D%Init( int(PolyOrder_h), .false. )
    call mesh3D%Init( int(NeGX), int(NeGY), int(NeGZ), 0.0_RP, 1.0_RP, 0.0_RP, 2.0_RP, 0.0_RP, 3.0_RP, &
      .true., .true., .false., elem3D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh3D%Generate()
    call init_mesh_b( NeGX_b, NeGY_b, NLocalMeshPerPrc, NprcX, NprcY )
    call a3D%Init( "a", "1", mesh3D )
    call as2D%Init( "as", "m", mesh3D%mesh2D )
    call sst%Init( "sst", "K", mesh2D_b )
    call p3D%Init( "p", "Pa", mesh3D )
    call rs_atm%Init( "ATMOS", 2, mesh3D=mesh3D )
    call rs_ocn%Init( "OCEAN", 1, "_oc", mesh2D=mesh2D_b )
    call init_rd( rd_basename, mesh3D_rd=mesh3D )
    return
  end subroutine felib_cmp_rs_f_init3d

  subroutine init_mesh_b( NeGX_b, NeGY_b, NLocalMeshPerPrc, NprcX, NprcY )
    integer(c_int), intent(in) :: NeGX_b, NeGY_b, NLocalMeshPerPrc, NprcX, NprcY
    call mesh2D_b%Init( int(NeGX_b), int(NeGY_b), 0.0_RP, 2.0_RP, 0.0_RP, 1.0_RP, .true., .true., &
      elem2D, int(NLocalMeshPerPrc), int(NprcX), int(NprcY), PRC_nprocs, PRC_myrank )
    call mesh2D_b%Generate()
    return
  end subroutine init_mesh_b

  !> The values val(Np, NeA) of field ifield on local mesh lcdomID (0-based).
  function local_val( ifield, lcdomID ) result( val )
    integer, intent(in) :: ifield, lcdomID
    real(RP), pointer :: val(:,:)
    integer :: ld
    ld = lcdomID + 1
    select case ( ifield )
    case ( 1 )
      if ( ndim == 2 ) then
        val => a2D%local(ld)%val
      else
        val => a3D%local(ld)%val
      end if
    case ( 2 )
      val => as2D%local(ld)%val
    case ( 3 )
      val => sst%local(ld)%val
    case default
      if ( ndim == 2 ) then
        val => p2D%local(ld)%val
      else
        val => p3D%local(ld)%val
      end if
    end select
  end function local_val

  !> Set the values of field ifield on local mesh lcdomID (vals(Np, Ne)).
  subroutine felib_cmp_rs_f_set( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_rs_f_set")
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
  end subroutine felib_cmp_rs_f_set

  !> Get the values of field ifield on local mesh lcdomID (vals(Np, Ne)).
  subroutine felib_cmp_rs_f_get( ifield, lcdomID, vals, n ) bind(C, name="felib_cmp_rs_f_get")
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
  end subroutine felib_cmp_rs_f_get

  !> Write the restart data of all the components.
  subroutine felib_cmp_rs_f_write() bind(C, name="felib_cmp_rs_f_write")
    integer :: dt_main, dt_h

    if ( ndim == 2 ) then
      dt_main = MeshBase2D_DIMTYPEID_XY
      dt_h    = MeshBase2D_DIMTYPEID_XY
    else
      dt_main = MeshBase3D_DIMTYPEID_XYZ
      dt_h    = MeshBase3D_DIMTYPEID_XY
    end if
    ! prep
    call rs_atm%Create()
    if ( ndim == 2 ) then
      call rs_atm%Def_var( a2D, "variable a", 1, dt_main )
    else
      call rs_atm%Def_var( a3D, "variable a", 1, dt_main )
    end if
    call rs_atm%Def_var( as2D, "variable as", 2, dt_h )
    call rs_ocn%Create()
    call rs_ocn%Def_var( sst, "sea surface temperature", 1, MeshBase2D_DIMTYPEID_XY )
    call rs_rd%Create()
    if ( ndim == 2 ) then
      call rs_rd%Def_var( p2D, "pressure", 1, dt_main )
    else
      call rs_rd%Def_var( p3D, "pressure", 1, dt_main )
    end if
    ! write
    call rs_atm%End_def()
    if ( ndim == 2 ) then
      call rs_atm%Write_var( 1, a2D )
    else
      call rs_atm%Write_var( 1, a3D )
    end if
    call rs_atm%Write_var( 2, as2D )
    call rs_ocn%End_def()
    call rs_ocn%Write_var( 1, sst )
    call rs_rd%End_def()
    if ( ndim == 2 ) then
      call rs_rd%Write_var( 1, p2D )
    else
      call rs_rd%Write_var( 1, p3D )
    end if
    ! post
    call rs_atm%Close()
    call rs_ocn%Close()
    call rs_rd%Close()
    return
  end subroutine felib_cmp_rs_f_write

  !> Read the restart data of all the components.
  subroutine felib_cmp_rs_f_read() bind(C, name="felib_cmp_rs_f_read")
    call rs_atm%Open()
    if ( ndim == 2 ) then
      call rs_atm%Read_var( MeshBase2D_DIMTYPEID_XY, "a", a2D )
      call rs_atm%Read_var( MeshBase2D_DIMTYPEID_XY, "as", as2D )
    else
      call rs_atm%Read_var( MeshBase3D_DIMTYPEID_XYZ, "a", a3D )
      call rs_atm%Read_var( MeshBase3D_DIMTYPEID_XY, "as", as2D )
    end if
    call rs_atm%Close()
    call rs_ocn%Open()
    call rs_ocn%Read_var( MeshBase2D_DIMTYPEID_XY, "sst", sst )
    call rs_ocn%Close()
    call rs_rd%Open()
    if ( ndim == 2 ) then
      call rs_rd%Read_var( MeshBase2D_DIMTYPEID_XY, "p", p2D )
    else
      call rs_rd%Read_var( MeshBase3D_DIMTYPEID_XYZ, "p", p3D )
    end if
    call rs_rd%Close()
    return
  end subroutine felib_cmp_rs_f_read

  subroutine felib_cmp_rs_f_final() bind(C, name="felib_cmp_rs_f_final")
    call rs_rd%Final()
    call rs_ocn%Final()
    call rs_atm%Final()
    call FILE_restart_meshfield_finalize()
    call sst%Final()
    call as2D%Final()
    call mesh2D_b%Final()
    if ( ndim == 2 ) then
      call a2D%Final()
      call p2D%Final()
      call mesh2D%Final()
    else
      call a3D%Final()
      call p3D%Final()
      call mesh3D%Final()
      call elem3D%Final()
    end if
    call elem2D%Final()
    return
  end subroutine felib_cmp_rs_f_final

end module compare_file_restart_f
