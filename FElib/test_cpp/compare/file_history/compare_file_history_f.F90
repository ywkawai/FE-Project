!-------------------------------------------------------------------------------
!> module compare_file_history_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_file_history.cpp
!!      (C++ main program), which compares the history files written by the C++
!!      layer (file/scale_file_history_meshfield) with those written by
!!      scale_file_history_meshfield of FElib Fortran:
!!
!!        felib_cmp_hist_f_init     LineElement, MeshLineDom1D (Generate), two fields,
!!                                  FILE_HISTORY_meshfield_setup and FILE_HISTORY_reg
!!        felib_cmp_hist_f_put      set the values of a field (from C++) and
!!                                  FILE_HISTORY_meshfield_put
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
  use scale_element_line, only: LineElement
  use scale_mesh_linedom1d, only: MeshLineDom1D
  use scale_meshfield_base, only: MeshField1D
  implicit none
  private

  integer, parameter :: NFIELD = 2
  type(LineElement), target, save :: elem
  type(MeshLineDom1D), target, save :: mesh
  type(MeshField1D), target, save :: fields(NFIELD)
  integer, save :: hst_id(NFIELD)

contains

  !> Set up the mesh, the fields and the history output.
  !! The fields are "q" (dimension type X) and "qx" (dimension type XT).
  subroutine felib_cmp_hist_f_init( NeG, PolyOrder ) bind(C, name="felib_cmp_hist_f_init")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_setup
    use scale_file_history, only: FILE_HISTORY_reg
    integer(c_int), value :: NeG, PolyOrder

    call elem%Init( int(PolyOrder), .false. )
    call mesh%Init( int(NeG), 0.0_RP, 1.0_RP, elem, 1 )
    call mesh%Generate()
    call fields(1)%Init( "q", "1", mesh )
    call fields(2)%Init( "qx", "m", mesh )

    call FILE_HISTORY_meshfield_setup( mesh )
    call FILE_HISTORY_reg( fields(1)%varname, "q", fields(1)%unit, hst_id(1), dim_type='X' )
    call FILE_HISTORY_reg( fields(2)%varname, "qx", fields(2)%unit, hst_id(2), dim_type='XT' )
    return
  end subroutine felib_cmp_hist_f_init

  !> Set the values of field ifield (1 or 2) on local mesh 1 (vals(Np, Ne))
  !! and put it to the history.
  subroutine felib_cmp_hist_f_put( ifield, vals, n ) bind(C, name="felib_cmp_hist_f_put")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_put
    integer(c_int), value :: ifield, n
    real(c_double), intent(in) :: vals(n)

    integer :: Np, Ne, ke

    Np = elem%Np
    Ne = mesh%lcmesh_list(1)%Ne
    do ke = 1, Ne
      fields(ifield)%local(1)%val(:,ke) = vals(1+(ke-1)*Np:ke*Np)
    end do
    !$acc update device( fields(ifield)%local(1)%val )
    call FILE_HISTORY_meshfield_put( hst_id(ifield), fields(ifield) )
    return
  end subroutine felib_cmp_hist_f_put

  subroutine felib_cmp_hist_f_final() bind(C, name="felib_cmp_hist_f_final")
    use scale_file_history_meshfield, only: FILE_HISTORY_meshfield_finalize
    integer :: i

    call FILE_HISTORY_meshfield_finalize()
    do i = 1, NFIELD
      call fields(i)%Final()
    end do
    call mesh%Final()
    call elem%Final()
    return
  end subroutine felib_cmp_hist_f_final

end module compare_file_history_f
