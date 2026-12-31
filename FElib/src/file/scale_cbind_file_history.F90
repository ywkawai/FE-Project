!-------------------------------------------------------------------------------
!> module FElib / File / C binding to the history output
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib
!!      (FElib/src_cpp, file/scale_file_history_meshfield.hpp) writes history
!!      files with the SCALE library (scale_file_history): the setup of
!!      FILE_HISTORY_meshfield_setup that does not depend on the mesh (the
!!      title, the start time and the calendar), and FILE_HISTORY_Set_Dim,
!!      _Set_Axis, _reg, _query, _put (1D, 2D, 3D), _Set_NowDate, _write and _finalize.
!!      The C++ side computes the dimensions, the axes and the buffers of the
!!      fields from its mesh, as scale_file_history_meshfield does in Fortran.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_file_history
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io
  use scale_prc, only: PRC_abort
  use scale_cbind_scalelib, only: FElib_cbind_cstr_to_fstr
  use scale_file_history, only: &
    FILE_HISTORY_Setup,       &
    FILE_HISTORY_Set_NowDate, &
    FILE_HISTORY_Set_Dim,     &
    FILE_HISTORY_Set_Axis,    &
    FILE_HISTORY_reg,         &
    FILE_HISTORY_query,       &
    FILE_HISTORY_put,         &
    FILE_HISTORY_write,       &
    FILE_HISTORY_finalize,    &
    FILE_HISTORY_AGGREGATE

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: FElib_cbind_FILE_HISTORY_setup
  public :: FElib_cbind_FILE_HISTORY_get_aggregate
  public :: FElib_cbind_FILE_HISTORY_set_nowdate
  public :: FElib_cbind_FILE_HISTORY_set_dim
  public :: FElib_cbind_FILE_HISTORY_set_axis
  public :: FElib_cbind_FILE_HISTORY_reg
  public :: FElib_cbind_FILE_HISTORY_query
  public :: FElib_cbind_FILE_HISTORY_put1D
  public :: FElib_cbind_FILE_HISTORY_put2D
  public :: FElib_cbind_FILE_HISTORY_put3D
  public :: FElib_cbind_FILE_HISTORY_write
  public :: FElib_cbind_FILE_HISTORY_finalize

  !-----------------------------------------------------------------------------
  !
  !++ Private
  !
  integer, parameter :: nzs = 1
  character(len=8), parameter :: zs(nzs) = (/ "model   " /) !< the vertical coordinate (as scale_file_history_meshfield)
  integer, parameter :: NDIM_MAX = 3

contains

  !> FILE_HISTORY_Setup and FILE_HISTORY_Set_NowDate with the current time of
  !! scale_time, as FILE_HISTORY_meshfield_setup does for the first component
  !! (reads PARAM_FILE_HISTORY and HISTORY_ITEM). TIME_manager_Init must have
  !! been called. The dimensions and axes must be set after it, because they
  !! depend on FILE_HISTORY_AGGREGATE.
  subroutine FElib_cbind_FILE_HISTORY_setup() &
      bind(C, name="felib_cbind_file_history_setup")
    use scale_file_h, only: FILE_HSHORT
    use scale_prc, only: PRC_myrank
    use scale_time, only: &
      TIME_NOWDATE, TIME_NOWSUBSEC, TIME_STARTDAYSEC, TIME_DTSEC, TIME_NOWSTEP
    use scale_calendar, only: CALENDAR_get_name
    implicit none

    character(len=H_MID) :: title = 'SCALE-DG FILE_HISTORY_MESHFIELD'
    character(len=H_MID) :: t_since
    character(len=FILE_HSHORT) :: calendar
    real(DP) :: start_daysec
    !--------------------------------------------------

    start_daysec = TIME_STARTDAYSEC
    if ( TIME_NOWDATE(1) > 0 ) then
      write(t_since,'(I4.4,5(A1,I2.2))') TIME_NOWDATE(1), &
                                   '-', TIME_NOWDATE(2), &
                                   '-', TIME_NOWDATE(3), &
                                   ' ', TIME_NOWDATE(4), &
                                   ':', TIME_NOWDATE(5), &
                                   ':', TIME_NOWDATE(6)
      start_daysec = TIME_NOWSUBSEC
    else
      t_since = ''
    endif

    call CALENDAR_get_name( calendar )

    call FILE_HISTORY_Setup( title,            & ! [IN]
      H_SOURCE, H_INSTITUTE,                   & ! [IN]
      start_daysec, TIME_DTSEC,                & ! [IN]
      time_since = t_since,                    & ! [IN]
      calendar = calendar,                     & ! [IN]
      default_zcoord = 'model',                & ! [IN]
      myrank = PRC_myrank                      ) ! [IN]

    call FILE_HISTORY_Set_NowDate( TIME_NOWDATE, TIME_NOWSUBSEC, TIME_NOWSTEP )
    return
  end subroutine FElib_cbind_FILE_HISTORY_setup

  !> FILE_HISTORY_AGGREGATE (after FElib_cbind_FILE_HISTORY_setup).
  !! @param aggregate [out] 1 if the data of all processes are aggregated to a file, 0 otherwise
  subroutine FElib_cbind_FILE_HISTORY_get_aggregate( aggregate ) &
      bind(C, name="felib_cbind_file_history_get_aggregate")
    implicit none
    integer(c_int), intent(out) :: aggregate
    !--------------------------------------------------
    aggregate = merge( 1_c_int, 0_c_int, FILE_HISTORY_AGGREGATE )
    return
  end subroutine FElib_cbind_FILE_HISTORY_get_aggregate

  !> FILE_HISTORY_Set_NowDate with the current time of scale_time
  !! (call it after TIME_manager_advance).
  subroutine FElib_cbind_FILE_HISTORY_set_nowdate() &
      bind(C, name="felib_cbind_file_history_set_nowdate")
    use scale_time, only: TIME_NOWDATE, TIME_NOWSUBSEC, TIME_NOWSTEP
    implicit none
    !--------------------------------------------------
    call FILE_HISTORY_Set_NowDate( TIME_NOWDATE, TIME_NOWSUBSEC, TIME_NOWSTEP )
    return
  end subroutine FElib_cbind_FILE_HISTORY_set_nowdate

  !> FILE_HISTORY_Set_Dim of a dimension type, with the vertical coordinate
  !! 'model'.
  !! @param dim_type NUL-terminated name of the dimension type (e.g. "X", "XYZ")
  !! @param ndims    number of the dimensions (1-3)
  !! @param dims     NUL-terminated names of the dimensions, separated by blanks
  !! @param count    sizes of the dimensions (ndims)
  !! @param gsize    sizes of the dimensions in the aggregated file (ndims; 0: not supported)
  !! @param start    start indices in the aggregated file (ndims), used if FILE_HISTORY_AGGREGATE = .true.
  subroutine FElib_cbind_FILE_HISTORY_set_dim( dim_type, ndims, dims, count, gsize, start ) &
      bind(C, name="felib_cbind_file_history_set_dim")
    implicit none
    character(kind=c_char), intent(in) :: dim_type(*)
    integer(c_int), value :: ndims
    character(kind=c_char), intent(in) :: dims(*)
    integer(c_int), intent(in) :: count(ndims)
    integer(c_int), intent(in) :: gsize(ndims)
    integer(c_int), intent(in) :: start(ndims)

    character(len=H_SHORT) :: dim_type_
    character(len=H_LONG) :: dims_all
    character(len=H_SHORT) :: dims_(NDIM_MAX,nzs)
    integer :: start_(NDIM_MAX,nzs), count_(NDIM_MAX,nzs)
    integer :: n, ierr
    !--------------------------------------------------

    if ( ndims < 1 .or. ndims > NDIM_MAX ) then
      LOG_ERROR("FElib_cbind_FILE_HISTORY_set_dim",*) 'ndims must be 1-3. Check!', ndims
      call PRC_abort
    end if
    call FElib_cbind_cstr_to_fstr( dim_type, dim_type_ )
    call FElib_cbind_cstr_to_fstr( dims, dims_all )
    dims_(:,:) = ''
    read(dims_all,*,iostat=ierr) dims_(1:ndims,1)
    if ( ierr /= 0 ) then
      LOG_ERROR("FElib_cbind_FILE_HISTORY_set_dim",*) 'Cannot read the dimension names: ', trim(dims_all)
      call PRC_abort
    end if
    if ( FILE_HISTORY_AGGREGATE .and. any( gsize(:) < 1 ) ) then
      LOG_ERROR("FElib_cbind_FILE_HISTORY_set_dim",*) 'FILE_HISTORY_AGGREGATE=.true. is not supported for this mesh. Check!'
      call PRC_abort
    end if
    do n = 1, ndims
      start_(n,1) = merge( start(n), 1, FILE_HISTORY_AGGREGATE )
      count_(n,1) = count(n)
    end do

    call FILE_HISTORY_Set_Dim( dim_type_, ndims, nzs, dims_(1:ndims,:), zs(:), start_(1:ndims,:), count_(1:ndims,:) )
    return
  end subroutine FElib_cbind_FILE_HISTORY_set_dim

  !> FILE_HISTORY_Set_Axis of a 1D axis.
  !! @param down 1 if the positive direction of the axis is downward (the
  !!             argument down of FILE_HISTORY_Set_Axis), 0 otherwise
  !! @param gsize size of the axis in the aggregated file
  !! @param start start index in the aggregated file, used if FILE_HISTORY_AGGREGATE = .true.
  !!              (negative: this process does not write the axis)
  subroutine FElib_cbind_FILE_HISTORY_set_axis( name, desc, unit, dim, var, n, down, gsize, start ) &
      bind(C, name="felib_cbind_file_history_set_axis")
    implicit none
    character(kind=c_char), intent(in) :: name(*)
    character(kind=c_char), intent(in) :: desc(*)
    character(kind=c_char), intent(in) :: unit(*)
    character(kind=c_char), intent(in) :: dim(*)
    integer(c_int), value :: n
    real(c_double), intent(in) :: var(n)
    integer(c_int), value :: down
    integer(c_int), value :: gsize
    integer(c_int), value :: start

    character(len=H_SHORT) :: name_, unit_, dim_
    character(len=H_MID) :: desc_
    real(RP) :: var_(n)
    !--------------------------------------------------

    call FElib_cbind_cstr_to_fstr( name, name_ )
    call FElib_cbind_cstr_to_fstr( desc, desc_ )
    call FElib_cbind_cstr_to_fstr( unit, unit_ )
    call FElib_cbind_cstr_to_fstr( dim, dim_ )
    var_(:) = real( var(:), RP )

    call FILE_HISTORY_Set_Axis( name_, desc_, unit_, dim_, var_, down=(down /= 0), &
      gsize=int(gsize), start=merge( int(start), 1, FILE_HISTORY_AGGREGATE ) )
    return
  end subroutine FElib_cbind_FILE_HISTORY_set_axis

  !> FILE_HISTORY_reg of a variable.
  !! @param itemid [out] the ID of the item
  subroutine FElib_cbind_FILE_HISTORY_reg( name, desc, unit, dim_type, itemid ) &
      bind(C, name="felib_cbind_file_history_reg")
    implicit none
    character(kind=c_char), intent(in) :: name(*)
    character(kind=c_char), intent(in) :: desc(*)
    character(kind=c_char), intent(in) :: unit(*)
    character(kind=c_char), intent(in) :: dim_type(*)
    integer(c_int), intent(out) :: itemid

    character(len=H_SHORT) :: name_, unit_, dim_type_
    character(len=H_MID) :: desc_
    integer :: itemid_
    !--------------------------------------------------

    call FElib_cbind_cstr_to_fstr( name, name_ )
    call FElib_cbind_cstr_to_fstr( desc, desc_ )
    call FElib_cbind_cstr_to_fstr( unit, unit_ )
    call FElib_cbind_cstr_to_fstr( dim_type, dim_type_ )

    call FILE_HISTORY_reg( name_, desc_, unit_, itemid_, dim_type=dim_type_ )
    itemid = int( itemid_, c_int )
    return
  end subroutine FElib_cbind_FILE_HISTORY_reg

  !> FILE_HISTORY_query: whether the item is to be put at this step.
  !! @param do_put [out] 1 if so, 0 otherwise
  subroutine FElib_cbind_FILE_HISTORY_query( itemid, do_put ) &
      bind(C, name="felib_cbind_file_history_query")
    implicit none
    integer(c_int), value :: itemid
    integer(c_int), intent(out) :: do_put

    logical :: do_put_
    !--------------------------------------------------
    call FILE_HISTORY_query( int(itemid), do_put_ )
    do_put = merge( 1_c_int, 0_c_int, do_put_ )
    return
  end subroutine FElib_cbind_FILE_HISTORY_query

  !> FILE_HISTORY_put of a 1D buffer (host memory).
  subroutine FElib_cbind_FILE_HISTORY_put1D( itemid, var, n ) &
      bind(C, name="felib_cbind_file_history_put1d")
    implicit none
    integer(c_int), value :: itemid
    integer(c_int), value :: n
    real(c_double), intent(in) :: var(n)

    real(RP) :: var_(n)
    !--------------------------------------------------
    var_(:) = real( var(:), RP )
    call FILE_HISTORY_put( int(itemid), var_ )
    return
  end subroutine FElib_cbind_FILE_HISTORY_put1D

  !> FILE_HISTORY_put of a 2D buffer var(nx,ny) (host memory, column-major).
  subroutine FElib_cbind_FILE_HISTORY_put2D( itemid, var, nx, ny ) &
      bind(C, name="felib_cbind_file_history_put2d")
    implicit none
    integer(c_int), value :: itemid
    integer(c_int), value :: nx, ny
    real(c_double), intent(in) :: var(nx,ny)

    real(RP), allocatable :: var_(:,:)
    !--------------------------------------------------
    allocate( var_(nx,ny) )
    var_(:,:) = real( var(:,:), RP )
    call FILE_HISTORY_put( int(itemid), var_ )
    return
  end subroutine FElib_cbind_FILE_HISTORY_put2D

  !> FILE_HISTORY_put of a 3D buffer var(nx,ny,nz) (host memory, column-major).
  subroutine FElib_cbind_FILE_HISTORY_put3D( itemid, var, nx, ny, nz ) &
      bind(C, name="felib_cbind_file_history_put3d")
    implicit none
    integer(c_int), value :: itemid
    integer(c_int), value :: nx, ny, nz
    real(c_double), intent(in) :: var(nx,ny,nz)

    real(RP), allocatable :: var_(:,:,:)
    !--------------------------------------------------
    allocate( var_(nx,ny,nz) )
    var_(:,:,:) = real( var(:,:,:), RP )
    call FILE_HISTORY_put( int(itemid), var_ )
    return
  end subroutine FElib_cbind_FILE_HISTORY_put3D

  !> FILE_HISTORY_write.
  subroutine FElib_cbind_FILE_HISTORY_write() &
      bind(C, name="felib_cbind_file_history_write")
    implicit none
    !--------------------------------------------------
    call FILE_HISTORY_write
    return
  end subroutine FElib_cbind_FILE_HISTORY_write

  !> FILE_HISTORY_finalize.
  subroutine FElib_cbind_FILE_HISTORY_finalize() &
      bind(C, name="felib_cbind_file_history_finalize")
    implicit none
    !--------------------------------------------------
    call FILE_HISTORY_finalize
    return
  end subroutine FElib_cbind_FILE_HISTORY_finalize

end module scale_cbind_file_history
