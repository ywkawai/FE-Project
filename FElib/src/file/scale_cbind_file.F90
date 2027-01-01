!-------------------------------------------------------------------------------
!> module FElib / File / C binding to the netCDF files of the SCALE library
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib
!!      (FElib/src_cpp, file/scale_file_base_meshfield.hpp) reads and writes
!!      the files of mesh fields with the SCALE library (scale_file), as
!!      scale_file_base_meshfield does in Fortran: FILE_open, FILE_Create,
!!      FILE_Def_Axis, FILE_Write_Axis, FILE_Set_Attribute, FILE_Def_Variable,
!!      FILE_EndDef, FILE_Write, FILE_Read, FILE_Close, FILE_get_attribute,
!!      FILE_get_stepSize, FILE_get_dataInfo, FILE_get_CFtunits and
!!      CALENDAR_get_name. The C++ side computes the dimensions, the axes and
!!      the buffers of the fields from its mesh.
!!
!!      The arrays are in host memory, column-major. The data types are
!!      given by name ('REAL4', 'REAL8' or 'DEFAULT'), as in Fortran
!!      (File_common_meshfield_get_dtype). The strings returned to C++ are
!!      NUL-terminated, without the trailing blanks.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_file
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io
  use scale_prc, only: PRC_abort
  use scale_cbind_scalelib, only: FElib_cbind_cstr_to_fstr
  use scale_file_h, only: FILE_HSHORT, FILE_HMID, FILE_HLONG
  use scale_file_common_meshfield, only: &
    get_dtype => File_common_meshfield_get_dtype

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: FElib_cbind_FILE_open
  public :: FElib_cbind_FILE_create
  public :: FElib_cbind_FILE_def_axis
  public :: FElib_cbind_FILE_write_axis
  public :: FElib_cbind_FILE_set_attribute_text
  public :: FElib_cbind_FILE_set_attribute_double
  public :: FElib_cbind_FILE_def_variable
  public :: FElib_cbind_FILE_enddef
  public :: FElib_cbind_FILE_attach_buffer
  public :: FElib_cbind_FILE_write
  public :: FElib_cbind_FILE_read
  public :: FElib_cbind_FILE_close
  public :: FElib_cbind_FILE_get_attribute_text
  public :: FElib_cbind_FILE_get_step_size
  public :: FElib_cbind_FILE_get_data_info
  public :: FElib_cbind_FILE_get_cftunits
  public :: FElib_cbind_CALENDAR_get_name

  !-----------------------------------------------------------------------------
  !
  !++ Private
  !
  integer, parameter :: NDIM_MAX = 3
  private :: fstr_to_cstr
  private :: write1d, write2d, write3d
  private :: read1d, read2d, read3d

contains

  !> FILE_open of the file of a process (basename.peNNNNNN.nc), for reading.
  !! @param aggregate 1 if the data of all processes are in one file (basename.nc), 0 otherwise
  !! @param fid [out] the file ID
  subroutine FElib_cbind_FILE_open( basename, rankid, aggregate, fid ) &
      bind(C, name="felib_cbind_file_open")
    use scale_file, only: FILE_open
    implicit none
    character(kind=c_char), intent(in) :: basename(*)
    integer(c_int), value :: rankid
    integer(c_int), value :: aggregate
    integer(c_int), intent(out) :: fid

    character(len=H_LONG) :: basename_
    integer :: fid_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( basename, basename_ )
    call FILE_open( basename_, fid_, rankid=int(rankid), aggregate=(aggregate /= 0) )
    fid = int( fid_, c_int )
    return
  end subroutine FElib_cbind_FILE_open

  !> FILE_Create of the file of a process, with the source
  !! H_SOURCE and the institution H_INSTITUTE, as FILE_base_meshfield_create.
  !! @param aggregate             1 if the data of all processes are aggregated to one file, 0 otherwise
  !! @param time_units, calendar  NUL-terminated; if empty, not given to
  !!                              FILE_Create (which then uses 'seconds' and '')
  !! @param fid     [out] the file ID
  !! @param existed [out] 1 if the file was already created, 0 otherwise
  subroutine FElib_cbind_FILE_create( basename, title, rankid, aggregate, time_units, calendar, fid, existed ) &
      bind(C, name="felib_cbind_file_create")
    use scale_file, only: FILE_Create
    implicit none
    character(kind=c_char), intent(in) :: basename(*)
    character(kind=c_char), intent(in) :: title(*)
    integer(c_int), value :: rankid
    integer(c_int), value :: aggregate
    character(kind=c_char), intent(in) :: time_units(*)
    character(kind=c_char), intent(in) :: calendar(*)
    integer(c_int), intent(out) :: fid
    integer(c_int), intent(out) :: existed

    character(len=H_LONG) :: basename_
    character(len=H_MID) :: title_, time_units_
    character(len=H_SHORT) :: calendar_
    integer :: fid_
    logical :: existed_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( basename, basename_ )
    call FElib_cbind_cstr_to_fstr( title, title_ )
    call FElib_cbind_cstr_to_fstr( time_units, time_units_ )
    call FElib_cbind_cstr_to_fstr( calendar, calendar_ )

    if ( time_units_ /= '' .and. calendar_ /= '' ) then
      call FILE_Create( basename_, title_, H_SOURCE, H_INSTITUTE, fid_, existed_, &
        rankid=int(rankid), time_units=time_units_, aggregate=(aggregate /= 0), calendar=calendar_ )
    else if ( time_units_ /= '' ) then
      call FILE_Create( basename_, title_, H_SOURCE, H_INSTITUTE, fid_, existed_, &
        rankid=int(rankid), time_units=time_units_, aggregate=(aggregate /= 0) )
    else if ( calendar_ /= '' ) then
      call FILE_Create( basename_, title_, H_SOURCE, H_INSTITUTE, fid_, existed_, &
        rankid=int(rankid), aggregate=(aggregate /= 0), calendar=calendar_ )
    else
      call FILE_Create( basename_, title_, H_SOURCE, H_INSTITUTE, fid_, existed_, &
        rankid=int(rankid), aggregate=(aggregate /= 0) )
    end if
    fid = int( fid_, c_int )
    existed = merge( 1_c_int, 0_c_int, existed_ )
    return
  end subroutine FElib_cbind_FILE_create

  !> FILE_Def_Axis of an axis of size dim_size along the dimension dim_name.
  subroutine FElib_cbind_FILE_def_axis( fid, name, desc, units, dim_name, datatype, dim_size ) &
      bind(C, name="felib_cbind_file_def_axis")
    use scale_file, only: FILE_Def_Axis
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: name(*), desc(*), units(*), dim_name(*), datatype(*)
    integer(c_int), value :: dim_size

    character(len=H_SHORT) :: name_, units_, dim_name_, datatype_
    character(len=H_MID) :: desc_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( name, name_ )
    call FElib_cbind_cstr_to_fstr( desc, desc_ )
    call FElib_cbind_cstr_to_fstr( units, units_ )
    call FElib_cbind_cstr_to_fstr( dim_name, dim_name_ )
    call FElib_cbind_cstr_to_fstr( datatype, datatype_ )
    call FILE_Def_Axis( int(fid), name_, desc_, units_, dim_name_, get_dtype(datatype_), int(dim_size) )
    return
  end subroutine FElib_cbind_FILE_def_axis

  !> FILE_Write_Axis of the values val(n) of an axis, from the index start.
  !! For the aggregated file, all the processes must call it: the axis is written before the return.
  !! @param start start index (negative: this process does not write the axis)
  subroutine FElib_cbind_FILE_write_axis( fid, name, val, n, start ) &
      bind(C, name="felib_cbind_file_write_axis")
    use scale_file, only: FILE_Write_Axis, FILE_get_AGGREGATE, FILE_Flush
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: name(*)
    integer(c_int), value :: n
    real(c_double), intent(in) :: val(n)
    integer(c_int), value :: start

    character(len=H_SHORT) :: name_
    real(RP) :: val_(n)
    integer :: start_(1)
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( name, name_ )
    val_(:) = real( val(:), RP )
    start_(1) = start
    if ( start > 0 ) call FILE_Write_Axis( int(fid), name_, val_(:), start_(:) )
    if ( FILE_get_AGGREGATE( int(fid) ) ) call FILE_Flush( int(fid) )
    return
  end subroutine FElib_cbind_FILE_write_axis

  !> FILE_Set_Attribute of a text attribute (vname 'global' for the file).
  subroutine FElib_cbind_FILE_set_attribute_text( fid, vname, key, val ) &
      bind(C, name="felib_cbind_file_set_attribute_text")
    use scale_file, only: FILE_Set_Attribute
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: vname(*), key(*), val(*)

    character(len=H_SHORT) :: vname_, key_
    character(len=H_LONG) :: val_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( vname, vname_ )
    call FElib_cbind_cstr_to_fstr( key, key_ )
    call FElib_cbind_cstr_to_fstr( val, val_ )
    call FILE_Set_Attribute( int(fid), vname_, key_, trim(val_) )
    return
  end subroutine FElib_cbind_FILE_set_attribute_text

  !> FILE_Set_Attribute of an attribute of n double values.
  subroutine FElib_cbind_FILE_set_attribute_double( fid, vname, key, val, n ) &
      bind(C, name="felib_cbind_file_set_attribute_double")
    use scale_file, only: FILE_Set_Attribute
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: vname(*), key(*)
    integer(c_int), value :: n
    real(c_double), intent(in) :: val(n)

    character(len=H_SHORT) :: vname_, key_
    real(DP) :: val_(n)
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( vname, vname_ )
    call FElib_cbind_cstr_to_fstr( key, key_ )
    val_(:) = real( val(:), DP )
    call FILE_Set_Attribute( int(fid), vname_, key_, val_(:) )
    return
  end subroutine FElib_cbind_FILE_set_attribute_double

  !> FILE_Def_Variable of a variable on the dimensions dims (NUL-terminated,
  !! separated by blanks), as FILE_base_meshfield_def_var2.
  !! @param has_timeinv 1 if the variable has the time interval timeinv (a
  !!                    time dimension), 0 otherwise
  !! @param vid [out] the variable ID
  subroutine FElib_cbind_FILE_def_variable( fid, varname, desc, units, standard_name, &
      ndims, dims, datatype, has_timeinv, timeinv, vid )                             &
      bind(C, name="felib_cbind_file_def_variable")
    use scale_file, only: FILE_Def_Variable
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: varname(*), desc(*), units(*), standard_name(*)
    integer(c_int), value :: ndims
    character(kind=c_char), intent(in) :: dims(*)
    character(kind=c_char), intent(in) :: datatype(*)
    integer(c_int), value :: has_timeinv
    real(c_double), value :: timeinv
    integer(c_int), intent(out) :: vid

    character(len=H_SHORT) :: varname_, units_, datatype_
    character(len=H_MID) :: desc_, standard_name_
    character(len=H_LONG) :: dims_all
    character(len=H_SHORT) :: dims_(NDIM_MAX)
    integer :: vid_, ierr
    !--------------------------------------------------
    if ( ndims < 1 .or. ndims > NDIM_MAX ) then
      LOG_ERROR("FElib_cbind_FILE_def_variable",*) 'ndims must be 1-3. Check!', ndims
      call PRC_abort
    end if
    call FElib_cbind_cstr_to_fstr( varname, varname_ )
    call FElib_cbind_cstr_to_fstr( desc, desc_ )
    call FElib_cbind_cstr_to_fstr( units, units_ )
    call FElib_cbind_cstr_to_fstr( standard_name, standard_name_ )
    call FElib_cbind_cstr_to_fstr( datatype, datatype_ )
    call FElib_cbind_cstr_to_fstr( dims, dims_all )
    dims_(:) = ''
    read(dims_all,*,iostat=ierr) dims_(1:ndims)
    if ( ierr /= 0 ) then
      LOG_ERROR("FElib_cbind_FILE_def_variable",*) 'Cannot read the dimension names: ', trim(dims_all)
      call PRC_abort
    end if

    if ( has_timeinv /= 0 ) then
      call FILE_Def_Variable( int(fid), varname_, desc_, units_, standard_name_, &
        int(ndims), dims_(1:ndims), get_dtype(datatype_), vid_, time_int=real(timeinv, DP) )
    else
      call FILE_Def_Variable( int(fid), varname_, desc_, units_, standard_name_, &
        int(ndims), dims_(1:ndims), get_dtype(datatype_), vid_ )
    end if
    vid = int( vid_, c_int )
    return
  end subroutine FElib_cbind_FILE_def_variable

  !> FILE_EndDef.
  subroutine FElib_cbind_FILE_enddef( fid ) &
      bind(C, name="felib_cbind_file_enddef")
    use scale_file, only: FILE_EndDef
    implicit none
    integer(c_int), value :: fid
    !--------------------------------------------------
    call FILE_EndDef( int(fid) )
    return
  end subroutine FElib_cbind_FILE_enddef

  !> FILE_Attach_Buffer for the variables to be written to the aggregated file (nothing for the other files).
  !! @param buf_amount size of the buffer [byte]
  subroutine FElib_cbind_FILE_attach_buffer( fid, buf_amount ) &
      bind(C, name="felib_cbind_file_attach_buffer")
    use scale_file, only: FILE_get_AGGREGATE, FILE_Attach_Buffer
    implicit none
    integer(c_int), value :: fid
    integer(c_int64_t), value :: buf_amount
    !--------------------------------------------------
    if ( FILE_get_AGGREGATE( int(fid) ) .and. buf_amount > 0 ) &
      call FILE_Attach_Buffer( int(fid), int(buf_amount, 8) )
    return
  end subroutine FElib_cbind_FILE_attach_buffer

  !> FILE_Write of a variable var(shape(1), ..., shape(ndims)) from the
  !! indices start(ndims), as FILE_base_meshfield_write_var1d/2d/3d.
  subroutine FElib_cbind_FILE_write( vid, var, ndims, shape, start, sec_str, sec_end ) &
      bind(C, name="felib_cbind_file_write")
    use scale_file, only: FILE_Write
    implicit none
    integer(c_int), value :: vid
    integer(c_int), value :: ndims
    integer(c_int), intent(in) :: shape(ndims)
    integer(c_int), intent(in) :: start(ndims)
    real(c_double), intent(in), target :: var(*)
    real(c_double), value :: sec_str, sec_end
    !--------------------------------------------------
    ! The arguments are given explicitly to the module procedures write1d/2d/3d:
    ! with nvfortran, internal procedures do not get the right values of the
    ! VALUE dummy arguments of this bind(C) procedure by host association.
    select case ( ndims )
    case ( 1 )
      call write1d( int(vid), var, shape(1), int(start(1:1)), real(sec_str, DP), real(sec_end, DP) )
    case ( 2 )
      call write2d( int(vid), var, shape(1), shape(2), int(start(1:2)), real(sec_str, DP), real(sec_end, DP) )
    case ( 3 )
      call write3d( int(vid), var, shape(1), shape(2), shape(3), int(start(1:3)), real(sec_str, DP), real(sec_end, DP) )
    case default
      LOG_ERROR("FElib_cbind_FILE_write",*) 'ndims must be 1-3. Check!', ndims
      call PRC_abort
    end select
    return
  end subroutine FElib_cbind_FILE_write

  !> FILE_Read of a variable var(shape(1), ..., shape(ndims)), as
  !! FILE_base_meshfield_read_var1d/2d/3d.
  !! @param start, gsize  start indices and global sizes, used for the aggregated file
  !! @param step          the time step to read (from 1); not given to FILE_Read if < 1
  !! @param allow_missing 1 / 0 for .true. / .false.; not given to FILE_Read if < 0
  subroutine FElib_cbind_FILE_read( fid, varname, var, ndims, shape, start, gsize, step, allow_missing ) &
      bind(C, name="felib_cbind_file_read")
    use scale_file, only: FILE_Read
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: varname(*)
    integer(c_int), value :: ndims
    integer(c_int), intent(in) :: shape(ndims)
    integer(c_int), intent(in) :: start(ndims)
    integer(c_int), intent(in) :: gsize(ndims)
    real(c_double), intent(out), target :: var(*)
    integer(c_int), value :: step
    integer(c_int), value :: allow_missing

    character(len=H_SHORT) :: varname_
    ! Not allocated: an absent optional argument of FILE_Read (Fortran 2008).
    integer, allocatable :: step_
    logical, allocatable :: allow_missing_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( varname, varname_ )
    if ( step >= 1 ) then
      allocate( step_ )
      step_ = int( step )
    end if
    if ( allow_missing >= 0 ) then
      allocate( allow_missing_ )
      allow_missing_ = ( allow_missing /= 0 )
    end if

    ! The arguments are given explicitly to the module procedures read1d/2d/3d
    ! (see FElib_cbind_FILE_write); step_ and allow_missing_, if not allocated,
    ! are absent there.
    select case ( ndims )
    case ( 1 )
      call read1d( int(fid), varname_, var, shape(1), int(start(1:1)), int(gsize(1:1)), step_, allow_missing_ )
    case ( 2 )
      call read2d( int(fid), varname_, var, shape(1), shape(2), int(start(1:2)), int(gsize(1:2)), step_, allow_missing_ )
    case ( 3 )
      call read3d( int(fid), varname_, var, shape(1), shape(2), shape(3), int(start(1:3)), int(gsize(1:3)), step_, allow_missing_ )
    case default
      LOG_ERROR("FElib_cbind_FILE_read",*) 'ndims must be 1-3. Check!', ndims
      call PRC_abort
    end select
    return
  end subroutine FElib_cbind_FILE_read

  !> FILE_Close.
  subroutine FElib_cbind_FILE_close( fid ) &
      bind(C, name="felib_cbind_file_close")
    use scale_file, only: FILE_Close, FILE_get_AGGREGATE, FILE_Flush, FILE_Detach_Buffer
    implicit none
    integer(c_int), value :: fid
    !--------------------------------------------------
    if ( FILE_get_AGGREGATE( int(fid) ) ) then
      call FILE_Flush( int(fid) )
      call FILE_Detach_Buffer( int(fid) )
    end if
    call FILE_Close( int(fid) )
    return
  end subroutine FElib_cbind_FILE_close

  !> FILE_get_attribute of a text attribute.
  !! @param val [out] the value, NUL-terminated (at most len - 1 characters)
  subroutine FElib_cbind_FILE_get_attribute_text( fid, vname, key, val, len ) &
      bind(C, name="felib_cbind_file_get_attribute_text")
    use scale_file, only: FILE_get_attribute
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: vname(*), key(*)
    integer(c_int), value :: len
    character(kind=c_char), intent(out) :: val(len)

    character(len=H_SHORT) :: vname_, key_
    character(len=FILE_HLONG) :: val_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( vname, vname_ )
    call FElib_cbind_cstr_to_fstr( key, key_ )
    call FILE_get_attribute( int(fid), vname_, key_, val_ )
    call fstr_to_cstr( val_, val, int(len) )
    return
  end subroutine FElib_cbind_FILE_get_attribute_text

  !> FILE_get_stepSize: the number of the time steps of a variable.
  subroutine FElib_cbind_FILE_get_step_size( fid, varname, len ) &
      bind(C, name="felib_cbind_file_get_step_size")
    use scale_file, only: FILE_get_stepSize
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: varname(*)
    integer(c_int), intent(out) :: len

    character(len=H_SHORT) :: varname_
    integer :: len_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( varname, varname_ )
    call FILE_get_stepSize( int(fid), varname_, len_ )
    len = int( len_, c_int )
    return
  end subroutine FElib_cbind_FILE_get_step_size

  !> FILE_get_dataInfo of a variable, as FILE_base_meshfield_get_dataInfo.
  !! The strings are NUL-terminated (at most slen - 1 characters).
  !! @param istep the time step (from 1); not given to FILE_get_dataInfo if < 1
  subroutine FElib_cbind_FILE_get_data_info( fid, varname, istep, slen,      &
      description, units, standard_name, time_start, time_end, time_units, calendar ) &
      bind(C, name="felib_cbind_file_get_data_info")
    use scale_file, only: FILE_get_dataInfo
    implicit none
    integer(c_int), value :: fid
    character(kind=c_char), intent(in) :: varname(*)
    integer(c_int), value :: istep
    integer(c_int), value :: slen
    character(kind=c_char), intent(out) :: description(slen), units(slen), standard_name(slen)
    real(c_double), intent(out) :: time_start, time_end
    character(kind=c_char), intent(out) :: time_units(slen), calendar(slen)

    character(len=H_SHORT) :: varname_
    character(len=FILE_HMID) :: description_, standard_name_, time_units_
    character(len=FILE_HSHORT) :: units_, calendar_
    real(DP) :: ts, te
    integer, allocatable :: istep_  ! not allocated: absent (Fortran 2008)
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( varname, varname_ )
    if ( istep >= 1 ) then
      allocate( istep_ )
      istep_ = int( istep )
    end if
    call FILE_get_dataInfo( int(fid), varname_, istep=istep_,                        &
      description=description_, units=units_, standard_name=standard_name_,          &
      time_start=ts, time_end=te, time_units=time_units_, calendar=calendar_         )
    call fstr_to_cstr( description_, description, int(slen) )
    call fstr_to_cstr( units_, units, int(slen) )
    call fstr_to_cstr( standard_name_, standard_name, int(slen) )
    call fstr_to_cstr( time_units_, time_units, int(slen) )
    call fstr_to_cstr( calendar_, calendar, int(slen) )
    time_start = real( ts, c_double )
    time_end = real( te, c_double )
    return
  end subroutine FElib_cbind_FILE_get_data_info

  !> FILE_get_CFtunits: the CF time units of the date (e.g. 'seconds since 2000-01-01 00:00:00').
  subroutine FElib_cbind_FILE_get_cftunits( date, tunits, len ) &
      bind(C, name="felib_cbind_file_get_cftunits")
    use scale_file, only: FILE_get_CFtunits
    implicit none
    integer(c_int), intent(in) :: date(6)
    integer(c_int), value :: len
    character(kind=c_char), intent(out) :: tunits(len)

    character(len=34) :: tunits_  ! as FILE_base_meshfield_put_global_attribute_time
    !--------------------------------------------------
    call FILE_get_CFtunits( int(date(:)), tunits_ )
    call fstr_to_cstr( tunits_, tunits, int(len) )
    return
  end subroutine FElib_cbind_FILE_get_cftunits

  !> CALENDAR_get_name: the name of the calendar.
  subroutine FElib_cbind_CALENDAR_get_name( name, len ) &
      bind(C, name="felib_cbind_calendar_get_name")
    use scale_calendar, only: CALENDAR_get_name
    implicit none
    integer(c_int), value :: len
    character(kind=c_char), intent(out) :: name(len)

    character(len=H_SHORT) :: name_
    !--------------------------------------------------
    call CALENDAR_get_name( name_ )
    call fstr_to_cstr( name_, name, int(len) )
    return
  end subroutine FElib_cbind_CALENDAR_get_name

  !- private ------------------------------------------

  !-- private ---------------------------------------------------------------

  !> FILE_Write of v(n1) from the indices start.
  subroutine write1d( vid, v, n1, start, sec_str, sec_end )
    use scale_file, only: FILE_Write
    implicit none
    integer, intent(in) :: vid
    integer(c_int), intent(in) :: n1
    real(c_double), intent(in) :: v(n1)
    real(DP), intent(in) :: sec_str, sec_end
    integer, intent(in) :: start(1)
    real(RP), allocatable :: buf(:)
    allocate( buf(n1) )
    buf(:) = real( v(:), RP )
    call FILE_Write( vid, buf(:), sec_str, sec_end, start=start )
    return
  end subroutine write1d

  !> FILE_Write of v(n1,n2).
  subroutine write2d( vid, v, n1, n2, start, sec_str, sec_end )
    use scale_file, only: FILE_Write
    implicit none
    integer, intent(in) :: vid
    integer(c_int), intent(in) :: n1, n2
    real(c_double), intent(in) :: v(n1,n2)
    real(DP), intent(in) :: sec_str, sec_end
    integer, intent(in) :: start(2)
    real(RP), allocatable :: buf(:,:)
    allocate( buf(n1,n2) )
    buf(:,:) = real( v(:,:), RP )
    call FILE_Write( vid, buf(:,:), sec_str, sec_end, start=start )
    return
  end subroutine write2d

  !> FILE_Write of v(n1,n2,n3).
  subroutine write3d( vid, v, n1, n2, n3, start, sec_str, sec_end )
    use scale_file, only: FILE_Write
    implicit none
    integer, intent(in) :: vid
    integer(c_int), intent(in) :: n1, n2, n3
    real(c_double), intent(in) :: v(n1,n2,n3)
    real(DP), intent(in) :: sec_str, sec_end
    integer, intent(in) :: start(3)
    real(RP), allocatable :: buf(:,:,:)
    allocate( buf(n1,n2,n3) )
    buf(:,:,:) = real( v(:,:,:), RP )
    call FILE_Write( vid, buf(:,:,:), sec_str, sec_end, start=start )
    return
  end subroutine write3d

  !> FILE_Read into v(n1).
  subroutine read1d( fid, varname, v, n1, start, gsize, step, allow_missing )
    use scale_file, only: FILE_Read, FILE_get_AGGREGATE, FILE_Flush
    implicit none
    integer, intent(in) :: fid
    character(*), intent(in) :: varname
    integer(c_int), intent(in) :: n1
    real(c_double), intent(out) :: v(n1)
    integer, intent(in) :: start(1), gsize(1)
    integer, intent(in), optional :: step
    logical, intent(in), optional :: allow_missing
    real(RP), allocatable :: buf(:)
    allocate( buf(n1) )
    if ( FILE_get_AGGREGATE(fid) ) then
      call check_gsize( fid, varname, gsize(:) )
      call FILE_Read( fid, varname, buf(:), step=step, allow_missing=allow_missing, &
        start=start(:), count=shape(buf) )
      call FILE_Flush( fid ) ! the data are read at this point
    else
      call FILE_Read( fid, varname, buf(:), step=step, allow_missing=allow_missing )
    end if
    v(:) = real( buf(:), c_double )
    return
  end subroutine read1d

  !> FILE_Read into v(n1,n2).
  subroutine read2d( fid, varname, v, n1, n2, start, gsize, step, allow_missing )
    use scale_file, only: FILE_Read, FILE_get_AGGREGATE, FILE_Flush
    implicit none
    integer, intent(in) :: fid
    character(*), intent(in) :: varname
    integer(c_int), intent(in) :: n1, n2
    real(c_double), intent(out) :: v(n1,n2)
    integer, intent(in) :: start(2), gsize(2)
    integer, intent(in), optional :: step
    logical, intent(in), optional :: allow_missing
    real(RP), allocatable :: buf(:,:)
    allocate( buf(n1,n2) )
    if ( FILE_get_AGGREGATE(fid) ) then
      call check_gsize( fid, varname, gsize(:) )
      call FILE_Read( fid, varname, buf(:,:), step=step, allow_missing=allow_missing, &
        start=start(:), count=shape(buf) )
      call FILE_Flush( fid ) ! the data are read at this point
    else
      call FILE_Read( fid, varname, buf(:,:), step=step, allow_missing=allow_missing )
    end if
    v(:,:) = real( buf(:,:), c_double )
    return
  end subroutine read2d

  !> FILE_Read into v(n1,n2,n3).
  subroutine read3d( fid, varname, v, n1, n2, n3, start, gsize, step, allow_missing )
    use scale_file, only: FILE_Read, FILE_get_AGGREGATE, FILE_Flush
    implicit none
    integer, intent(in) :: fid
    character(*), intent(in) :: varname
    integer(c_int), intent(in) :: n1, n2, n3
    real(c_double), intent(out) :: v(n1,n2,n3)
    integer, intent(in) :: start(3), gsize(3)
    integer, intent(in), optional :: step
    logical, intent(in), optional :: allow_missing
    real(RP), allocatable :: buf(:,:,:)
    allocate( buf(n1,n2,n3) )
    if ( FILE_get_AGGREGATE(fid) ) then
      call check_gsize( fid, varname, gsize(:) )
      call FILE_Read( fid, varname, buf(:,:,:), step=step, allow_missing=allow_missing, &
        start=start(:), count=shape(buf) )
      call FILE_Flush( fid ) ! the data are read at this point
    else
      call FILE_Read( fid, varname, buf(:,:,:), step=step, allow_missing=allow_missing )
    end if
    v(:,:,:) = real( buf(:,:,:), c_double )
    return
  end subroutine read3d

  !> Check the global size of a variable in the aggregated file, as FILE_base_meshfield.
  subroutine check_gsize( fid, varname, gsize )
    use scale_file, only: FILE_get_shape
    implicit none
    integer, intent(in) :: fid
    character(*), intent(in) :: varname
    integer, intent(in) :: gsize(:)
    integer :: dims(size(gsize))
    logical :: error
    call FILE_get_shape( fid, varname, dims(:), error=error )
    if ( error ) return ! The variable is missing, which is treated in FILE_Read.
    if ( any( dims(:) /= gsize(:) ) ) then
      LOG_ERROR("FElib_cbind_FILE_read",*) 'The size of the variable in the aggregated file is different from that of the mesh. Check!'
      LOG_ERROR_CONT(*) trim(varname), ': file=', dims(:), ', mesh=', gsize(:)
      call PRC_abort
    end if
    return
  end subroutine check_gsize

  !> Copy a Fortran string without its trailing blanks into a NUL-terminated
  !! C string of at most n - 1 characters.
  subroutine fstr_to_cstr( fstr, cstr, n )
    character(len=*), intent(in) :: fstr
    integer, intent(in) :: n
    character(kind=c_char), intent(out) :: cstr(n)
    integer :: i, l
    l = min( len_trim(fstr), n - 1 )
    do i = 1, l
      cstr(i) = fstr(i:i)
    end do
    cstr(l+1) = c_null_char
    return
  end subroutine fstr_to_cstr

end module scale_cbind_file
