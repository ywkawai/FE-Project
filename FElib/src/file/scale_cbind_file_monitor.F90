!-------------------------------------------------------------------------------
!> module FElib / File / C binding to the monitor output
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib
!!      (FElib/src_cpp, file/scale_file_monitor_meshfield.hpp) writes the
!!      monitor file with the SCALE library (scale_monitor), as
!!      scale_file_monitor_meshfield does in Fortran: MONITOR_setup,
!!      MONITOR_set_dim, MONITOR_reg, MONITOR_put, MONITOR_write and
!!      MONITOR_finalize. The C++ side computes the integrals of the fields
!!      over the local meshes of the process (and the total area or volume of
!!      a mesh); they are passed here as the values of a 1x1 grid of area 1,
!!      as in Fortran.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_file_monitor
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io
  use scale_cbind_scalelib, only: FElib_cbind_cstr_to_fstr
  use scale_monitor, only: &
    MONITOR_setup,    &
    MONITOR_set_dim,  &
    MONITOR_reg,      &
    MONITOR_put,      &
    MONITOR_write,    &
    MONITOR_finalize

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: FElib_cbind_MONITOR_setup
  public :: FElib_cbind_MONITOR_set_dim
  public :: FElib_cbind_MONITOR_reg
  public :: FElib_cbind_MONITOR_put
  public :: FElib_cbind_MONITOR_write
  public :: FElib_cbind_MONITOR_finalize

contains

  !> MONITOR_setup (reads PARAM_MONITOR and MONITOR_ITEM).
  !! @param dt time step [s], with which the tendency items are integrated
  subroutine FElib_cbind_MONITOR_setup( dt ) &
      bind(C, name="felib_cbind_monitor_setup")
    implicit none
    real(c_double), value :: dt
    !--------------------------------------------------
    call MONITOR_setup( real(dt, DP) )
    return
  end subroutine FElib_cbind_MONITOR_setup

  !> MONITOR_set_dim of a dimension type, as FILE_monitor_meshfield_set_dim2D/3D:
  !! a 1x1 grid of area 1, whose total area is that of the mesh.
  !! @param dim_type   NUL-terminated name of the dimension type (e.g. "ATM3D")
  !! @param total_area the area (2D) or the volume (3D) of the mesh, summed
  !!                   over the local meshes of the process
  subroutine FElib_cbind_MONITOR_set_dim( dim_type, total_area ) &
      bind(C, name="felib_cbind_monitor_set_dim")
    implicit none
    character(kind=c_char), intent(in) :: dim_type(*)
    real(c_double), value :: total_area

    character(len=H_SHORT) :: dim_type_
    real(RP) :: area(1,1)
    !--------------------------------------------------

    call FElib_cbind_cstr_to_fstr( dim_type, dim_type_ )
    area(1,1) = 1.0_RP
    call MONITOR_set_dim( 1, 1, 1, 1, 1, 1, 1, 1, 1,      &
      dim_type_, 2, area=area(:,:), total_area=real(total_area, RP) )
    return
  end subroutine FElib_cbind_MONITOR_set_dim

  !> MONITOR_reg of an item with a dimension type.
  !! @param is_tendency 1 if the item is integrated in time, 0 otherwise
  !! @param itemid      [out] the ID of the item; -1 if it is not requested
  !!                    in MONITOR_ITEM
  subroutine FElib_cbind_MONITOR_reg( name, desc, unit, dim_type, is_tendency, itemid ) &
      bind(C, name="felib_cbind_monitor_reg")
    implicit none
    character(kind=c_char), intent(in) :: name(*)
    character(kind=c_char), intent(in) :: desc(*)
    character(kind=c_char), intent(in) :: unit(*)
    character(kind=c_char), intent(in) :: dim_type(*)
    integer(c_int), value :: is_tendency
    integer(c_int), intent(out) :: itemid

    character(len=H_SHORT) :: name_, unit_, dim_type_
    character(len=H_MID) :: desc_
    integer :: itemid_
    !--------------------------------------------------

    call FElib_cbind_cstr_to_fstr( name, name_ )
    call FElib_cbind_cstr_to_fstr( desc, desc_ )
    call FElib_cbind_cstr_to_fstr( unit, unit_ )
    call FElib_cbind_cstr_to_fstr( dim_type, dim_type_ )

    call MONITOR_reg( name_, desc_, unit_, itemid_, &
      dim_type=dim_type_, is_tendency=(is_tendency /= 0) )
    itemid = int( itemid_, c_int )
    return
  end subroutine FElib_cbind_MONITOR_reg

  !> MONITOR_put of the integral of a field, as FILE_monitor_meshfield_put2D/3D
  !! (the value of the 1x1 grid of MONITOR_set_dim). The sum over the
  !! processes is taken by MONITOR_put (MONITOR_GLOBAL_SUM).
  !! @param total the integral over the local meshes of the process
  subroutine FElib_cbind_MONITOR_put( itemid, total ) &
      bind(C, name="felib_cbind_monitor_put")
    implicit none
    integer(c_int), value :: itemid
    real(c_double), value :: total

    real(RP) :: total_lc(1,1)
    !--------------------------------------------------
    if ( itemid <= 0 ) return
    total_lc(1,1) = real( total, RP )
    call MONITOR_put( int(itemid), total_lc(:,:) )
    return
  end subroutine FElib_cbind_MONITOR_put

  !> MONITOR_write.
  !! @param memo    NUL-terminated note written on the line (e.g. "MAIN")
  !! @param nowstep the current step
  subroutine FElib_cbind_MONITOR_write( memo, nowstep ) &
      bind(C, name="felib_cbind_monitor_write")
    implicit none
    character(kind=c_char), intent(in) :: memo(*)
    integer(c_int), value :: nowstep

    character(len=H_SHORT) :: memo_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( memo, memo_ )
    call MONITOR_write( trim(memo_), int(nowstep) )
    return
  end subroutine FElib_cbind_MONITOR_write

  !> MONITOR_finalize.
  subroutine FElib_cbind_MONITOR_finalize() &
      bind(C, name="felib_cbind_monitor_finalize")
    implicit none
    !--------------------------------------------------
    call MONITOR_finalize
    return
  end subroutine FElib_cbind_MONITOR_finalize

end module scale_cbind_file_monitor
