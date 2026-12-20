!-------------------------------------------------------------------------------
!> module common / C binding to the SCALE library (scalelib)
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib
!!      (FElib/src_cpp, common/scale_cbind_scalelib.hpp) sets up and uses
!!      the SCALE library: process/IO/log/constant setup, finalization, and
!!      the values of scale_const.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_cbind_scalelib
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io
  use scale_prc

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !
  !> Values of scale_const passed to C++. The layout must match
  !! FElib::common::ConstTable (src_cpp/common/scale_const.hpp).
  type, public, bind(C) :: FElib_ConstTable
    real(c_double) :: PI, D2R, R2D
    real(c_double) :: EPS, EPS1, HUGE
    real(c_double) :: UNDEF, UNDEF8
    real(c_double) :: RADIUS, OHM, GRAV
    real(c_double) :: STB, KARMAN, R
    real(c_double) :: Mdry, Rdry, CPdry, CVdry, LAPS, LAPSdry
    real(c_double) :: Mvap, Rvap, CPvap, CVvap, CL, CI
    real(c_double) :: EPSvap, EPSTvap
    real(c_double) :: EMELT, TMELT
    real(c_double) :: LHV0, LHV00, LHS0, LHS00, LHF0, LHF00
    real(c_double) :: PSAT0, DWATR, DICE
    real(c_double) :: SOUND
    real(c_double) :: Pstd, PRE00, Tstd, TEM00, PPM
  end type FElib_ConstTable

  public :: FElib_cbind_SCALE_setup
  public :: FElib_cbind_SCALE_finalize
  public :: FElib_cbind_CONST_get

contains

  !> Set up the SCALE library for a C++ main program: MPI (PRC_MPIstart),
  !! the single-communicator process layout, the error handler, scale_io with
  !! the configuration file, the log, and scale_const (CONST_setup).
  !! This mirrors UNITTEST_init (scale_unittest_util.F90) with use_const=.true.
  !!
  !! @param app_name   NUL-terminated application name
  !! @param conf_fname NUL-terminated configuration file name; an empty string
  !!                   means no configuration file (/dev/null is opened, so
  !!                   the command-line arguments are not consulted)
  !! @param comm       [out] Fortran MPI communicator handle (MPI_Comm_f2c on the C side)
  !! @param myrank     [out] my rank
  !! @param nprocs     [out] number of processes
  !! @param ismaster   [out] 1 on the master process, 0 otherwise
  subroutine FElib_cbind_SCALE_setup( app_name, conf_fname, comm, myrank, nprocs, ismaster ) &
      bind(C, name="felib_cbind_scale_setup")
    use scale_const, only: CONST_setup
    implicit none
    character(kind=c_char), intent(in) :: app_name(*)
    character(kind=c_char), intent(in) :: conf_fname(*)
    integer(c_int), intent(out) :: comm
    integer(c_int), intent(out) :: myrank
    integer(c_int), intent(out) :: nprocs
    integer(c_int), intent(out) :: ismaster

    integer :: comm_, myrank_, nprocs_
    logical :: ismaster_
    character(len=H_LONG) :: app_name_, conf_fname_
    !--------------------------------------------------

    call cstr_to_fstr( app_name, app_name_ )
    call cstr_to_fstr( conf_fname, conf_fname_ )
    if ( len_trim(conf_fname_) == 0 ) conf_fname_ = '/dev/null'

    call PRC_MPIstart( comm_ )
    call PRC_SINGLECOM_setup( comm_,                     & ! [IN]
                              nprocs_, myrank_, ismaster_ ) ! [OUT]
    call PRC_ERRHANDLER_setup( .false., ismaster_ ) ! [IN]

    call IO_setup( trim(app_name_), trim(conf_fname_) )
    call IO_LOG_setup( myrank_, ismaster_ )

    call CONST_setup

    LOG_INFO("FElib_cbind_SCALE_setup",*) 'SCALE library is set up for the C++ main: ', trim(app_name_)

    comm     = int( comm_, c_int )
    myrank   = int( myrank_, c_int )
    nprocs   = int( nprocs_, c_int )
    ismaster = merge( 1_c_int, 0_c_int, ismaster_ )
    return
  end subroutine FElib_cbind_SCALE_setup

  !> Finalize the SCALE library (PRC_MPIfinish, which also finalizes MPI).
  subroutine FElib_cbind_SCALE_finalize() &
      bind(C, name="felib_cbind_scale_finalize")
    implicit none
    !--------------------------------------------------
    call PRC_MPIfinish()
    return
  end subroutine FElib_cbind_SCALE_finalize

  !> Copy the current values of scale_const into tbl.
  !! CONST_setup must have been called (e.g. by FElib_cbind_SCALE_setup).
  !! @param ok [out] 1 on success, 0 if the working precision RP is not double
  subroutine FElib_cbind_CONST_get( tbl, ok ) &
      bind(C, name="felib_cbind_const_get")
    use scale_const
    implicit none
    type(FElib_ConstTable), intent(out) :: tbl
    integer(c_int), intent(out) :: ok
    !--------------------------------------------------

    ! The C++ version uses double only (src_cpp/PORTING_STATUS.md §3).
    if ( RP /= DP ) then
      ok = 0_c_int
      return
    end if

    tbl%PI      = CONST_PI
    tbl%D2R     = CONST_D2R
    tbl%R2D     = CONST_R2D
    tbl%EPS     = CONST_EPS
    tbl%EPS1    = CONST_EPS1
    tbl%HUGE    = CONST_HUGE
    tbl%UNDEF   = CONST_UNDEF
    tbl%UNDEF8  = CONST_UNDEF8
    tbl%RADIUS  = CONST_RADIUS
    tbl%OHM     = CONST_OHM
    tbl%GRAV    = CONST_GRAV
    tbl%STB     = CONST_STB
    tbl%KARMAN  = CONST_KARMAN
    tbl%R       = CONST_R
    tbl%Mdry    = CONST_Mdry
    tbl%Rdry    = CONST_Rdry
    tbl%CPdry   = CONST_CPdry
    tbl%CVdry   = CONST_CVdry
    tbl%LAPS    = CONST_LAPS
    tbl%LAPSdry = CONST_LAPSdry
    tbl%Mvap    = CONST_Mvap
    tbl%Rvap    = CONST_Rvap
    tbl%CPvap   = CONST_CPvap
    tbl%CVvap   = CONST_CVvap
    tbl%CL      = CONST_CL
    tbl%CI      = CONST_CI
    tbl%EPSvap  = CONST_EPSvap
    tbl%EPSTvap = CONST_EPSTvap
    tbl%EMELT   = CONST_EMELT
    tbl%TMELT   = CONST_TMELT
    tbl%LHV0    = CONST_LHV0
    tbl%LHV00   = CONST_LHV00
    tbl%LHS0    = CONST_LHS0
    tbl%LHS00   = CONST_LHS00
    tbl%LHF0    = CONST_LHF0
    tbl%LHF00   = CONST_LHF00
    tbl%PSAT0   = CONST_PSAT0
    tbl%DWATR   = CONST_DWATR
    tbl%DICE    = CONST_DICE
    tbl%SOUND   = CONST_SOUND
    tbl%Pstd    = CONST_Pstd
    tbl%PRE00   = CONST_PRE00
    tbl%Tstd    = CONST_Tstd
    tbl%TEM00   = CONST_TEM00
    tbl%PPM     = CONST_PPM

    ok = 1_c_int
    return
  end subroutine FElib_cbind_CONST_get

!- private ------------------------------------------------

  !> Convert a NUL-terminated C string into a blank-padded Fortran string
  !! (truncated to len(fstr)).
  subroutine cstr_to_fstr( cstr, fstr )
    implicit none
    character(kind=c_char), intent(in) :: cstr(*)
    character(len=*), intent(out) :: fstr
    integer :: i
    !--------------------------------------------------
    fstr = ''
    do i = 1, len(fstr)
      if ( cstr(i) == c_null_char ) exit
      fstr(i:i) = cstr(i)
    end do
    return
  end subroutine cstr_to_fstr

end module scale_cbind_scalelib
