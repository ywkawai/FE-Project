!-------------------------------------------------------------------------------
!> module common / C binding to the SCALE library (scalelib)
!!
!! @par Description
!!      bind(C) entry points through which the C++ version of FElib
!!      (FElib/src_cpp, common/scale_cbind_scalelib.hpp) sets up and uses
!!      the SCALE library: process/IO/log/profiler/constant setup,
!!      finalization, the values of scale_const, the log (LOG_INFO etc.),
!!      the profiler (PROF_rapstart etc.), PRC_abort, the calendar and the
!!      time manager (CALENDAR_setup, TIME_manager_* of scale_time_manager), the
!!      registration of tracers (TRACER_regist etc. of scale_tracer), and the setup of the
!!      moist thermodynamics (scale_atmos_hydrometeor etc.).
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
  public :: FElib_cbind_LOG_write
  public :: FElib_cbind_PROF_rapstart
  public :: FElib_cbind_PROF_rapend
  public :: FElib_cbind_PROF_rapreport
  public :: FElib_cbind_PROF_get_rap_level
  public :: FElib_cbind_PRC_abort
  public :: FElib_cbind_CALENDAR_setup
  public :: FElib_cbind_CALENDAR_unit2sec
  public :: FElib_cbind_TIME_manager_init
  public :: FElib_cbind_TIME_manager_final
  public :: FElib_cbind_TIME_manager_checkstate
  public :: FElib_cbind_TIME_manager_advance
  public :: FElib_cbind_TIME_manager_report_timeintervals
  public :: FElib_cbind_TIME_get_state
  public :: FElib_cbind_TIME_gettimelabel
  public :: FElib_cbind_TRACER_regist
  public :: FElib_cbind_TRACER_get_num
  public :: FElib_cbind_TRACER_get
  public :: FElib_cbind_TRACER_inq_id
  public :: FElib_cbind_TRACER_finalize
  public :: FElib_cbind_ATMOS_moist_setup
  public :: FElib_cbind_ATMOS_HYDROMETEOR_regist_qv
  public :: FElib_cbind_cstr_to_fstr

  !> Attributes of a tracer. The layout must match FElib::common::TracerAttr
  !! (src_cpp/common/scale_cbind_scalelib.hpp).
  type, public, bind(C) :: FElib_TracerAttr
    real(c_double) :: CV      !< specific heat capacity at constant volume (TRACER_CV)
    real(c_double) :: CP      !< specific heat capacity at constant pressure (TRACER_CP)
    real(c_double) :: R       !< gas constant (TRACER_R)
    real(c_double) :: ENGI0   !< internal energy offset at 0K (TRACER_ENGI0)
    integer(c_int) :: advc    !< 1 if the tracer is advected in the dynamical core (TRACER_ADVC)
    integer(c_int) :: mass    !< 1 if the tracer has mass (TRACER_MASS)
  end type FElib_TracerAttr

  !> Specific heats and latent heats of the water substances. The layout must match
  !! FElib::atmosphere::HydrometeorTable (src_cpp/atmosphere/scale_atmos_hydrometeor.hpp).
  type, public, bind(C) :: FElib_HydrometeorTable
    real(c_double) :: CV_VAPOR, CP_VAPOR
    real(c_double) :: CV_WATER, CP_WATER
    real(c_double) :: CV_ICE, CP_ICE
    real(c_double) :: LHV, LHF
    real(c_double) :: LHV0, TEM00
    real(c_double) :: emask  !< 1 if CONST_THERMODYN_TYPE is EXACT, 0 if it is SIMPLE
  end type FElib_HydrometeorTable

  !> State of the time manager passed to C++. The layout must match
  !! FElib::common::TimeState (src_cpp/common/scale_cbind_scalelib.hpp).
  type, public, bind(C) :: FElib_TimeState
    real(c_double) :: dtsec        !< time step [s] (TIME_DTSEC)
    real(c_double) :: nowsec       !< current time [s] since the start day (TIME_NOWSEC)
    real(c_double) :: nowsubsec    !< sub-second part of the current date (TIME_NOWSUBSEC)
    real(c_double) :: startsec     !< start time [s] (TIME_STARTSEC)
    real(c_double) :: durationsec  !< duration [s] (TIME_DURATIONSEC)
    real(c_double) :: nowdaysec    !< current day and second combined [s] (TIME_NOWDAYSEC)
    integer(c_int) :: nowdate(6)   !< current date (TIME_NOWDATE)
    integer(c_int) :: nowstep      !< current step, from 1 (TIME_NOWSTEP)
    integer(c_int) :: nstep        !< number of steps (TIME_NSTEP)
    integer(c_int) :: doresume     !< 1 if the initial state is to be set (TIME_DOresume)
    integer(c_int) :: doend        !< 1 if the last step has been done (TIME_DOend)
  end type FElib_TimeState

  !> Kinds of a log message (FElib_cbind_LOG_write). The values must match
  !! FElib::common::LogKind (src_cpp/common/scale_cbind_scalelib.hpp).
  integer(c_int), parameter :: LOGKIND_INFO     = 0
  integer(c_int), parameter :: LOGKIND_WARN     = 1
  integer(c_int), parameter :: LOGKIND_ERROR    = 2
  integer(c_int), parameter :: LOGKIND_PROGRESS = 3

contains

  !> Set up the SCALE library for a C++ main program: MPI (PRC_MPIstart),
  !! the single-communicator process layout, the error handler, scale_io with
  !! the configuration file, the log, the profiler (PROF_setup, which reads
  !! PARAM_PROF) and scale_const (CONST_setup).
  !! This mirrors UNITTEST_init (scale_unittest_util.F90) with use_const=.true.,
  !! plus PROF_setup as in the model drivers (e.g. mod_dg_driver.F90).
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
    use scale_prof, only: PROF_setup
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

    call FElib_cbind_cstr_to_fstr( app_name, app_name_ )
    call FElib_cbind_cstr_to_fstr( conf_fname, conf_fname_ )
    if ( len_trim(conf_fname_) == 0 ) conf_fname_ = '/dev/null'

    call PRC_MPIstart( comm_ )
    call PRC_SINGLECOM_setup( comm_,                     & ! [IN]
                              nprocs_, myrank_, ismaster_ ) ! [OUT]
    call PRC_ERRHANDLER_setup( .false., ismaster_ ) ! [IN]

    call IO_setup( trim(app_name_), trim(conf_fname_) )
    call IO_LOG_setup( myrank_, ismaster_ )

    call PROF_setup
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

  !> Write a message to the log of the SCALE library with the LOG_* macros
  !! (scale_log.h): INFO and PROGRESS go to the log file (if this process
  !! writes one), WARN and ERROR to IO_FID_DIAG (standard output, or the log
  !! file with IO_WARN_ERROR_TO_LOG).
  !! @param kind     LOGKIND_INFO, LOGKIND_WARN, LOGKIND_ERROR or LOGKIND_PROGRESS
  !! @param where    NUL-terminated name of the caller (unused for PROGRESS)
  !! @param msg      message (not NUL-terminated)
  !! @param msg_len  length of msg
  subroutine FElib_cbind_LOG_write( kind, where, msg, msg_len ) &
      bind(C, name="felib_cbind_log_write")
    implicit none
    integer(c_int), value, intent(in) :: kind
    character(kind=c_char), intent(in) :: where(*)
    integer(c_int), value, intent(in) :: msg_len
    character(kind=c_char), intent(in) :: msg(msg_len)

    character(len=H_MID) :: where_
    character(len=:), allocatable :: msg_
    integer :: i
    !--------------------------------------------------

    call FElib_cbind_cstr_to_fstr( where, where_ )
    allocate( character(len=max(msg_len,0)) :: msg_ )
    do i = 1, msg_len
      msg_(i:i) = msg(i)
    end do

    select case( kind )
    case( LOGKIND_WARN )
      LOG_WARN(trim(where_),'(1x,A)') msg_
    case( LOGKIND_ERROR )
      LOG_ERROR(trim(where_),'(1x,A)') msg_
    case( LOGKIND_PROGRESS )
      LOG_PROGRESS('(1x,A)') msg_
    case default
      LOG_INFO(trim(where_),'(1x,A)') msg_
    end select
    return
  end subroutine FElib_cbind_LOG_write

  !> Start the time measurement of an item (PROF_rapstart).
  !! The C++ side calls this only if level <= PROF_rap_level
  !! (FElib_cbind_PROF_get_rap_level), so an item that is not measured costs
  !! no call. The name is truncated to H_SHORT characters, as in the Fortran callers.
  !! @param name      name of the item (not NUL-terminated)
  !! @param name_len  length of name
  !! @param level     level of the item
  subroutine FElib_cbind_PROF_rapstart( name, name_len, level ) &
      bind(C, name="felib_cbind_prof_rapstart")
    use scale_prof, only: PROF_rapstart
    implicit none
    integer(c_int), value, intent(in) :: name_len
    character(kind=c_char), intent(in) :: name(name_len)
    integer(c_int), value, intent(in) :: level
    character(len=H_SHORT) :: name_
    integer :: n, i
    !--------------------------------------------------
    n = min( int(name_len), H_SHORT )
    do i = 1, n
      name_(i:i) = name(i)
    end do
    call PROF_rapstart( name_(1:n), int(level) )
    return
  end subroutine FElib_cbind_PROF_rapstart

  !> End the time measurement of an item (PROF_rapend). See FElib_cbind_PROF_rapstart.
  subroutine FElib_cbind_PROF_rapend( name, name_len, level ) &
      bind(C, name="felib_cbind_prof_rapend")
    use scale_prof, only: PROF_rapend
    implicit none
    integer(c_int), value, intent(in) :: name_len
    character(kind=c_char), intent(in) :: name(name_len)
    integer(c_int), value, intent(in) :: level
    character(len=H_SHORT) :: name_
    integer :: n, i
    !--------------------------------------------------
    n = min( int(name_len), H_SHORT )
    do i = 1, n
      name_(i:i) = name(i)
    end do
    call PROF_rapend( name_(1:n), int(level) )
    return
  end subroutine FElib_cbind_PROF_rapend

  !> Write the report of the time measurement to the log (PROF_rapreport).
  !! Every process of the communicator must call it (it gathers the times).
  subroutine FElib_cbind_PROF_rapreport() &
      bind(C, name="felib_cbind_prof_rapreport")
    use scale_prof, only: PROF_rapreport
    implicit none
    !--------------------------------------------------
    call PROF_rapreport
    return
  end subroutine FElib_cbind_PROF_rapreport

  !> Get PROF_rap_level (items of a higher level are not measured), so that
  !! the C++ side can skip PROF_rapstart/PROF_rapend (and the device fence)
  !! of such items without calling Fortran.
  !! scale_prof does not make PROF_rap_level public, and scalelib is not
  !! changed for the C++ version, so PARAM_PROF is read again here with the
  !! same members and defaults as PROF_setup (scale_prof.F90). If it cannot be
  !! read (e.g. a member is added to PARAM_PROF in a later SCALE), level is
  !! set to huge(level): the C++ side then calls Fortran for every item, which
  !! is always correct. PROF_setup must have been called (ScaleSetup does).
  !! @param level [out] PROF_rap_level, or huge(level) if unknown
  subroutine FElib_cbind_PROF_get_rap_level( level ) &
      bind(C, name="felib_cbind_prof_get_rap_level")
    implicit none
    integer(c_int), intent(out) :: level

    integer :: PROF_rap_level
    logical :: PROF_mpi_barrier
    logical :: PROF_count_bytes
    namelist / PARAM_PROF / &
         PROF_rap_level, &
         PROF_mpi_barrier, &
         PROF_count_bytes
    integer :: ierr
    !--------------------------------------------------

    PROF_rap_level   = 2       ! the defaults of scale_prof.F90
    PROF_mpi_barrier = .false.
    PROF_count_bytes = .false.

    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_PROF,iostat=ierr)
    if ( ierr > 0 ) then
      LOG_WARN("FElib_cbind_PROF_get_rap_level",*) 'PARAM_PROF cannot be read here; every PROF item is passed to PROF_rapstart'
      level = huge(level)
    else
      level = int( PROF_rap_level, c_int )  ! ierr < 0: no PARAM_PROF, the default
    end if
    return
  end subroutine FElib_cbind_PROF_get_rap_level

  !> Abort all the processes (PRC_abort).
  subroutine FElib_cbind_PRC_abort() &
      bind(C, name="felib_cbind_prc_abort")
    implicit none
    !--------------------------------------------------
    call PRC_abort
    return
  end subroutine FElib_cbind_PRC_abort

!- calendar and time manager --------------------------------

  !> CALENDAR_setup (reads PARAM_CALENDAR).
  subroutine FElib_cbind_CALENDAR_setup() &
      bind(C, name="felib_cbind_calendar_setup")
    use scale_calendar, only: CALENDAR_setup
    implicit none
    !--------------------------------------------------
    call CALENDAR_setup
    return
  end subroutine FElib_cbind_CALENDAR_setup

  !> CALENDAR_unit2sec: value in unit (MSEC, SEC, MIN, HOUR, DAY) to seconds,
  !! with the calendar of CALENDAR_setup.
  subroutine FElib_cbind_CALENDAR_unit2sec( second, val, unit ) &
      bind(C, name="felib_cbind_calendar_unit2sec")
    use scale_calendar, only: CALENDAR_unit2sec
    implicit none
    real(c_double), intent(out) :: second
    real(c_double), value :: val
    character(kind=c_char), intent(in) :: unit(*)
    character(len=H_SHORT) :: unit_f
    real(DP) :: second_f
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( unit, unit_f )
    call CALENDAR_unit2sec( second_f, real(val, DP), unit_f )
    second = real( second_f, c_double )
    return
  end subroutine FElib_cbind_CALENDAR_unit2sec

  !> TIME_manager_Init (reads PARAM_TIME). CALENDAR_setup must have been called.
  !! setup_tinteg: setup_TimeIntegration (0: no time integration, as in the
  !! preprocess); restart_in_basename: the restart file from which the start
  !! time is read if TIME_STARTDATE is not given (not passed if empty);
  !! restart_in_aggregate: 1 if the restart data of all processes are in one file.
  subroutine FElib_cbind_TIME_manager_init( setup_tinteg, restart_in_basename, restart_in_aggregate ) &
      bind(C, name="felib_cbind_time_manager_init")
    use scale_time_manager, only: TIME_manager_Init
    implicit none
    integer(c_int), value, intent(in) :: setup_tinteg
    character(kind=c_char), intent(in) :: restart_in_basename(*)
    integer(c_int), value, intent(in) :: restart_in_aggregate
    character(len=H_LONG) :: basename
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( restart_in_basename, basename )
    if ( basename /= '' ) then
      call TIME_manager_Init( setup_tinteg /= 0, basename, restart_in_aggregate /= 0 )
    else
      call TIME_manager_Init( setup_tinteg /= 0 )
    end if
    return
  end subroutine FElib_cbind_TIME_manager_init

  !> TIME_manager_Final.
  subroutine FElib_cbind_TIME_manager_final() &
      bind(C, name="felib_cbind_time_manager_final")
    use scale_time_manager, only: TIME_manager_Final
    implicit none
    !--------------------------------------------------
    call TIME_manager_Final
    return
  end subroutine FElib_cbind_TIME_manager_final

  !> TIME_manager_checkstate: report the current time to the log and set TIME_DOresume.
  subroutine FElib_cbind_TIME_manager_checkstate() &
      bind(C, name="felib_cbind_time_manager_checkstate")
    use scale_time_manager, only: TIME_manager_checkstate
    implicit none
    !--------------------------------------------------
    call TIME_manager_checkstate
    return
  end subroutine FElib_cbind_TIME_manager_checkstate

  !> TIME_manager_advance: advance the current time by one step (sets TIME_DOend).
  subroutine FElib_cbind_TIME_manager_advance() &
      bind(C, name="felib_cbind_time_manager_advance")
    use scale_time_manager, only: TIME_manager_advance
    implicit none
    !--------------------------------------------------
    call TIME_manager_advance
    return
  end subroutine FElib_cbind_TIME_manager_advance

  !> TIME_manager_report_timeintervals.
  subroutine FElib_cbind_TIME_manager_report_timeintervals() &
      bind(C, name="felib_cbind_time_manager_report_timeintervals")
    use scale_time_manager, only: TIME_manager_report_timeintervals
    implicit none
    !--------------------------------------------------
    call TIME_manager_report_timeintervals
    return
  end subroutine FElib_cbind_TIME_manager_report_timeintervals

  !> Copy the state of the time manager into st.
  subroutine FElib_cbind_TIME_get_state( st ) &
      bind(C, name="felib_cbind_time_get_state")
    use scale_time_manager, only: &
      TIME_NOWDATE, TIME_NOWSEC, TIME_NOWSUBSEC, TIME_NOWSTEP, TIME_NSTEP, &
      TIME_DTSEC, TIME_STARTSEC, TIME_DURATIONSEC, TIME_DOresume, TIME_DOend, &
      TIME_NOWDAYSEC
    implicit none
    type(FElib_TimeState), intent(out) :: st
    !--------------------------------------------------
    st%dtsec       = real( TIME_DTSEC, c_double )
    st%nowsec      = real( TIME_NOWSEC, c_double )
    st%nowsubsec   = real( TIME_NOWSUBSEC, c_double )
    st%startsec    = real( TIME_STARTSEC, c_double )
    st%durationsec = real( TIME_DURATIONSEC, c_double )
    st%nowdaysec   = real( TIME_NOWDAYSEC, c_double )
    st%nowdate(:)  = int( TIME_NOWDATE(1:6), c_int )
    st%nowstep     = int( TIME_NOWSTEP, c_int )
    st%nstep       = int( TIME_NSTEP, c_int )
    st%doresume    = merge( 1_c_int, 0_c_int, TIME_DOresume )
    st%doend       = merge( 1_c_int, 0_c_int, TIME_DOend )
    return
  end subroutine FElib_cbind_TIME_get_state

  !> The label of the current time, YYYYMMDD-hhmmss.sss (TIME_gettimelabel),
  !! as a NUL-terminated string in label(len) (len >= 20).
  subroutine FElib_cbind_TIME_gettimelabel( label, len ) &
      bind(C, name="felib_cbind_time_gettimelabel")
    use scale_time, only: TIME_gettimelabel
    implicit none
    integer(c_int), value :: len
    character(kind=c_char), intent(out) :: label(len)
    character(len=19) :: timelabel
    integer :: i, n
    !--------------------------------------------------
    call TIME_gettimelabel( timelabel )
    n = min( len_trim(timelabel), int(len) - 1 )
    do i = 1, n
      label(i) = timelabel(i:i)
    end do
    label(n+1) = c_null_char
    return
  end subroutine FElib_cbind_TIME_gettimelabel

!- strings ---------------------------------------------------



  !> TRACER_regist for one tracer.
  !! @param name, desc, unit NUL-terminated strings
  !! @param iq [out] index of the tracer (from 1); 0 if a string is too long (nothing is registered)
  subroutine FElib_cbind_TRACER_regist( name, desc, unit, attr, iq ) &
      bind(C, name="felib_cbind_tracer_regist")
    use scale_tracer, only: TRACER_regist
    implicit none
    character(kind=c_char), intent(in) :: name(*), desc(*), unit(*)
    type(FElib_TracerAttr), intent(in) :: attr
    integer(c_int), intent(out) :: iq

    character(len=H_SHORT) :: name_(1), unit_(1)
    character(len=H_MID) :: desc_(1)
    integer :: iq_
    !--------------------------------------------------
    iq = 0_c_int
    if ( cstr_len(name) > H_SHORT .or. cstr_len(desc) > H_MID .or. cstr_len(unit) > H_SHORT ) return

    call FElib_cbind_cstr_to_fstr( name, name_(1) )
    call FElib_cbind_cstr_to_fstr( desc, desc_(1) )
    call FElib_cbind_cstr_to_fstr( unit, unit_(1) )
    call TRACER_regist( iq_, 1, name_, desc_, unit_,                                  &
      CV=(/ real(attr%CV,RP) /), CP=(/ real(attr%CP,RP) /), R=(/ real(attr%R,RP) /),  &
      ENGI0=(/ real(attr%ENGI0,RP) /), ADVC=(/ attr%advc /= 0 /), MASS=(/ attr%mass /= 0 /) )
    iq = int( iq_, c_int )
    return
  end subroutine FElib_cbind_TRACER_regist

  !> The number of the registered tracers (QA).
  subroutine FElib_cbind_TRACER_get_num( num ) &
      bind(C, name="felib_cbind_tracer_get_num")
    use scale_tracer, only: QA
    implicit none
    integer(c_int), intent(out) :: num
    !--------------------------------------------------
    num = int( QA, c_int )
    return
  end subroutine FElib_cbind_TRACER_get_num

  !> The strings and the attributes of tracer iq (1 <= iq <= QA).
  !! @param name, desc, unit [out] NUL-terminated; the sizes are at least str_len
  subroutine FElib_cbind_TRACER_get( iq, name, desc, unit, str_len, attr ) &
      bind(C, name="felib_cbind_tracer_get")
    use scale_tracer, only: &
      TRACER_NAME, TRACER_DESC, TRACER_UNIT, TRACER_CV, TRACER_CP, TRACER_R, TRACER_ENGI0, &
      TRACER_ADVC, TRACER_MASS
    implicit none
    integer(c_int), value :: iq
    integer(c_int), value :: str_len
    character(kind=c_char), intent(out) :: name(str_len), desc(str_len), unit(str_len)
    type(FElib_TracerAttr), intent(out) :: attr
    !--------------------------------------------------
    call fstr_to_cstr( TRACER_NAME(iq), name )
    call fstr_to_cstr( TRACER_DESC(iq), desc )
    call fstr_to_cstr( TRACER_UNIT(iq), unit )
    attr%CV    = TRACER_CV(iq)
    attr%CP    = TRACER_CP(iq)
    attr%R     = TRACER_R(iq)
    attr%ENGI0 = TRACER_ENGI0(iq)
    attr%advc  = merge( 1_c_int, 0_c_int, TRACER_ADVC(iq) )
    attr%mass  = merge( 1_c_int, 0_c_int, TRACER_MASS(iq) > 0.0_RP )
    return
  end subroutine FElib_cbind_TRACER_get

  !> TRACER_inq_id: the index of a tracer (from 1), or -1 if it is not registered.
  subroutine FElib_cbind_TRACER_inq_id( name, iq ) &
      bind(C, name="felib_cbind_tracer_inq_id")
    use scale_tracer, only: TRACER_inq_id
    implicit none
    character(kind=c_char), intent(in) :: name(*)
    integer(c_int), intent(out) :: iq

    character(len=H_LONG) :: name_
    integer :: iq_
    !--------------------------------------------------
    call FElib_cbind_cstr_to_fstr( name, name_ )
    call TRACER_inq_id( name_, iq_ )
    iq = int( iq_, c_int )
    return
  end subroutine FElib_cbind_TRACER_inq_id

  !> TRACER_finalize: forget the registered tracers.
  subroutine FElib_cbind_TRACER_finalize() &
      bind(C, name="felib_cbind_tracer_finalize")
    use scale_tracer, only: TRACER_finalize
    implicit none
    !--------------------------------------------------
    call TRACER_finalize
    return
  end subroutine FElib_cbind_TRACER_finalize

  !> Set up the moist thermodynamics of the SCALE library, as the model drivers and the
  !! atmospheric component do (ATMOS_HYDROMETEOR_setup, ATMOS_THERMODYN_setup, ATMOS_SATURATION_setup).
  !! @param tbl [out] the values of scale_atmos_hydrometeor
  subroutine FElib_cbind_ATMOS_moist_setup( tbl ) &
      bind(C, name="felib_cbind_atmos_moist_setup")
    use scale_const, only: &
      CONST_LHV0, CONST_TEM00, CONST_THERMODYN_TYPE
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_setup, &
      CV_VAPOR, CP_VAPOR, CV_WATER, CP_WATER, CV_ICE, CP_ICE, LHV, LHF
    use scale_atmos_thermodyn, only: ATMOS_THERMODYN_setup
    use scale_atmos_saturation, only: ATMOS_SATURATION_setup
    implicit none
    type(FElib_HydrometeorTable), intent(out) :: tbl
    !--------------------------------------------------
    call ATMOS_HYDROMETEOR_setup ! aborts if CONST_THERMODYN_TYPE is neither EXACT nor SIMPLE
    call ATMOS_THERMODYN_setup
    call ATMOS_SATURATION_setup
    tbl%CV_VAPOR = CV_VAPOR
    tbl%CP_VAPOR = CP_VAPOR
    tbl%CV_WATER = CV_WATER
    tbl%CP_WATER = CP_WATER
    tbl%CV_ICE   = CV_ICE
    tbl%CP_ICE   = CP_ICE
    tbl%LHV      = LHV
    tbl%LHF      = LHF
    tbl%LHV0     = CONST_LHV0
    tbl%TEM00    = CONST_TEM00
    tbl%emask    = merge( 1.0_c_double, 0.0_c_double, CONST_THERMODYN_TYPE == 'EXACT' )
    return
  end subroutine FElib_cbind_ATMOS_moist_setup

  !> ATMOS_HYDROMETEOR_regist for the water vapor only (as ATMOS_USE_QV of the model).
  !! FElib_cbind_ATMOS_moist_setup must have been called.
  !! @param iq [out] index of the tracer QV (from 1); 0 if water substances are already registered
  subroutine FElib_cbind_ATMOS_HYDROMETEOR_regist_qv( iq ) &
      bind(C, name="felib_cbind_atmos_hydrometeor_regist_qv")
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_dry, &
      ATMOS_HYDROMETEOR_regist
    implicit none
    integer(c_int), intent(out) :: iq

    integer :: iq_
    !--------------------------------------------------
    iq = 0_c_int
    if ( .not. ATMOS_HYDROMETEOR_dry ) return

    call ATMOS_HYDROMETEOR_regist( 0, 0,                                 & ! (in)
      (/'QV'/),                                                          & ! (in)
      (/'Ratio of Water Vapor mass to total mass (Specific humidity)'/), & ! (in)
      (/'kg/kg'/),                                                       & ! (in)
      iq_                                                                ) ! (out)
    iq = int( iq_, c_int )
    return
  end subroutine FElib_cbind_ATMOS_HYDROMETEOR_regist_qv

  !> Convert a NUL-terminated C string into a blank-padded Fortran string
  !! (truncated to len(fstr)). Also used by the other C binding modules.
  subroutine FElib_cbind_cstr_to_fstr( cstr, fstr )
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
  end subroutine FElib_cbind_cstr_to_fstr

  !> Copy a Fortran string without the trailing blanks to a NUL-terminated string (truncated to its size).
  subroutine fstr_to_cstr( fstr, cstr )
    implicit none
    character(len=*), intent(in) :: fstr
    character(kind=c_char), intent(out) :: cstr(:)
    integer :: i, n
    !--------------------------------------------------
    n = min( len_trim(fstr), size(cstr) - 1 )
    do i = 1, n
      cstr(i) = fstr(i:i)
    end do
    cstr(n+1:) = c_null_char
    return
  end subroutine fstr_to_cstr

  !> Length of a NUL-terminated string.
  function cstr_len( cstr ) result(n)
    implicit none
    character(kind=c_char), intent(in) :: cstr(*)
    integer :: n
    !--------------------------------------------------
    n = 0
    do while ( cstr(n+1) /= c_null_char )
      n = n + 1
    end do
    return
  end function cstr_len

end module scale_cbind_scalelib
