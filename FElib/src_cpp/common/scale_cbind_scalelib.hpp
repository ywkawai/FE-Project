/*
 * @par Description
 * C++ side of the C binding to the SCALE library (scalelib), through the
 * bind(C) routines of FElib/src/common/scale_cbind_scalelib.F90.
 *
 * These functions call Fortran: a program that uses them must also link
 * libScaleFECore (FElib Fortran), the SCALE library, MPI (Fortran), NetCDF
 * and the Fortran runtime. The rest of libScaleFECoreCpp does not depend on
 * them (they live in their own object file).
 *
 * Usage from a C++ main program:
 *   int main() {
 *     const ProcContext proc = ScaleSetup("my_app", "run.conf");  // MPI, IO, log, PROF, CONST
 *     ConstSyncFromFortran();                                     // Const() <- scale_const
 *     const int ret = RunScaleMain("my_app", [&] {
 *       ProfScope prof("Main_Loop", 0);   // PROF_rapstart / PROF_rapend
 *       LogInfo("my_app", "start");       // LOG_INFO
 *       ...                               // pass proc (or proc.comm) to the classes
 *       return 0;
 *     });                                 // an exception -> LOG_ERROR + PRC_abort
 *     ProfReport();                       // PROF_rapreport (all processes)
 *     ScaleFinalize();                    // also finalizes MPI
 *     return ret;
 *   }
 * When a Fortran main program has already set up SCALE, only
 * ConstSyncFromFortran() (and the log/profiler/abort functions) are needed.
 *
 * Error handling (src_cpp/PORTING_STATUS.md §5): the library throws
 * exceptions; the top level of a driver catches them (RunScaleMain) and
 * aborts all the processes with PRC_abort, so that the other processes do
 * not wait forever in a communication.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <exception>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "scale_proc_context.hpp"
#include "scale_prof.hpp"

namespace FElib {
namespace common {

//! Set up the SCALE library for a C++ main program, as UNITTEST_init does for
//! a Fortran test: PRC_MPIstart (MPI_Init), PRC_SINGLECOM_setup,
//! PRC_ERRHANDLER_setup, IO_setup, IO_LOG_setup, PROF_setup and CONST_setup.
//! @param conf_fname configuration file; empty means none (the command-line
//!        arguments are not consulted).
//! @return the context of PRC_LOCAL_COMM_WORLD (valid until ScaleFinalize).
//! Errors in the SCALE library abort the program (PRC_abort).
ProcContext ScaleSetup(const std::string& app_name, const std::string& conf_fname = "");

//! Finalize the SCALE library (PRC_MPIfinish, which also finalizes MPI and
//! frees the communicator returned by ScaleSetup).
void ScaleFinalize();

//! Replace Const() (common/scale_const.hpp) with the values of scale_const on
//! the Fortran side. CONST_setup must have been called (ScaleSetup() does).
//! @throws std::runtime_error if the Fortran side is not built with RP = double.
void ConstSyncFromFortran();

//------------------------------------------------------------------------------
// Log (LOG_INFO, LOG_WARN, LOG_ERROR, LOG_PROGRESS of scale_log.h)

//! Kinds of a log message. The values must match LOGKIND_* of scale_cbind_scalelib.F90.
enum class LogKind : int { kInfo = 0, kWarn = 1, kError = 2, kProgress = 3 };

//! Write a message to the log of the SCALE library.
//! INFO and PROGRESS go to the log file (if this process writes one); WARN and
//! ERROR go to standard output (or the log file with IO_WARN_ERROR_TO_LOG).
void LogWrite(LogKind kind, const std::string& where, const std::string& msg);

inline void LogInfo(const std::string& where, const std::string& msg) { LogWrite(LogKind::kInfo, where, msg); }
inline void LogWarn(const std::string& where, const std::string& msg) { LogWrite(LogKind::kWarn, where, msg); }
inline void LogError(const std::string& where, const std::string& msg) { LogWrite(LogKind::kError, where, msg); }
inline void LogProgress(const std::string& msg) { LogWrite(LogKind::kProgress, "", msg); }

//------------------------------------------------------------------------------
// Profiler (PROF_rapstart, PROF_rapend, PROF_rapreport of scale_prof)
//
// ProfStart, ProfEnd, ProfScope and ProfRapLevel are in scale_prof.hpp (no
// dependency on the SCALE library, so that the library can call them). Here,
// the SCALE library is registered as their backend.

//! Registers PROF_rapstart / PROF_rapend of the SCALE library as the backend of
//! ProfStart / ProfEnd (scale_prof.hpp), with the copy of PROF_rap_level, so
//! that the items above that level cost no call (PROF_setup must have been
//! called). ScaleSetup calls it; call it yourself only when a Fortran main
//! program has set up SCALE. If PROF_rap_level cannot be obtained, every item
//! is passed to the SCALE library (always correct, only slower).
//! @return the level (a large value if unknown).
int ProfSyncFromFortran();

//! Write the report of the time measurement to the log. Every process must call it.
void ProfReport();

//------------------------------------------------------------------------------
// Calendar and time manager (CALENDAR_setup and scale_time_manager of FElib Fortran)
//
// The time manager is the Fortran one (scale_time_manager), so that the time
// steps, the dates and the log messages are those of the Fortran programs:
//   CalendarSetup(); TimeManagerInit();          // PARAM_CALENDAR, PARAM_TIME
//   while (true) {
//     TimeManagerCheckState();                   // log the time; sets doresume
//     if (TimeManagerState().doresume) ...       // set the initial state
//     TimeManagerAdvance();                      // nowstep + 1; sets doend
//     ...                                        // one step
//     if (TimeManagerState().doend) break;
//   }
//   TimeManagerFinal();

//! State of the time manager. The layout must match FElib_TimeState of scale_cbind_scalelib.F90.
struct TimeState {
    double dtsec = 0.0;        //!< time step [s]
    double nowsec = 0.0;       //!< current time [s] since the start day
    double nowsubsec = 0.0;    //!< sub-second part of the current date
    double startsec = 0.0;     //!< start time [s]
    double durationsec = 0.0;  //!< duration [s]
    double nowdaysec = 0.0;    //!< current day and second combined [s] (TIME_NOWDAYSEC; the time of restart data)
    int nowdate[6] = {};       //!< current date (year, month, day, hour, minute, second)
    int nowstep = 0;           //!< current step, from 1
    int nstep = 0;             //!< number of steps
    int doresume = 0;          //!< 1 if the initial state is to be set (TIME_DOresume)
    int doend = 0;             //!< 1 if the last step has been done (TIME_DOend)
};

//! CALENDAR_setup (reads PARAM_CALENDAR).
void CalendarSetup();
//! A time in a unit (MSEC, SEC, MIN, HOUR or DAY) to seconds, with the calendar
//! of CalendarSetup (CALENDAR_unit2sec; it aborts for another unit).
double CalendarUnitToSec(double value, const std::string& unit);
//! TIME_manager_Init (reads PARAM_TIME). CalendarSetup must have been called.
//! @param setup_time_integration false for a program without time integration
//!        (a preprocess: TIME_DT and TIME_DURATION are not needed).
//! @param restart_in_basename if not empty, the restart file from which the
//!        start time is read when TIME_STARTDATE is not given.
//! restart_in_aggregate: whether the restart data of all processes are in one file.
void TimeManagerInit(bool setup_time_integration = true, const std::string& restart_in_basename = "",
                     bool restart_in_aggregate = false);
//! TIME_manager_Final.
void TimeManagerFinal();
//! TIME_manager_checkstate: log the current time and set doresume.
void TimeManagerCheckState();
//! TIME_manager_advance: advance the current time by one step and set doend.
void TimeManagerAdvance();
//! TIME_manager_report_timeintervals.
void TimeManagerReportIntervals();
//! The current state of the time manager.
TimeState TimeManagerState();
//! The label of the current time, YYYYMMDD-hhmmss.sss (TIME_gettimelabel).
std::string TimeLabel();

//------------------------------------------------------------------------------
// Tracers (TRACER_regist, TRACER_inq_id and the arrays TRACER_* of scale_tracer)
//
// The list of the tracers is that of the SCALE library: the tracers registered here are seen by
// the Fortran modules, and those registered by Fortran are seen here. The indices are 0-based
// (Fortran iq - 1).

//! Attributes of a tracer. The layout must match FElib_TracerAttr of scale_cbind_scalelib.F90.
//! The defaults are those of TRACER_regist: a passive tracer.
struct TracerAttr {
    double CV = 0.0;     //!< specific heat capacity at constant volume
    double CP = 0.0;     //!< specific heat capacity at constant pressure
    double R = 0.0;      //!< gas constant
    double ENGI0 = 0.0;  //!< internal energy offset at 0 K
    int advc = 1;        //!< 1 if the tracer is advected in the dynamical core
    int mass = 0;        //!< 1 if the tracer has mass (a part of the total density)
};

struct TracerInfo {
    std::string name, desc, unit;
    TracerAttr attr;
};

//! TRACER_regist for one tracer. SGS and REF have the defaults of TRACER_regist.
//! @return the index of the tracer.
//! @throws std::invalid_argument if the name is empty or already registered, or a string is too long
//!         for the SCALE library (which would truncate it).
int TracerRegist(const std::string& name, const std::string& desc, const std::string& unit, const TracerAttr& attr = {});
//! The number of the registered tracers (QA).
int TracerNum();
//! TRACER_inq_id: the index of the tracer, or -1 if it is not registered.
int TracerInqId(const std::string& name);
//! @throws std::out_of_range unless 0 <= iq < TracerNum().
TracerInfo TracerGet(int iq);
//! TRACER_finalize: forget the registered tracers.
void TracerFinalize();

//------------------------------------------------------------------------------
// Moist thermodynamics (scale_atmos_hydrometeor, scale_atmos_thermodyn and scale_atmos_saturation)
//
// The formulas used in the kernels are in atmosphere/scale_atmos_{hydrometeor,saturation,thermodyn}.hpp.

//! Sets up the three modules (ATMOS_HYDROMETEOR_setup etc.; reads PARAM_ATMOS_SATURATION).
//! @return the specific heats and the latent heat of the water substances.
atmosphere::HydrometeorTable AtmosMoistSetup();
//! ATMOS_HYDROMETEOR_regist for the water vapor only: registers the tracer QV, and the atmosphere of the
//! SCALE library is not dry any more. AtmosMoistSetup must have been called.
//! @return the index of QV.
//! @throws std::invalid_argument if QV or water substances are already registered.
int HydrometeorRegistQV();

//------------------------------------------------------------------------------
// Abort

//! Write msg with LOG_ERROR and abort all the processes (PRC_abort).
[[noreturn]] void ScaleAbort(const std::string& where, const std::string& msg);

//! Run the body of a driver (a callable returning int, or void for 0); if it
//! throws, write the message with LOG_ERROR and abort all the processes
//! (ScaleAbort). Use it at the top level of a C++ main program after ScaleSetup.
template <class F>
int RunScaleMain(const std::string& where, F&& body)
{
    try {
        if constexpr (std::is_void_v<decltype(body())>) {
            std::forward<F>(body)();
            return 0;
        } else {
            return static_cast<int>(std::forward<F>(body)());
        }
    } catch (const std::exception& e) {
        ScaleAbort(where, std::string("uncaught exception: ") + e.what());
    } catch (...) {
        ScaleAbort(where, "uncaught exception of an unknown type");
    }
}

}  // namespace common
}  // namespace FElib
