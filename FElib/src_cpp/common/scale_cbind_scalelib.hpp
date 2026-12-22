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

#include "scale_proc_context.hpp"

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
// Item names are truncated to H_SHORT (32) characters by the SCALE library, as
// for the Fortran callers; use the same names as the Fortran FElib to compare
// the reports. An item is measured if level <= PROF_rap_level (PARAM_PROF,
// default 2).
//
// The kernels of the library run asynchronously on the device. With fence =
// true (default), ProfStart and ProfEnd wait for all the device queues
// (utility::FenceAll) before reading the clock, so that an item contains the
// device work launched inside it (the GPU versions of the Fortran FElib wait
// at the end of their routines, e.g. !$acc wait in cal_tend). Without a
// device, the fence does nothing.
//
// Cost of an item that is not measured (level > PROF_rap_level): ProfStart and
// ProfEnd compare the level with a copy of PROF_rap_level held on the C++ side
// (inline, no call): neither the fence nor the call to Fortran is made. The
// copy is taken by ScaleSetup (or ProfSyncFromFortran, when a Fortran main
// program has set up SCALE); until then, and if PROF_rap_level cannot be
// obtained, every item is passed to Fortran (always correct, only slower).
// The name is passed with its length (no std::string is built, no NUL search).

namespace prof_detail {
//! Copy of PROF_rap_level (a large value = unknown: pass every item to Fortran).
inline int g_rap_level = 0x7fffffff;
void Start(std::string_view name, int level, bool fence);
void End(std::string_view name, int level, bool fence);
}  // namespace prof_detail

//! Take the copy of PROF_rap_level from the Fortran side (PROF_setup must have
//! been called). ScaleSetup calls it; call it yourself only when a Fortran main
//! program has set up SCALE. @return the level (a large value if unknown).
int ProfSyncFromFortran();

//! The level up to which the items are measured, as held on the C++ side.
inline int ProfRapLevel() { return prof_detail::g_rap_level; }

inline void ProfStart(std::string_view name, int level = 2, bool fence = true)
{
    if (level > prof_detail::g_rap_level) return;
    prof_detail::Start(name, level, fence);
}
inline void ProfEnd(std::string_view name, int level = 2, bool fence = true)
{
    if (level > prof_detail::g_rap_level) return;
    prof_detail::End(name, level, fence);
}

//! Write the report of the time measurement to the log. Every process must call it.
void ProfReport();

//! Measures the scope: ProfStart in the constructor, ProfEnd in the destructor.
//! The name is not copied: it must outlive the scope (a string literal does).
class ProfScope {
public:
    explicit ProfScope(std::string_view name, int level = 2, bool fence = true)
        : name_(name), level_(level), fence_(fence)
    {
        ProfStart(name_, level_, fence_);
    }
    ~ProfScope() { ProfEnd(name_, level_, fence_); }
    ProfScope(const ProfScope&) = delete;
    ProfScope& operator=(const ProfScope&) = delete;

private:
    std::string_view name_;
    int level_;
    bool fence_;
};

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
