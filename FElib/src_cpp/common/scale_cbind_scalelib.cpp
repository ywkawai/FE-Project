#include "scale_cbind_scalelib.hpp"

#include <cstdlib>
#include <stdexcept>

#include "scale_const.hpp"

// bind(C) routines in FElib/src/common/scale_cbind_scalelib.F90
extern "C" {
void felib_cbind_scale_setup(const char* app_name, const char* conf_fname, int* comm, int* myrank, int* nprocs,
                             int* ismaster);
void felib_cbind_scale_finalize();
void felib_cbind_const_get(FElib::common::ConstTable* tbl, int* ok);
void felib_cbind_log_write(int kind, const char* where, const char* msg, int msg_len);
void felib_cbind_prof_rapstart(const char* name, int name_len, int level);
void felib_cbind_prof_rapend(const char* name, int name_len, int level);
void felib_cbind_prof_rapreport();
void felib_cbind_prof_get_rap_level(int* level);
void felib_cbind_prc_abort();
void felib_cbind_calendar_setup();
void felib_cbind_calendar_unit2sec(double* second, double val, const char* unit);
void felib_cbind_time_manager_init(int setup_tinteg, const char* restart_in_basename);
void felib_cbind_time_manager_final();
void felib_cbind_time_manager_checkstate();
void felib_cbind_time_manager_advance();
void felib_cbind_time_manager_report_timeintervals();
void felib_cbind_time_get_state(FElib::common::TimeState* st);
void felib_cbind_time_gettimelabel(char* label, int len);
}

namespace FElib {
namespace common {

ProcContext ScaleSetup(const std::string& app_name, const std::string& conf_fname)
{
    int comm_f = 0, myrank = 0, nprocs = 0, ismaster = 0;
    felib_cbind_scale_setup(app_name.c_str(), conf_fname.c_str(), &comm_f, &myrank, &nprocs, &ismaster);
    ProcContext p;
    p.comm = MPI_Comm_f2c(static_cast<MPI_Fint>(comm_f));
    p.myrank = myrank;
    p.nprocs = nprocs;
    p.ismaster = (ismaster != 0);
    ProfSyncFromFortran();
    return p;
}

void ScaleFinalize() { felib_cbind_scale_finalize(); }

void ConstSyncFromFortran()
{
    ConstTable t{};
    int ok = 0;
    felib_cbind_const_get(&t, &ok);
    if (ok == 0) {
        throw std::runtime_error("ConstSyncFromFortran: the Fortran side is not built in double precision (RP /= DP)");
    }
    const_detail::Set(t);
}

void LogWrite(LogKind kind, const std::string& where, const std::string& msg)
{
    felib_cbind_log_write(static_cast<int>(kind), where.c_str(), msg.data(), static_cast<int>(msg.size()));
}

int ProfSyncFromFortran()
{
    int level = 0;
    felib_cbind_prof_get_rap_level(&level);
    SetProfBackend(ProfBackend{&felib_cbind_prof_rapstart, &felib_cbind_prof_rapend}, level);
    return level;
}

void ProfReport() { felib_cbind_prof_rapreport(); }

void ScaleAbort(const std::string& where, const std::string& msg)
{
    LogError(where, msg);
    felib_cbind_prc_abort();
    std::abort();  // PRC_abort does not return
}

void CalendarSetup() { felib_cbind_calendar_setup(); }
double CalendarUnitToSec(double value, const std::string& unit)
{
    double sec = 0.0;
    felib_cbind_calendar_unit2sec(&sec, value, unit.c_str());
    return sec;
}
void TimeManagerInit(bool setup_time_integration, const std::string& restart_in_basename)
{
    felib_cbind_time_manager_init(setup_time_integration ? 1 : 0, restart_in_basename.c_str());
}
void TimeManagerFinal() { felib_cbind_time_manager_final(); }
void TimeManagerCheckState() { felib_cbind_time_manager_checkstate(); }
void TimeManagerAdvance() { felib_cbind_time_manager_advance(); }
void TimeManagerReportIntervals() { felib_cbind_time_manager_report_timeintervals(); }
TimeState TimeManagerState()
{
    TimeState st;
    felib_cbind_time_get_state(&st);
    return st;
}

std::string TimeLabel()
{
    char label[32];
    felib_cbind_time_gettimelabel(label, static_cast<int>(sizeof(label)));
    return label;
}

}  // namespace common
}  // namespace FElib
