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
void felib_cbind_time_manager_init(int setup_tinteg, const char* restart_in_basename, int restart_in_aggregate);
void felib_cbind_time_manager_final();
void felib_cbind_time_manager_checkstate();
void felib_cbind_time_manager_advance();
void felib_cbind_time_manager_report_timeintervals();
void felib_cbind_time_get_state(FElib::common::TimeState* st);
void felib_cbind_time_gettimelabel(char* label, int len);
void felib_cbind_tracer_regist(const char* name, const char* desc, const char* unit,
                               const FElib::common::TracerAttr* attr, int* iq);
void felib_cbind_tracer_get_num(int* num);
void felib_cbind_tracer_get(int iq, char* name, char* desc, char* unit, int str_len, FElib::common::TracerAttr* attr);
void felib_cbind_tracer_inq_id(const char* name, int* iq);
void felib_cbind_tracer_finalize();
void felib_cbind_atmos_moist_setup(FElib::atmosphere::HydrometeorTable* tbl);
void felib_cbind_atmos_hydrometeor_regist_qv(int* iq);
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
void TimeManagerInit(bool setup_time_integration, const std::string& restart_in_basename, bool restart_in_aggregate)
{
    felib_cbind_time_manager_init(setup_time_integration ? 1 : 0, restart_in_basename.c_str(),
                                  restart_in_aggregate ? 1 : 0);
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

int TracerRegist(const std::string& name, const std::string& desc, const std::string& unit, const TracerAttr& attr)
{
    if (name.empty()) throw std::invalid_argument("TracerRegist: the name is empty");
    if (TracerInqId(name) >= 0) throw std::invalid_argument("TracerRegist: " + name + " is already registered");
    int iq = 0;
    felib_cbind_tracer_regist(name.c_str(), desc.c_str(), unit.c_str(), &attr, &iq);
    if (iq < 1) throw std::invalid_argument("TracerRegist: the name, description or unit of " + name + " is too long");
    return iq - 1;
}

int TracerNum()
{
    int num = 0;
    felib_cbind_tracer_get_num(&num);
    return num;
}

int TracerInqId(const std::string& name)
{
    int iq = -1;
    felib_cbind_tracer_inq_id(name.c_str(), &iq);
    return iq < 1 ? -1 : iq - 1;
}

TracerInfo TracerGet(int iq)
{
    if (iq < 0 || iq >= TracerNum()) throw std::out_of_range("TracerGet: no tracer " + std::to_string(iq));
    constexpr int kLen = 256;  // > H_SHORT, H_MID
    char name[kLen], desc[kLen], unit[kLen];
    TracerInfo t;
    felib_cbind_tracer_get(iq + 1, name, desc, unit, kLen, &t.attr);
    t.name = name;
    t.desc = desc;
    t.unit = unit;
    return t;
}

void TracerFinalize() { felib_cbind_tracer_finalize(); }

atmosphere::HydrometeorTable AtmosMoistSetup()
{
    atmosphere::HydrometeorTable tbl{};
    felib_cbind_atmos_moist_setup(&tbl);
    return tbl;
}

int HydrometeorRegistQV()
{
    if (TracerInqId("QV") >= 0) throw std::invalid_argument("HydrometeorRegistQV: QV is already registered");
    int iq = 0;
    felib_cbind_atmos_hydrometeor_regist_qv(&iq);
    if (iq < 1) throw std::invalid_argument("HydrometeorRegistQV: water substances are already registered");
    return iq - 1;
}

}  // namespace common
}  // namespace FElib
