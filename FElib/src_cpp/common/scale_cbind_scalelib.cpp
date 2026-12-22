#include "scale_cbind_scalelib.hpp"

#include <cstdlib>
#include <stdexcept>

#include "scale_const.hpp"
#include "utility/device.hpp"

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
    prof_detail::g_rap_level = level;
    return level;
}

namespace prof_detail {

void Start(std::string_view name, int level, bool fence)
{
    if (fence) utility::FenceAll();
    felib_cbind_prof_rapstart(name.data(), static_cast<int>(name.size()), level);
}

void End(std::string_view name, int level, bool fence)
{
    if (fence) utility::FenceAll();
    felib_cbind_prof_rapend(name.data(), static_cast<int>(name.size()), level);
}

}  // namespace prof_detail

void ProfReport() { felib_cbind_prof_rapreport(); }

void ScaleAbort(const std::string& where, const std::string& msg)
{
    LogError(where, msg);
    felib_cbind_prc_abort();
    std::abort();  // PRC_abort does not return
}

}  // namespace common
}  // namespace FElib
