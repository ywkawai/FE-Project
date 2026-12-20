#include "scale_cbind_scalelib.hpp"

#include <stdexcept>

#include "scale_const.hpp"

// bind(C) routines in FElib/src/common/scale_cbind_scalelib.F90
extern "C" {
void felib_cbind_scale_setup(const char* app_name, const char* conf_fname, int* comm, int* myrank, int* nprocs,
                             int* ismaster);
void felib_cbind_scale_finalize();
void felib_cbind_const_get(FElib::common::ConstTable* tbl, int* ok);
}

namespace FElib {
namespace common {

ScaleProcInfo ScaleSetup(const std::string& app_name, const std::string& conf_fname)
{
    ScaleProcInfo p;
    int ismaster = 0;
    felib_cbind_scale_setup(app_name.c_str(), conf_fname.c_str(), &p.comm_f, &p.myrank, &p.nprocs, &ismaster);
    p.ismaster = (ismaster != 0);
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

}  // namespace common
}  // namespace FElib
