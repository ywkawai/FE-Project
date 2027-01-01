/*
 * @par Description
 * See ocean_dyn.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "ocean/ocean_dyn.hpp"

#include <optional>
#include <stdexcept>

#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using common::Const;
using std::size_t;

OceanDyn::OceanDyn(const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                   common::TimeManagerComponent& tm)
{
    // The schemes of the time integration are not used (also in Fortran).
    std::string EQS_TYPE = "SLAB", TINTEG_TYPE = "ERK_SSP_3s3o", TINTEG_TYPE_TRACER = "ERK_SSP_3s3o";
    double TIME_DT = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC";
#define NML(v) {#v, v}
    common::ReadNamelist(conf, "PARAM_OCEAN_DYN",
                         {NML(EQS_TYPE), NML(TINTEG_TYPE), NML(TINTEG_TYPE_TRACER), NML(TIME_DT), NML(TIME_DT_UNIT)},
                         "OceanDyn_setup");
#undef NML
    if (EQS_TYPE != "SLAB" && EQS_TYPE != "FIXED_INIT_TEMP") {
        throw std::invalid_argument("PARAM_OCEAN_DYN: EQS_TYPE must be SLAB or FIXED_INIT_TEMP: " + EQS_TYPE);
    }
    slab_ = EQS_TYPE == "SLAB";

    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    tm_process_id_ = tm.RegistProcess("OCEAN_DYN", dt);
    temp_per_heat_ = tm.ProcessDtSec(tm_process_id_) / (hydro.CV_WATER * Const().DWATR);
}

void OceanDyn::Update(OceanVars& vars) const
{
    if (!slab_) return;
    const double coef = temp_per_heat_;
    auto& therm_f = vars.PrgVars()[OceanVars::THERM];
    for (int n = 0; n < therm_f.LocalMeshNum(); ++n) {
        const auto therm = therm_f.Local(n).DeviceData().val;
        const auto rhoh = vars.RHOH().Local(n).DeviceData().val;
        utility::ParallelFor(therm.extent(0), static_cast<size_t>(therm_f.Local(n).Mesh().Ne()),
                             [=](size_t p, size_t ke) { therm(p, ke) = therm(p, ke) + rhoh(p, ke) * coef; });
    }
    utility::Fence();
}

}  // namespace ScaleDG
