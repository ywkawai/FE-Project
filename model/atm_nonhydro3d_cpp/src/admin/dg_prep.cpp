/*
 * @par Description
 * See dg_prep.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/dg_prep.hpp"

#include <optional>

#include "admin/dg_version.hpp"
#include "atmos/atmos_component.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "ocean/ocean_component.hpp"
#include "preprocess/mkinit.hpp"
#include "preprocess/mktopo.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib::common;

int DgPrep(const std::string& conf)
{
    const ProcContext proc = ScaleSetup(kModelName, conf);
    ConstSyncFromFortran();

    const int ret = RunScaleMain("scale-dg_cpp_init", [&] {
        ProfScope prof_total("total", 0);
        CalendarSetup();
        TimeManagerInit(false);
        FElib::file::FileRestartMeshField restart(conf, proc.myrank);
        const auto user = MakeUser(conf);
        const auto water = AtmosComponent::RegisterTracers(conf);
        user->RegisterTracers();  // before the variables are made
        AtmosComponent atmos(proc, conf, water, restart, AtmosComponent::Mode::Preprocess);
        std::optional<OceanComponent> ocean;
        const OceanParams ocean_params = ReadOceanParams(conf);
        if (ocean_params.ACTIVATE_FLAG) {
            ocean.emplace(proc, conf, ocean_params, water.hydro, restart, OceanComponent::Mode::Preprocess);
        }
        bool output_topo = false, output = false;
        {
            ProfScope prof("MkTopo", 1);
            output_topo = MkTopo(conf, atmos.Mesh());
        }
        {
            ProfScope prof("MkInit", 1);
            output = MkInit(conf, atmos, ocean ? &*ocean : nullptr, *user);
        }
        if (output_topo) MkTopoWrite(conf, atmos.Mesh(), proc.myrank);
        if (output && restart.FlagOutput()) {
            // PRES from the initial data, because it is checked with the temperature before the output
            atmos.Vars().CalcSpecificHeat();
            atmos.Vars().CalcThermHyd();
            atmos.Vars().CalcPressure();
            atmos.WriteRestartPrep();
            if (ocean) ocean->WriteRestartPrep();
            atmos.WriteRestart();
            if (ocean) ocean->WriteRestart();
            atmos.WriteRestartPost();
            if (ocean) ocean->WriteRestartPost();
        }
        TimeManagerFinal();
        return 0;
    });
    ProfReport();
    ScaleFinalize();
    return ret;
}

}  // namespace ScaleDG
