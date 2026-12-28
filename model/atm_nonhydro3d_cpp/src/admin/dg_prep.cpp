/*
 * @par Description
 * See dg_prep.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/dg_prep.hpp"

#include "admin/dg_version.hpp"
#include "atmos/atmos_component.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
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
        bool output_topo = false, output = false;
        {
            ProfScope prof("MkTopo", 1);
            output_topo = MkTopo(conf, atmos.Mesh());
        }
        {
            ProfScope prof("MkInit", 1);
            output = MkInit(conf, atmos, *user);
        }
        if (output_topo) MkTopoWrite(conf, atmos.Mesh(), proc.myrank);
        if (output && restart.FlagOutput()) atmos.WriteRestart();
        TimeManagerFinal();
        return 0;
    });
    ProfReport();
    ScaleFinalize();
    return ret;
}

}  // namespace ScaleDG
