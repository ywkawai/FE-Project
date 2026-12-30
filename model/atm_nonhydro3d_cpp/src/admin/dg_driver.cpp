/*
 * @par Description
 * See dg_driver.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/dg_driver.hpp"

#include <memory>
#include <optional>
#include <stdexcept>

#include "admin/dg_version.hpp"
#include "atmos/atmos_component.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "ocean/ocean_component.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib::common;
using FElib::file::FileHistoryMeshField;
using FElib::file::FileMonitorMeshField;
using FElib::file::FileRestartMeshField;

namespace {

//! Reads the initial state, and puts the history and the monitor of it (Fortran restart_read).
void RestartRead(AtmosComponent& atmos, UserBase& user)
{
    atmos.ReadRestart();
    atmos.CalcTendency(true);
    user.CalcTendency(atmos);
    atmos.History();
    atmos.Monitor();
}

void MainLoop(const FileRestartMeshField& restart, AtmosComponent& atmos, UserBase& user)
{
    auto& tm = atmos.TimeManager();
    while (true) {
        tm.CheckState();
        TimeManagerCheckState();
        if (TimeManagerState().doresume) {
            RestartRead(atmos, user);
            FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);
            FileHistoryMeshField::Write();
        }

        // advance the time
        TimeManagerAdvance();
        FileHistoryMeshField::SetNowDate();

        // the next state
        user.UpdatePre(atmos);
        if (tm.DoStep()) atmos.Update();
        user.Update(atmos);

        // the monitor and the restart data
        atmos.Monitor();
        if (restart.FlagOutput() && tm.DoRestart()) {
            atmos.WriteRestartPrep();
            atmos.WriteRestart();
            atmos.WriteRestartPost();
        }
        FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);

        // The tendencies and the history. The user part adds its tendencies to the existing ones, so that
        // it is called only in the steps in which they are reset.
        if (tm.DoStep()) {
            atmos.CalcTendency(false);
            user.CalcTendency(atmos);
        }
        atmos.History();
        FileHistoryMeshField::Write();

        if (TimeManagerState().doend) break;
    }
}

}  // namespace

int DgDriver(const std::string& conf)
{
    const ProcContext proc = ScaleSetup(kModelName, conf);
    ConstSyncFromFortran();

    const int ret = RunScaleMain("scale-dg_cpp", [&] {
        ProfScope prof_total("total", 0);
        std::optional<FileRestartMeshField> restart;
        std::unique_ptr<UserBase> user;
        std::optional<AtmosComponent> atmos;
        {
            ProfScope prof("Initialize", 0);
            CalendarSetup();
            restart.emplace(conf, proc.myrank);
            // the start time from the restart file if TIME_STARTDATE is not given
            TimeManagerInit(true, restart->Info().in_basename);
            FileMonitorMeshField::Setup(TimeManagerState().dtsec);
            user = MakeUser(conf);
            const auto water = AtmosComponent::RegisterTracers(conf);
            user->RegisterTracers();  // before the variables are made
            atmos.emplace(proc, conf, water, *restart, AtmosComponent::Mode::Integration);
            if (ReadOceanParams(conf).ACTIVATE_FLAG) {
                throw std::invalid_argument("PARAM_OCEAN: the time integration with the ocean is not supported yet");
            }
            user->SetupVars(*atmos);
            user->RegisterOutput(*atmos);
            TimeManagerReportIntervals();
        }
        {
            ProfScope prof("Main_Loop", 0);
            MainLoop(*restart, *atmos, *user);
        }
        ProfScope prof("Finalize", 1);
        user.reset();
        atmos.reset();
        FileMonitorMeshField::Finalize();
        FileHistoryMeshField::Finalize();
        TimeManagerFinal();
        return 0;
    });
    ProfReport();
    ScaleFinalize();
    return ret;
}

}  // namespace ScaleDG
