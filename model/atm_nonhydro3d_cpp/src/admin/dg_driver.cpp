/*
 * @par Description
 * See dg_driver.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/dg_driver.hpp"

#include <memory>
#include <optional>

#include "admin/dg_version.hpp"
#include "atmos/atmos_component.hpp"
#include "coupler/coupler.hpp"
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

//! The components of the model. The atmosphere is always active; the others are null without the ocean.
struct Components {
    AtmosComponent& atmos;
    OceanComponent* ocean;
    Coupler* coupler;
};

//! Calculates the tendencies of the components at the steps at which they are done. With the ocean, the atmosphere
//! gets the surface twice: that of the last step for the radiation, and the present one for its surface fluxes.
void CalcTendencies(const Components& m, UserBase& user, bool force)
{
    const bool do_atmos = force || m.atmos.TimeManager().DoStep();
    if (do_atmos) {
        if (m.ocean) m.atmos.GetSurface(*m.coupler);
        m.atmos.CalcTendency(force);
        if (m.ocean) m.atmos.PutState(*m.coupler, true);
    }
    if (m.ocean && (force || m.ocean->TimeManager().DoStep())) {
        m.coupler->GetAtm(m.ocean->Vars());
        m.ocean->CalcTendency();
        m.coupler->PutOcean(m.ocean->Vars(), true);
    }
    if (do_atmos) {
        if (m.ocean) {
            m.atmos.GetSurface(*m.coupler);
            m.atmos.CalcTendencyFromSfcFlux(force);
        }
        // The user part adds its tendencies to the existing ones, so that it is called only in the steps in which
        // they are reset.
        user.CalcTendency(m.atmos);
    }
}

void History(const Components& m)
{
    m.atmos.History();
    if (m.ocean) m.ocean->History();
}

void Monitor(const Components& m)
{
    m.atmos.Monitor();
    if (m.ocean) m.ocean->Monitor();
}

//! Reads the initial state, and puts the history and the monitor of it (Fortran restart_read).
void RestartRead(const Components& m, UserBase& user)
{
    m.atmos.ReadRestart();
    if (m.ocean) {
        m.ocean->ReadRestart();
        m.atmos.PutState(*m.coupler, false);
        m.coupler->PutOcean(m.ocean->Vars(), false);
    }
    CalcTendencies(m, user, true);
    History(m);
    Monitor(m);
}

//! The components can have different intervals of the restart output.
void RestartWrite(const Components& m)
{
    const bool do_atmos = m.atmos.TimeManager().DoRestart();
    const bool do_ocean = m.ocean && m.ocean->TimeManager().DoRestart();
    if (do_atmos) m.atmos.WriteRestartPrep();
    if (do_ocean) m.ocean->WriteRestartPrep();
    if (do_atmos) m.atmos.WriteRestart();
    if (do_ocean) m.ocean->WriteRestart();
    if (do_atmos) m.atmos.WriteRestartPost();
    if (do_ocean) m.ocean->WriteRestartPost();
}

void MainLoop(const FileRestartMeshField& restart, const Components& m, UserBase& user)
{
    while (true) {
        m.atmos.TimeManager().CheckState();
        if (m.ocean) m.ocean->TimeManager().CheckState();
        TimeManagerCheckState();
        if (TimeManagerState().doresume) {
            RestartRead(m, user);
            FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);
            FileHistoryMeshField::Write();
        }

        // advance the time
        TimeManagerAdvance();
        FileHistoryMeshField::SetNowDate();

        // the next state
        user.UpdatePre(m.atmos);
        if (m.ocean && m.ocean->TimeManager().DoStep()) m.ocean->Update();
        if (m.atmos.TimeManager().DoStep()) m.atmos.Update();
        user.Update(m.atmos);

        // the monitor and the restart data
        Monitor(m);
        if (restart.FlagOutput()) RestartWrite(m);
        FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);

        // the tendencies and the history
        CalcTendencies(m, user, false);
        History(m);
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
        std::optional<OceanComponent> ocean;  // empty without PARAM_OCEAN, as coupler
        std::optional<Coupler> coupler;
        {
            ProfScope prof("Initialize", 0);
            CalendarSetup();
            restart.emplace(conf, proc.myrank);
            // the start time from the restart file if TIME_STARTDATE is not given
            TimeManagerInit(true, restart->Info().in_basename, restart->Info().in_aggregate);
            FileMonitorMeshField::Setup(TimeManagerState().dtsec);
            user = MakeUser(conf);
            const auto water = AtmosComponent::RegisterTracers(conf);
            user->RegisterTracers();  // before the variables are made
            atmos.emplace(proc, conf, water, *restart, AtmosComponent::Mode::Integration);
            if (const OceanParams prm = ReadOceanParams(conf); prm.ACTIVATE_FLAG) {
                atmos->SetCoupled();
                ocean.emplace(proc, conf, prm, water.hydro, *restart, OceanComponent::Mode::Integration);
                coupler.emplace(atmos->Mesh().Mesh(), ocean->Mesh().Mesh());
            }
            user->SetupVars(*atmos);
            user->RegisterOutput(*atmos);
            TimeManagerReportIntervals();
        }
        {
            ProfScope prof("Main_Loop", 0);
            const Components m{*atmos, ocean ? &*ocean : nullptr, coupler ? &*coupler : nullptr};
            MainLoop(*restart, m, *user);
        }
        ProfScope prof("Finalize", 1);
        user.reset();
        coupler.reset();
        ocean.reset();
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
