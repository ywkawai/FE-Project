/*
 * @par Description
 * The time steps of a model component and of its processes (C++ version of
 * TIME_manager_component and TIME_manager_process of
 * FElib/src/common/scale_time_manager.F90): at which steps of the main loop a
 * component and its processes are done, how many inner steps a process takes
 * in one of them, and when the restart data are written.
 *
 * Usage:
 *   const auto st = TimeManagerState();
 *   TimeManagerComponent tm("ATMOS", {st.dtsec, st.durationsec}, dt, dt_restart);
 *   const int dyn = tm.RegistProcess("ATMOS_DYN", dt_dyn);
 *   ...  each step: tm.CheckState();
 *                   if (tm.DoProcess(dyn)) for (int i = 0; i < tm.InnerItrNum(dyn); ++i) ...
 *                   if (tm.DoRestart()) ...
 *
 * Differences from the Fortran version:
 *  - The step and the duration of the main loop are given (TimeBase) instead
 *    of read from module variables, and the times are in seconds
 *    (CalendarUnitToSec of scale_cbind_scalelib.hpp converts the units), so
 *    that this file does not depend on Fortran.
 *  - A time that is not given (Fortran UNDEF8) is std::nullopt.
 *  - There is no list of the components in the module: the driver calls
 *    CheckState of each component before TimeManagerCheckState.
 *  - The IDs of the processes are 0-based.
 *  - Wrong settings throw std::invalid_argument (Fortran: PRC_abort). A step
 *    that is not positive, or so small that its interval rounds to 0 steps
 *    (never done, in Fortran), is also an error.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <optional>
#include <string>
#include <vector>

namespace FElib {
namespace common {

class TimeManagerComponent {
public:
    //! The main loop: the time step and the duration [s] (TIME_DTSEC, TIME_DURATIONSEC).
    struct TimeBase {
        double dtsec = 0.0;
        double durationsec = 0.0;
    };

    //! A component of a program with time integration (Fortran Init).
    //! @param dt      time step [s]; if not given, that of the main loop.
    //! @param dt_restart interval of the restart output [s]; if not given, the duration.
    //! @throws std::invalid_argument if dt or dt_restart is not a multiple of the step of the main loop.
    TimeManagerComponent(std::string name, const TimeBase& base, std::optional<double> dt = std::nullopt,
                         std::optional<double> dt_restart = std::nullopt);
    //! A component of a program without time integration (a preprocess, for
    //! which TimeManagerInit was called with setup_time_integration = false):
    //! the steps are not set, and nothing is ever done.
    explicit TimeManagerComponent(std::string name);

    //! Adds a process (Fortran Regist_process).
    //! @param dt time step [s]: a multiple of the step of the main loop, or a
    //!        fraction (inner steps); if not given, the step of the main loop.
    //! @return the ID of the process, from 0.
    //! @throws std::invalid_argument if the steps do not match those of the main loop.
    int RegistProcess(std::string name, std::optional<double> dt = std::nullopt);

    //! Proceeds to the next step of the main loop (Fortran Check_state). Call it once a step.
    void CheckState();

    //! Whether the component is done at this step: if any of its processes is
    //! or, without processes, at the interval of the component.
    bool DoStep() const noexcept { return do_step_; }
    //! Whether the restart data are written at this step.
    bool DoRestart() const noexcept { return do_restart_; }
    //! Whether a process is done at this step (Fortran Do_process).
    //! @throws std::out_of_range for a wrong ID (also below).
    bool DoProcess(int id) const { return Process(id).do_step; }
    //! Number of the steps of a process at a step at which it is done (Fortran Get_process_inner_itr_num).
    int InnerItrNum(int id) const { return Process(id).inner_itr_num; }

    const std::string& Name() const noexcept { return name_; }
    double DtSec() const noexcept { return dtsec_; }
    int DStep() const noexcept { return dstep_; }
    double DtSecRestart() const noexcept { return dtsec_restart_; }
    int DStepRestart() const noexcept { return dstep_restart_; }

    int ProcessNum() const noexcept { return static_cast<int>(process_.size()); }
    const std::string& ProcessName(int id) const { return Process(id).name; }
    double ProcessDtSec(int id) const { return Process(id).dtsec; }
    int ProcessDStep(int id) const { return Process(id).dstep; }

private:
    struct ProcessState {
        std::string name;
        double dtsec = 0.0;
        int dstep = 0;  //!< interval in steps of the main loop (0: never done)
        int inner_itr_num = 1;
        int res_step = 0;
        bool do_step = false;
    };
    const ProcessState& Process(int id) const;

    std::string name_;
    std::optional<TimeBase> base_;  //!< empty without time integration
    double dtsec_ = 0.0, dtsec_restart_ = 0.0;
    int dstep_ = 0, dstep_restart_ = 0;
    int res_step_ = 0, res_step_restart_ = 0;
    bool do_step_ = false, do_restart_ = false;
    std::vector<ProcessState> process_;
};

}  // namespace common
}  // namespace FElib
