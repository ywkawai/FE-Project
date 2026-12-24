/*
 * @par Description
 * Unit test of TimeManagerComponent (the time steps of a component and its
 * processes). The comparison with Fortran is in test_cpp/compare/model_framework.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <string>

#include "cpp_test_harness.hpp"
#include "scale_time_manager.hpp"

using namespace FElib::test;
using FElib::common::TimeManagerComponent;

namespace {

//! The steps (from 1) at which cond holds after CheckState, e.g. "2 4 ".
template <typename F>
std::string Steps(TimeManagerComponent& tm, int nstep, F&& cond)
{
    std::string s;
    for (int i = 1; i <= nstep; ++i) {
        tm.CheckState();
        if (cond()) s += std::to_string(i) + " ";
    }
    return s;
}

void TestComponent()
{
    std::cout << "TestComponent\n";
    TimeManagerComponent a("A", {2.0, 12.0});
    Check(a.Name() == "A" && a.DtSec() == 2.0 && a.DStep() == 1 && a.DtSecRestart() == 12.0 && a.DStepRestart() == 6,
          "defaults: the step and the duration of the main loop");
    Check(!a.DoStep() && !a.DoRestart(), "nothing is done before CheckState");
    Check(Steps(a, 12, [&] { return a.DoRestart(); }) == "6 12 ", "restart at the end of the duration");

    TimeManagerComponent b("B", {2.0, 12.0}, 6.0, 4.0);
    Check(Steps(b, 7, [&] { return b.DoStep(); }) == "3 6 ", "a component without processes: every 3 steps");
    TimeManagerComponent c("C", {2.0, 12.0}, 6.0, 4.0);
    Check(Steps(c, 7, [&] { return c.DoRestart(); }) == "2 4 6 ", "restart every 2 steps");
}

void TestProcess()
{
    std::cout << "TestProcess\n";
    // as the inertia gravity wave: 4 s of the main loop, 0.25 s of the dynamical core
    TimeManagerComponent a("ATMOS", {4.0, 700.0});
    const int dyn = a.RegistProcess("ATMOS_DYN", 0.25);
    Check(dyn == 0 && a.ProcessNum() == 1 && a.ProcessName(0) == "ATMOS_DYN" && a.ProcessDtSec(0) == 0.25,
          "RegistProcess");
    Check(a.InnerItrNum(dyn) == 16 && a.ProcessDStep(dyn) == 1, "16 inner steps");
    a.CheckState();
    Check(a.DoProcess(dyn) && a.DoStep(), "done every step");

    // processes of different steps; the component is done if any of them is
    const auto make = [] {
        TimeManagerComponent t("T", {1.0, 6.0});
        t.RegistProcess("P2", 2.0);
        t.RegistProcess("P3", 3.0);
        return t;
    };
    auto t1 = make(), t2 = make(), t3 = make();
    Check(Steps(t1, 6, [&] { return t1.DoProcess(0); }) == "2 4 6 ", "process every 2 steps");
    Check(Steps(t2, 6, [&] { return t2.DoProcess(1); }) == "3 6 ", "process every 3 steps");
    Check(Steps(t3, 6, [&] { return t3.DoStep(); }) == "2 3 4 6 ", "component: any of the processes");

    // two inner steps of 1.5 s in 3 steps of 1 s is not used: 1/1.5 rounds to 1
    CheckThrows([] { TimeManagerComponent("T", {1.0, 6.0}).RegistProcess("P", 1.5); }, "1.5 s for 1 s");
    TimeManagerComponent d("D", {1.0, 6.0});
    Check(d.InnerItrNum(d.RegistProcess("P")) == 1 && d.ProcessDtSec(0) == 1.0, "default: the step of the main loop");
    TimeManagerComponent e("E", {0.3, 3.0});
    Check(e.InnerItrNum(e.RegistProcess("P", 0.1)) == 3 && e.ProcessDStep(0) == 1, "0.3 / 0.1 with round-off");
}

void TestErrors()
{
    std::cout << "TestErrors\n";
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}, 6.0); }, "dt is not a multiple");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}, std::nullopt, 350.0); }, "dt_restart is not a multiple");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 702.0}); }, "the duration (default of dt_restart) is not a multiple");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}).RegistProcess("P", 0.3); }, "no whole number of inner steps");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}).RegistProcess("P", 6.0); }, "process: not a multiple");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}, 0.0); }, "dt = 0");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}, -4.0); }, "dt < 0");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}, 1.0e-8); }, "dt rounds to 0 steps");
    CheckThrows([] { TimeManagerComponent("A", {0.0, 700.0}); }, "no step of the main loop");
    CheckThrows([] { TimeManagerComponent("A", {4.0, 700.0}).RegistProcess("P", 1.0e-10); }, "too many inner steps");
    TimeManagerComponent a("A", {4.0, 700.0});
    CheckThrows([&] { (void)a.DoProcess(0); }, "no such process");
    CheckThrows([&] { (void)a.InnerItrNum(-1); }, "negative ID");
}

void TestWithoutTimeIntegration()
{
    std::cout << "TestWithoutTimeIntegration\n";
    TimeManagerComponent a("ATMOS");
    const int id = a.RegistProcess("ATMOS_DYN", 0.3);
    a.CheckState();
    Check(id == 0 && !a.DoProcess(id) && !a.DoStep() && !a.DoRestart(), "a preprocess: nothing is done");
}

}  // namespace

int main()
{
    return RunTestMain("test_time_manager_cpp", [] {
        TestComponent();
        TestProcess();
        TestErrors();
        TestWithoutTimeIntegration();
    });
}
