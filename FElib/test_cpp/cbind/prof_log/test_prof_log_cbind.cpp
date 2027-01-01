// Test of the process context, the log, the profiler and the abort of the C
// binding to the SCALE library (scale_cbind_scalelib), with a C++ main program.
//
// Usage:
//   test_prof_log_cbind normal <conf> <rap_level>
//       ScaleSetup returns the context of PRC_LOCAL_COMM_WORLD and takes the copy
//       of PROF_rap_level (must equal <rap_level>, set in <conf>); ProcContext::FromComm;
//       messages written with LogInfo/LogWarn/LogProgress; items measured with
//       ProfStart/ProfEnd/ProfScope and reported with ProfReport; RunScaleMain
//       returns the value of its body. The Makefile then checks the log file and
//       the standard output (the messages and the items of the report).
//   test_prof_log_cbind abort test.conf
//       In the body of RunScaleMain, the last rank throws while the other ranks
//       wait in MPI_Barrier: the message must be written with LOG_ERROR and all
//       the processes must be aborted (nonzero exit status, no hang).

#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>

#include "cpp_test_harness.hpp"
#include "scale_cbind_scalelib.hpp"

using namespace FElib::common;
using namespace FElib::test;

namespace {

void Sleep(double sec) { std::this_thread::sleep_for(std::chrono::duration<double>(sec)); }

void TestContext(const ProcContext& proc)
{
    int size = -1, rank = -1;
    MPI_Comm_size(proc.comm, &size);
    MPI_Comm_rank(proc.comm, &rank);
    Check(proc.comm != MPI_COMM_NULL, "ScaleSetup: comm is not MPI_COMM_NULL");
    Check(size == proc.nprocs && rank == proc.myrank, "ScaleSetup: nprocs and myrank match the communicator");
    Check(proc.ismaster == (proc.myrank == 0), "ScaleSetup: the master process is rank 0");

    int cmp = MPI_UNEQUAL;
    MPI_Comm_compare(proc.comm, MPI_COMM_WORLD, &cmp);
    Check(cmp == MPI_IDENT || cmp == MPI_CONGRUENT,
          "ScaleSetup: comm is (a copy of) MPI_COMM_WORLD (single-domain layout)");

    const auto self = ProcContext::FromComm(MPI_COMM_SELF);
    Check(self.comm == MPI_COMM_SELF && self.myrank == 0 && self.nprocs == 1 && self.ismaster,
          "FromComm(MPI_COMM_SELF): rank 0 of 1, master");
    const auto world = ProcContext::FromComm(proc.comm, proc.nprocs - 1);
    Check(world.myrank == proc.myrank && world.nprocs == proc.nprocs &&
              world.ismaster == (proc.myrank == proc.nprocs - 1),
          "FromComm(comm, nprocs-1): the master is the last rank");
    CheckThrows([] { ProcContext::FromComm(MPI_COMM_NULL); }, "FromComm(MPI_COMM_NULL)");
    CheckThrows([&] { ProcContext::FromComm(proc.comm, proc.nprocs); }, "FromComm: master_rank out of range");
}

void WriteLogAndProfile(const ProcContext& proc)
{
    LogInfo("test_prof_log", "hello from C++ on rank " + std::to_string(proc.myrank));
    LogInfo("test_prof_log", "");  // empty message
    LogWarn("test_prof_log", "a warning from C++");
    LogProgress("progress from C++");

    ProfStart("cbind_outer", 1);
    ProfStart("cbind_sleep", 2);
    Sleep(0.2);
    ProfEnd("cbind_sleep", 2);
    for (int i = 0; i < 3; ++i) {
        ProfScope s("cbind_scope", 2);
        Sleep(0.05);
    }
    {
        ProfScope s("cbind_level3", 3);  // reported only with PROF_rap_level >= 3 (test_level3.conf)
        Sleep(0.01);
    }
    // a name longer than H_SHORT (32) characters is truncated, as for the Fortran callers
    ProfStart("cbind_long_name_truncated_to_32_characters", 2);
    ProfEnd("cbind_long_name_truncated_to_32_characters", 2);
    ProfEnd("cbind_outer", 1);
    Check(true, "log and profiler calls returned");
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc < 3 || (std::string(argv[1]) != "normal" && std::string(argv[1]) != "abort") ||
        (std::string(argv[1]) == "normal" && argc < 4)) {
        std::cerr << "usage: " << argv[0] << " normal <conf> <rap_level> | abort <conf>\n";
        return 2;
    }
    const std::string mode = argv[1];
    const ProcContext proc = ScaleSetup("test_prof_log_cbind", argv[2]);

    if (mode == "abort") {
        RunScaleMain("test_prof_log", [&]() -> int {
            if (proc.myrank == proc.nprocs - 1) throw std::runtime_error("intended failure for the test");
            MPI_Barrier(proc.comm);  // the other ranks would wait here forever without the abort
            return 0;
        });
        std::cerr << "RunScaleMain returned after an exception\n";
        ScaleFinalize();
        return 0;  // the Makefile treats exit status 0 as a failure
    }

    const int ret = RunTestMain("test_prof_log_cbind (normal)", [&] {
        const int want_level = std::stoi(argv[3]);
        Check(ProfRapLevel() == want_level, "ScaleSetup takes PROF_rap_level = " + std::to_string(want_level));
        Check(ProfSyncFromFortran() == want_level, "ProfSyncFromFortran returns the same level");
        TestContext(proc);
        WriteLogAndProfile(proc);
        Check(RunScaleMain("test_prof_log", [] { return 7; }) == 7, "RunScaleMain returns the value of its body");
        Check(RunScaleMain("test_prof_log", [] {}) == 0, "RunScaleMain returns 0 for a void body");
    });

    ProfReport();
    ScaleFinalize();
    return ret;
}
