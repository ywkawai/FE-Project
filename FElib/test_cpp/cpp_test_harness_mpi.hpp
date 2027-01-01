/*
 * @par Description
 * MPI version of RunTestMain (cpp_test_harness.hpp) for the C++ tests that use
 * MPI (the halo exchange): initializes and finalizes MPI, lets only rank 0
 * report the passed checks (every rank reports its failures), and sums the
 * failures over the ranks, so that the exit code is 1 if any rank failed.
 *
 * Usage:
 *   int main(int argc, char** argv) {
 *       return RunMPITestMain("test_foo_cpp", argc, argv, [] { TestA(); });
 *   }
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <fstream>
#include <functional>
#include <iostream>
#include <string>

#include "cpp_test_harness.hpp"

namespace FElib {
namespace test {

inline int RunMPITestMain(const std::string& name, int argc, char** argv, const std::function<void()>& body)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    std::ofstream devnull;
    std::streambuf* const cout_buf = std::cout.rdbuf();
    if (rank != 0) {
        devnull.open("/dev/null");
        std::cout.rdbuf(devnull.rdbuf());
    }
    const int ret = RunTestMain(name + " (" + std::to_string(size) + " processes)", [&] {
        body();
        int total = 0;
        MPI_Allreduce(&g_failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        g_failures = total;
    });
    std::cout.rdbuf(cout_buf);
    MPI_Finalize();
    return ret;
}

}  // namespace test
}  // namespace FElib
