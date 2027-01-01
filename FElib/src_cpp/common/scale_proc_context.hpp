/*
 * @par Description
 * Process context: the MPI communicator of a domain and this process's place
 * in it, given to the classes of the C++ version of FElib explicitly
 * (src_cpp/PORTING_STATUS.md §5, "MPI management").
 *
 * The library holds no global process state (the Fortran FElib uses
 * PRC_LOCAL_COMM_WORLD, PRC_myrank, ... of scale_prc). A driver obtains the
 * context from the SCALE library (common::ScaleSetup, scale_cbind_scalelib.hpp)
 * or builds it from any communicator (ProcContext::FromComm, e.g. MPI_COMM_SELF
 * in tests), and passes it (or its members) to the classes that need them.
 *
 * ProcContext does not own the communicator: it is valid as long as whoever
 * created it keeps it (for ScaleSetup, until ScaleFinalize). Classes that keep
 * a communicator duplicate it (e.g. data::MeshFieldComm*).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <stdexcept>

namespace FElib {
namespace common {

struct ProcContext {
    MPI_Comm comm = MPI_COMM_NULL;  //!< communicator of the domain (not owned)
    int myrank = 0;                 //!< rank of this process in comm
    int nprocs = 1;                 //!< number of processes in comm
    bool ismaster = false;          //!< true on the master process (rank master_rank of FromComm)

    //! Builds the context of communicator comm; the master process is rank master_rank.
    //! @throws std::invalid_argument if MPI is not initialized, comm is MPI_COMM_NULL,
    //!         or master_rank is not a rank of comm.
    static ProcContext FromComm(MPI_Comm comm, int master_rank = 0)
    {
        int initialized = 0;
        MPI_Initialized(&initialized);
        if (!initialized) throw std::invalid_argument("ProcContext::FromComm: MPI is not initialized");
        if (comm == MPI_COMM_NULL) throw std::invalid_argument("ProcContext::FromComm: comm is MPI_COMM_NULL");

        ProcContext c;
        c.comm = comm;
        MPI_Comm_rank(comm, &c.myrank);
        MPI_Comm_size(comm, &c.nprocs);
        if (master_rank < 0 || master_rank >= c.nprocs) {
            throw std::invalid_argument("ProcContext::FromComm: master_rank is out of range");
        }
        c.ismaster = (c.myrank == master_rank);
        return c;
    }
};

}  // namespace common
}  // namespace FElib
