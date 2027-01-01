#include "scale_atm_dyn_dgm_none.hpp"

#include <cstddef>

#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using std::size_t;

void NoDynamics::AssignPhyTend(const TendViews& dt, const TendInput& input)
{
    const TendInputViews in = GetTendInputViews(input);
    const mesh::LocalMesh3D& mesh = input.prg.DDENS.Mesh();
    utility::ParallelFor(mesh.RefElem3D().Np(), mesh.Ne(), [=](size_t p, size_t ke) {
        dt.DENS_dt(p, ke) = in.DENS_tp(p, ke);
        dt.MOMX_dt(p, ke) = in.MOMX_tp(p, ke);
        dt.MOMY_dt(p, ke) = in.MOMY_tp(p, ke);
        dt.MOMZ_dt(p, ke) = in.MOMZ_tp(p, ke);
        // RHOT_tp + RHOH_p / (CPtot * EXNER), where EXNER = PRES / (Rtot * RHOT)
        const Real RHOT = in.THERM_hyd(p, ke) + in.DRHOT(p, ke);
        const Real PRES = in.PRES_hyd(p, ke) + in.DPRES(p, ke);
        dt.RHOT_dt(p, ke) =
            in.RHOT_tp(p, ke) + in.RHOH_p(p, ke) * in.Rtot(p, ke) * RHOT / (in.CPtot(p, ke) * PRES);
    });
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
