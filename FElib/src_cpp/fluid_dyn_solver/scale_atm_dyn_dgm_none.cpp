#include "scale_atm_dyn_dgm_none.hpp"

#include <cstddef>

#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

void NoDynamics::CalTend(const TendViews& dt, const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES,
                         const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd,
                         const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot, const LocalMeshField3D& DENS_tp,
                         const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                         const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                         const LocalMeshField3D& RHOH_p) const
{
    const auto val = [](const LocalMeshField3D& f) -> const Real* { return f.DeviceData().val.data(); };
    const Real *const drhot = val(DRHOT), *const dpres = val(DPRES), *const pres_hyd = val(PRES_hyd),
               *const therm_hyd = val(THERM_hyd), *const rtot = val(Rtot), *const cptot = val(CPtot),
               *const dens_tp = val(DENS_tp), *const momx_tp = val(MOMX_tp), *const momy_tp = val(MOMY_tp),
               *const momz_tp = val(MOMZ_tp), *const rhot_tp = val(RHOT_tp), *const rhoh_p = val(RHOH_p);
    Real *const dens_dt = dt.DENS_dt.data(), *const momx_dt = dt.MOMX_dt.data(), *const momy_dt = dt.MOMY_dt.data(),
         *const momz_dt = dt.MOMZ_dt.data(), *const rhot_dt = dt.RHOT_dt.data();
    const auto& lc = DRHOT.Mesh();
    const std::size_t len = static_cast<std::size_t>(lc.RefElem3D().Np()) * static_cast<std::size_t>(lc.Ne());
    utility::ParallelFor(len, [=](std::size_t i) {
        dens_dt[i] = dens_tp[i];
        momx_dt[i] = momx_tp[i];
        momy_dt[i] = momy_tp[i];
        momz_dt[i] = momz_tp[i];
        // RHOT_tp + RHOH_p / (CPtot * EXNER), EXNER = PRES / (Rtot * RHOT)
        rhot_dt[i] = rhot_tp[i] + rhoh_p[i] * rtot[i] * (therm_hyd[i] + drhot[i]) /
                                      (cptot[i] * (pres_hyd[i] + dpres[i]));
    });
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
