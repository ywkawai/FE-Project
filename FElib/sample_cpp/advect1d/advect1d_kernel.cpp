#include "advect1d_kernel.hpp"

#include <cmath>

namespace FElibSample {
namespace advect1d {

void CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
             const FElib::data::LocalMeshField1D& q, const FElib::data::LocalMeshField1D& u,
             const FElib::common::SparseMat& Dx, const FElib::common::SparseMat& Lift,
             const FElib::mesh::LocalMesh1D& lcmesh)
{
    const auto m = lcmesh.DeviceData();
    const auto qv = q.DeviceData().val;
    const auto uv = u.DeviceData().val;
    const auto dx = Dx.EllDeviceView();
    const auto lift = Lift.EllDeviceView();
    const double* const qd = qv.data();
    const double* const ud = uv.data();
    const std::size_t np = qv.extent(0);

    // One thread per node: the fluxes at the two ends of the element are
    // computed by every node of the element (cheap in 1D), in the same order
    // as the Fortran version (cal_elembnd_flux and cal_dqdt), so that the
    // results on the host are the same bit for bit. The fluxes are computed
    // into a local array first: with a nested lambda capturing by reference
    // (called from the lambda of Lift.RowDot), nvc++ (OpenACC) computed wrong
    // fluxes when q jumps at the faces.
    FElib::utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        double flux[2];
        for (std::size_t f = 0; f < 2; ++f) {
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(f, ke));
            const std::size_t iP = static_cast<std::size_t>(m.VMapP(f, ke));
            const double uM = ud[iM], uP = ud[iP];
            const double qM = qd[iM], qP = qd[iP];
            const double alpha = 0.5 * std::abs(uP + uM);
            flux[f] = 0.5 * ((qP * uP - qM * uM) * m.normal_fn(f, ke, 0) - alpha * (qP - qM));
        }
        const double Fx = dx.RowDot(p, [&](std::size_t j) { return qv(j, ke) * uv(j, ke); });
        const double LiftBndFlux = lift.RowDot(p, [&](std::size_t f) { return m.Fscale(f, ke) * flux[f]; });
        dqdt(p, ke) = -(m.Escale(p, ke, 0, 0) * Fx + LiftBndFlux);
    });
}

}  // namespace advect1d
}  // namespace FElibSample
