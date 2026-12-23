#include "advect2d_kernel.hpp"

#include <cmath>
#include <vector>

#include "utility/omp_pragma.hpp"

namespace FElibSample {
namespace advect2d {

#ifndef _OPENACC
namespace {

//! Work arrays of one element on the host (Fortran: the local arrays Fx, Fy,
//! LiftBndFlux of cal_dqdt and the products passed to sparsemat_matmul).
//! One object per thread is kept between the calls (thread_local), as
//! allocating the arrays for every element would be slow.
struct ElementWork {
    std::vector<double> qu, qv;       //< (Np) q u and q v
    std::vector<double> flux;         //< (NfpTot) Fscale * the flux at the face nodes
    std::vector<double> Fx, Fy;       //< (Np) Dx (q u) and Dy (q v)
    std::vector<double> LiftBndFlux;  //< (Np) Lift (Fscale * flux)

    void Resize(std::size_t np, std::size_t nfptot)
    {
        if (qu.size() == np && flux.size() == nfptot) return;
        for (auto* a : {&qu, &qv, &Fx, &Fy, &LiftBndFlux}) a->assign(np, 0.0);
        flux.assign(nfptot, 0.0);
    }
};

}  // namespace
#endif

Advect2DKernel::Advect2DKernel(const FElib::mesh::LocalMesh2D& lcmesh)
    : lcmesh_(&lcmesh),
      ebnd_flux_(static_cast<std::size_t>(lcmesh.RefElem2D().NfpTot()) * static_cast<std::size_t>(lcmesh.Ne()))
{
}

void Advect2DKernel::CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
                             const FElib::data::LocalMeshField2D& q, const FElib::data::LocalMeshField2D& u,
                             const FElib::data::LocalMeshField2D& v, const FElib::common::SparseMat& Dx,
                             const FElib::common::SparseMat& Dy, const FElib::common::SparseMat& Lift)
{
    using FElib::utility::ParallelFor;
    const auto m = lcmesh_->DeviceData();
    const auto qval = q.DeviceData().val;
    const auto uval = u.DeviceData().val;
    const auto vval = v.DeviceData().val;
    const double* const qd = qval.data();
    const double* const ud = uval.data();
    const double* const vd = vval.data();
    const auto dx = Dx.EllDeviceView();
    const auto dy = Dy.EllDeviceView();
    const auto lift = Lift.EllDeviceView();
    const std::size_t np = qval.extent(0);
    const std::size_t nfptot = static_cast<std::size_t>(lcmesh_->RefElem2D().NfpTot());
#ifndef _OPENACC
    // Host: element by element, as the CPU version of Fortran (cal_elembnd_flux
    // and cal_dqdt): the products q u, q v and Fscale * flux of an element are
    // made once in the work arrays of the thread (ElementWork), and the
    // matrices are applied with EllView::MatVec (vectorized over the rows).
    // The results are the same as those of the device kernels.
    const std::size_t ne = m.Ne;
    FELIB_OMP(omp parallel for schedule(static))
    for (std::size_t ke = 0; ke < ne; ++ke) {
        static thread_local ElementWork w;
        w.Resize(np, nfptot);
        for (std::size_t p = 0; p < np; ++p) {
            w.qu[p] = qval(p, ke) * uval(p, ke);
            w.qv[p] = qval(p, ke) * vval(p, ke);
        }
        for (std::size_t f = 0; f < nfptot; ++f) {
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(f, ke));
            const std::size_t iP = static_cast<std::size_t>(m.VMapP(f, ke));
            const double nx = m.normal_fn(f, ke, 0), ny = m.normal_fn(f, ke, 1);
            const double velM = ud[iM] * nx + vd[iM] * ny;
            const double velP = ud[iP] * nx + vd[iP] * ny;
            const double qM = qd[iM], qP = qd[iP];
            const double alpha = 0.5 * std::abs(velP + velM);
            w.flux[f] = m.Fscale(f, ke) * (0.5 * ((qP * velP - qM * velM) - alpha * (qP - qM)));
        }
        dx.MatVec(w.qu.data(), w.Fx.data());
        dy.MatVec(w.qv.data(), w.Fy.data());
        lift.MatVec(w.flux.data(), w.LiftBndFlux.data());
        for (std::size_t p = 0; p < np; ++p) {
            dqdt(p, ke) = -(m.Escale(p, ke, 0, 0) * w.Fx[p] + m.Escale(p, ke, 1, 1) * w.Fy[p] + w.LiftBndFlux[p]);
        }
    }
#else
    // Device: the flux at the face nodes, then the tendency at the nodes
    const auto flux = ebnd_flux_.DeviceView<2>(nfptot, m.Ne);

    // The flux at the element boundaries (Fortran cal_elembnd_flux)
    ParallelFor(nfptot, m.Ne, [=](std::size_t f, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(f, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(f, ke));
        const double nx = m.normal_fn(f, ke, 0), ny = m.normal_fn(f, ke, 1);
        const double velM = ud[iM] * nx + vd[iM] * ny;
        const double velP = ud[iP] * nx + vd[iP] * ny;
        const double qM = qd[iM], qP = qd[iP];
        const double alpha = 0.5 * std::abs(velP + velM);
        flux(f, ke) = 0.5 * ((qP * velP - qM * velM) - alpha * (qP - qM));
    });

    // The tendency (Fortran cal_dqdt)
    const auto fl = ebnd_flux_.DeviceView<2>(nfptot, m.Ne);
    ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        const double Fx = dx.RowDot(p, [=](std::size_t j) { return qval(j, ke) * uval(j, ke); });
        const double Fy = dy.RowDot(p, [=](std::size_t j) { return qval(j, ke) * vval(j, ke); });
        const double LiftBndFlux = lift.RowDot(p, [=](std::size_t f) { return m.Fscale(f, ke) * fl(f, ke); });
        dqdt(p, ke) = -(m.Escale(p, ke, 0, 0) * Fx + m.Escale(p, ke, 1, 1) * Fy + LiftBndFlux);
    });
#endif
}

}  // namespace advect2d
}  // namespace FElibSample
