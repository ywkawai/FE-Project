#include "advect3dGlobal_kernel.hpp"

#include <cmath>
#include <vector>

#include "utility/omp_pragma.hpp"

namespace FElibSample {
namespace advect3dGlobal {

#ifndef _OPENACC
namespace {

//! Work arrays of one element on the host (Fortran: the local arrays Fx, Fy,
//! Fz, LiftDelFlx of cal_dyn_tend and the products passed to sparsemat_matmul).
//! One object per thread is kept between the calls (thread_local), as
//! allocating the arrays for every element would be slow.
struct ElementWork {
    std::vector<double> qu, qv, qw;   //< (Np) Gsqrt q u, Gsqrt q v and Gsqrt q w
    std::vector<double> flux;         //< (NfpTot) Fscale * the flux at the face nodes
    std::vector<double> Fx, Fy, Fz;   //< (Np) Dx (Gsqrt q u), Dy (Gsqrt q v) and Dz (Gsqrt q w)
    std::vector<double> LiftBndFlux;  //< (Np) Lift (Fscale * flux)

    void Resize(std::size_t np, std::size_t nfptot)
    {
        if (qu.size() == np && flux.size() == nfptot) return;
        for (auto* a : {&qu, &qv, &qw, &Fx, &Fy, &Fz, &LiftBndFlux}) a->assign(np, 0.0);
        flux.assign(nfptot, 0.0);
    }
};

}  // namespace
#endif

Advect3DGlobalKernel::Advect3DGlobalKernel(const FElib::mesh::LocalMesh3D& lcmesh)
    : lcmesh_(&lcmesh),
      ebnd_flux_(static_cast<std::size_t>(lcmesh.RefElem3D().NfpTot()) * static_cast<std::size_t>(lcmesh.Ne()))
{
}

void Advect3DGlobalKernel::CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
                             const FElib::data::LocalMeshField3D& q, const FElib::data::LocalMeshField3D& u,
                             const FElib::data::LocalMeshField3D& v, const FElib::data::LocalMeshField3D& w,
                             const FElib::common::SparseMat& Dx, const FElib::common::SparseMat& Dy,
                             const FElib::common::SparseMat& Dz, const FElib::common::SparseMat& Lift)
{
    using FElib::utility::ParallelFor;
    const auto m = lcmesh_->DeviceData();
    const auto qval = q.DeviceData().val;
    const auto uval = u.DeviceData().val;
    const auto vval = v.DeviceData().val;
    const auto wval = w.DeviceData().val;
    const double* const qd = qval.data();
    const double* const Gsqrt = m.Gsqrt.data();
    const double* const ud = uval.data();
    const double* const vd = vval.data();
    const double* const wd = wval.data();
    const auto dx = Dx.EllDeviceView();
    const auto dy = Dy.EllDeviceView();
    const auto dz = Dz.EllDeviceView();
    const auto lift = Lift.EllDeviceView();
    const std::size_t np = qval.extent(0);
    const std::size_t nfptot = static_cast<std::size_t>(lcmesh_->RefElem3D().NfpTot());
#ifndef _OPENACC
    // Host: element by element, as in Fortran (cal_del_flux_dyn and
    // cal_dyn_tend): the products Gsqrt q (u, v, w) and Fscale * flux of an element
    // are made once in the work arrays of the thread (ElementWork), and the
    // matrices are applied with EllView::MatVec (vectorized over the rows).
    // The results are the same as those of the device kernels.
    const std::size_t ne = m.Ne;
    FELIB_OMP(omp parallel for schedule(static))
    for (std::size_t ke = 0; ke < ne; ++ke) {
        static thread_local ElementWork wk;
        wk.Resize(np, nfptot);
        for (std::size_t p = 0; p < np; ++p) {
            wk.qu[p] = m.Gsqrt(p, ke) * qval(p, ke) * uval(p, ke);
            wk.qv[p] = m.Gsqrt(p, ke) * qval(p, ke) * vval(p, ke);
            wk.qw[p] = m.Gsqrt(p, ke) * qval(p, ke) * wval(p, ke);
        }
        for (std::size_t f = 0; f < nfptot; ++f) {
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(f, ke));
            const std::size_t iP = static_cast<std::size_t>(m.VMapP(f, ke));
            const double nx = m.normal_fn(f, ke, 0), ny = m.normal_fn(f, ke, 1), nz = m.normal_fn(f, ke, 2);
            const double velM = ud[iM] * nx + vd[iM] * ny + wd[iM] * nz;
            const double velP = ud[iP] * nx + vd[iP] * ny + wd[iP] * nz;
            const double qM = qd[iM], qP = qd[iP];
            const double alpha = 0.5 * std::abs(velP + velM);
            wk.flux[f] = m.Fscale(f, ke) * (0.5 * ((qP * velP - qM * velM) - alpha * (qP - qM)) * Gsqrt[iM]);
        }
        dx.MatVec(wk.qu.data(), wk.Fx.data());
        dy.MatVec(wk.qv.data(), wk.Fy.data());
        dz.MatVec(wk.qw.data(), wk.Fz.data());
        lift.MatVec(wk.flux.data(), wk.LiftBndFlux.data());
        for (std::size_t p = 0; p < np; ++p) {
            dqdt(p, ke) = -(m.Escale(p, ke, 0, 0) * wk.Fx[p] + m.Escale(p, ke, 1, 1) * wk.Fy[p] +
                            m.Escale(p, ke, 2, 2) * wk.Fz[p] + wk.LiftBndFlux[p]) /
                          m.Gsqrt(p, ke);
        }
    }
#else
    // Device: the flux at the face nodes, then the tendency at the nodes
    const auto flux = ebnd_flux_.DeviceView<2>(nfptot, m.Ne);

    // The flux at the element boundaries (Fortran cal_del_flux_dyn)
    ParallelFor(nfptot, m.Ne, [=](std::size_t f, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(f, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(f, ke));
        const double nx = m.normal_fn(f, ke, 0), ny = m.normal_fn(f, ke, 1), nz = m.normal_fn(f, ke, 2);
        const double velM = ud[iM] * nx + vd[iM] * ny + wd[iM] * nz;
        const double velP = ud[iP] * nx + vd[iP] * ny + wd[iP] * nz;
        const double qM = qd[iM], qP = qd[iP];
        const double alpha = 0.5 * std::abs(velP + velM);
        flux(f, ke) = 0.5 * ((qP * velP - qM * velM) - alpha * (qP - qM)) * Gsqrt[iM];
    });

    // The tendency (Fortran cal_dyn_tend)
    const auto fl = ebnd_flux_.DeviceView<2>(nfptot, m.Ne);
    ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        const double Fx = dx.RowDot(p, [=](std::size_t j) { return m.Gsqrt(j, ke) * qval(j, ke) * uval(j, ke); });
        const double Fy = dy.RowDot(p, [=](std::size_t j) { return m.Gsqrt(j, ke) * qval(j, ke) * vval(j, ke); });
        const double Fz = dz.RowDot(p, [=](std::size_t j) { return m.Gsqrt(j, ke) * qval(j, ke) * wval(j, ke); });
        const double LiftBndFlux = lift.RowDot(p, [=](std::size_t f) { return m.Fscale(f, ke) * fl(f, ke); });
        dqdt(p, ke) = -(m.Escale(p, ke, 0, 0) * Fx + m.Escale(p, ke, 1, 1) * Fy + m.Escale(p, ke, 2, 2) * Fz +
                        LiftBndFlux) /
                      m.Gsqrt(p, ke);
    });
#endif
}

}  // namespace advect3dGlobal
}  // namespace FElibSample
