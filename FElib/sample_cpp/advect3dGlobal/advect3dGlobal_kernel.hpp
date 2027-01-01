/*
 * @par Description
 * Tendency of the 3D advection equation on the cubed sphere
 *   dq/dt + [ d(Gsqrt q U)/dalpha + d(Gsqrt q V)/dbeta + d(Gsqrt q W)/dz ] / Gsqrt = 0
 * with the upwind (Lax-Friedrichs type) numerical flux (C++ version of cal_dyn_tend of
 * sample/advect3dGlobal/test_advect3dGlobal.f90). (U, V) are the contravariant components
 * of the horizontal velocity [rad/s].
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect3dGlobal {

//! dqdt = -( Escale_11 Dx (Gsqrt q u) + Escale_22 Dy (Gsqrt q v) + Escale_33 Dz (Gsqrt q w)
//!            + Lift (Fscale * flux) ) / Gsqrt
//! for the interior elements, where the flux at the element boundaries is
//!   0.5 * ( (qP VelP - qM VelM) - |VelP + VelM|/2 (qP - qM) ) * GsqrtM,  Vel = u nx + v ny + w nz.
//! Dx, Dy, Dz and Lift must be ELL matrices. The kernels run on the device with
//! OpenACC (enqueued on the default queue), otherwise on the host.
class Advect3DGlobalKernel {
public:
    //! @param lcmesh the local mesh; must outlive this object.
    explicit Advect3DGlobalKernel(const FElib::mesh::LocalMesh3D& lcmesh);

    //! @param dqdt (Np, NeA) device field (the tendency buffer of the time integrator).
    void CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
                 const FElib::data::LocalMeshField3D& q, const FElib::data::LocalMeshField3D& u,
                 const FElib::data::LocalMeshField3D& v, const FElib::data::LocalMeshField3D& w,
                 const FElib::common::SparseMat& Dx, const FElib::common::SparseMat& Dy,
                 const FElib::common::SparseMat& Dz, const FElib::common::SparseMat& Lift);

private:
    const FElib::mesh::LocalMesh3D* lcmesh_;
    FElib::utility::DualArray<double> ebnd_flux_;  //< (NfpTot, Ne)
};

}  // namespace advect3dGlobal
}  // namespace FElibSample
