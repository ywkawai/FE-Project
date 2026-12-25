/*
 * @par Description
 * Tendency of the 2D advection equation on the cubed sphere
 *   dq/dt + [ d(Gsqrt q U)/dalpha + d(Gsqrt q V)/dbeta ] / Gsqrt = 0
 * with the upwind (Lax-Friedrichs type) numerical flux (C++ version of cal_dyn_tend of
 * sample/advect2dGlobal/test_advect2dGlobal.f90). (U, V) are the contravariant components
 * of the velocity [rad/s].
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "felib/common.hpp"
#include "felib/mesh_2d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect2dGlobal {

//! dqdt = -( Escale_11 Dx (Gsqrt q u) + Escale_22 Dy (Gsqrt q v) + Lift (Fscale * flux) ) / Gsqrt
//! for the interior elements, where the flux at the element boundaries is
//!   0.5 * ( (qP VelP - qM VelM) - |VelP + VelM|/2 (qP - qM) ) * GsqrtM,  Vel = u nx + v ny.
//! Dx, Dy and Lift must be ELL matrices. The kernels run on the device with
//! OpenACC (enqueued on the default queue), otherwise on the host.
class Advect2DGlobalKernel {
public:
    //! @param lcmesh the local mesh; must outlive this object.
    explicit Advect2DGlobalKernel(const FElib::mesh::LocalMesh2D& lcmesh);

    //! @param dqdt (Np, NeA) device field (the tendency buffer of the time integrator).
    void CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
                 const FElib::data::LocalMeshField2D& q, const FElib::data::LocalMeshField2D& u,
                 const FElib::data::LocalMeshField2D& v, const FElib::common::SparseMat& Dx,
                 const FElib::common::SparseMat& Dy, const FElib::common::SparseMat& Lift);

private:
    const FElib::mesh::LocalMesh2D* lcmesh_;
    FElib::utility::DualArray<double> ebnd_flux_;  //< (NfpTot, Ne)
};

}  // namespace advect2dGlobal
}  // namespace FElibSample
