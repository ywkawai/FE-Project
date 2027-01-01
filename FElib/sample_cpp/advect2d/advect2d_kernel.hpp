/*
 * @par Description
 * Tendency of the 2D advection equation dq/dt + d(qu)/dx + d(qv)/dy = 0 with
 * the upwind (Lax-Friedrichs type) numerical flux (C++ version of
 * sample/advect2d/mod_advect2d_kernel.f90).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "felib/common.hpp"
#include "felib/mesh_2d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect2d {

//! dqdt = -( Escale_11 Dx (q u) + Escale_22 Dy (q v) + Lift (Fscale * flux) )
//! for the interior elements, where the flux at the element boundaries is
//!   0.5 * ( (qP VelP - qM VelM) - |VelP + VelM|/2 (qP - qM) ),  Vel = u nx + v ny.
//! Dx, Dy and Lift must be ELL matrices. The kernels run on the device with
//! OpenACC (enqueued on the default queue), otherwise on the host.
class Advect2DKernel {
public:
    //! @param lcmesh the local mesh; must outlive this object.
    explicit Advect2DKernel(const FElib::mesh::LocalMesh2D& lcmesh);

    //! @param dqdt (Np, NeA) device field (the tendency buffer of the time integrator).
    void CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
                 const FElib::data::LocalMeshField2D& q, const FElib::data::LocalMeshField2D& u,
                 const FElib::data::LocalMeshField2D& v, const FElib::common::SparseMat& Dx,
                 const FElib::common::SparseMat& Dy, const FElib::common::SparseMat& Lift);

private:
    const FElib::mesh::LocalMesh2D* lcmesh_;
    FElib::utility::DualArray<double> ebnd_flux_;  //< (NfpTot, Ne)
};

}  // namespace advect2d
}  // namespace FElibSample
