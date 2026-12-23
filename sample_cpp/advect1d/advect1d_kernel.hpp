/*
 * @par Description
 * Tendency of the 1D advection equation dq/dt + d(qu)/dx = 0 with the
 * upwind (Lax-Friedrichs type) numerical flux (C++ version of
 * sample/advect1d/mod_advect1d_kernel.f90).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "felib/common.hpp"
#include "felib/mesh_1d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect1d {

//! dqdt(p, ke) = -( Escale * Dx (q u) + Lift (Fscale * flux) ) for the
//! interior elements, where the flux at the element boundaries is
//!   0.5 * ( (qP uP - qM uM) nx - |uP + uM|/2 (qP - qM) ).
//! Dx and Lift must be ELL matrices. Runs on the device with OpenACC
//! (enqueued on the default queue), otherwise on the host.
//! @param dqdt (Np, NeA) device field (the tendency buffer of the time integrator).
void CalTend(FElib::utility::View<double, 2, FElib::utility::DeviceSpace> dqdt,
             const FElib::data::LocalMeshField1D& q, const FElib::data::LocalMeshField1D& u,
             const FElib::common::SparseMat& Dx, const FElib::common::SparseMat& Lift,
             const FElib::mesh::LocalMesh1D& lcmesh);

}  // namespace advect1d
}  // namespace FElibSample
