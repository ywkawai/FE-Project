/*
 * @par Description
 * Tendency of the 3D advection equation dq/dt + d(qu)/dx + d(qv)/dy + d(qw)/dz = 0
 * with the upwind (Lax-Friedrichs type) numerical flux (C++ version of
 * sample/advect3d/mod_advect3d_kernel.f90).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect3d {

//! dqdt = -( Escale_11 Dx (q u) + Escale_22 Dy (q v) + Escale_33 Dz (q w) + Lift (Fscale * flux) )
//! for the interior elements, where the flux at the element boundaries is
//!   0.5 * ( (qP VelP - qM VelM) - |VelP + VelM|/2 (qP - qM) ),  Vel = u nx + v ny + w nz.
//! Dx, Dy, Dz and Lift must be ELL matrices. The kernels run on the device with
//! OpenACC (enqueued on the default queue), otherwise on the host.
class Advect3DKernel {
public:
    //! @param lcmesh the local mesh; must outlive this object.
    explicit Advect3DKernel(const FElib::mesh::LocalMesh3D& lcmesh);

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

}  // namespace advect3d
}  // namespace FElibSample
