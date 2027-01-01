/*
 * @par Description
 * The tendencies by the vertical diffusion of the boundary layer turbulence (DGM).
 * Ported from FElib/src/bl_turbulence/scale_atm_phy_bl_dgm_common.F90.
 *
 * The vertical diffusion of a quantity X = rho q,
 *   dX/dt = 1/GsqrtV d/dz' ( rho K / GsqrtV d(X/rho)/dz' ),
 * without fluxes through the bottom and the top of the domain (the surface fluxes are given by another process), is
 * integrated over dt by the backward Euler method, (I + dt A) X^{n+1} = X^n, and the tendency is
 * (X^{n+1} - X^n) / dt. X: MOMX and MOMY (K = Nu), rho PT and rho times the tracers (K = Kh).
 * A: the symmetric interior penalty (SIP) method with the LGL quadrature for the volume term, the exact mass matrix,
 * and the penalty C_IP Nnode_v^2 max(rho K) at the faces between the elements.
 *
 * As in Fortran, the exact mass matrix is used also for the elements with the lumped one.
 *
 * The unknowns of the vertical columns at the horizontal nodes are independent of each other. The block tridiagonal
 * system of a column is solved by the block Thomas algorithm, with an LU factorization with partial pivoting for each
 * element layer.
 *
 * Differences from the Fortran version:
 *  - The blocks of the coupling with the adjacent layers have rank 2: the terms with the gradient of the layer (the
 *    face value of the neighbor) and with the row of the face node. They are kept as the products of vectors, so that
 *    the inverse of the diagonal block is applied to 2 vectors instead of Nnode_v columns, and 2 vectors per layer
 *    are stored. The solution is the same except for rounding errors.
 *  - use_delta_form = .true. (the increment from the explicit operator; the same solution for a linear equation) is
 *    not ported.
 *  - The arguments without effect (DRHOT, PRES_hyd) are left out.
 *  - On the host, kLanes columns are solved at once by a thread; on the device, one column by a thread.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace bl_turbulence {

using Real = double;

struct BlVDiffParams {
    Real C_IP = 1.0;  //!< the coefficient of the penalty of the SIP method
};

//! The variables of the atmosphere; the halos are not used.
struct BlVDiffInput {
    const data::MeshField3D &DDENS, &MOMX, &MOMY, &PT, &DENS_hyd;
    std::vector<const data::MeshField3D*> QTRC;  //!< the mass ratios of the tracers to be mixed
};

//! The tendencies in the interior.
struct BlVDiffTendency {
    data::MeshField3D &RHOU_t, &RHOV_t, &RHOT_t;
    std::vector<data::MeshField3D*> RHOQ_t;  //!< in the order of BlVDiffInput::QTRC
};

class AtmPhyBlDgmVDiff {
public:
    static constexpr std::size_t kLanes = 16;

    //! @param mesh mesh; must outlive the object.
    //! @throws std::invalid_argument if the polynomial order in the vertical direction is not in 1..15.
    AtmPhyBlDgmVDiff(const mesh::MeshBase3D& mesh, const BlVDiffParams& params);

    //! Fortran atm_phy_bl_dgm_common_calc_tendency (use_delta_form = .false.), for all the local meshes.
    //! @param Nu, Kh the vertical eddy viscosity and diffusivity [m2/s].
    //! @param dt the time step of the process [s].
    //! @throws std::invalid_argument if dt <= 0, the numbers of tracers differ, or a field is on another mesh.
    void CalcTendency(const BlVDiffTendency& tend, const BlVDiffInput& in, const data::MeshField3D& Nu,
                      const data::MeshField3D& Kh, Real dt);

private:
    void CheckArgs(const BlVDiffTendency& tend, const BlVDiffInput& in, const data::MeshField3D& Nu,
                   const data::MeshField3D& Kh, Real dt) const;

    const mesh::MeshBase3D* mesh_;
    BlVDiffParams params_;
    std::vector<Real> Dx1_, invM1_, weight_;  //!< of the line element: (Nv, Nv), (Nv, Nv), (Nv)
    utility::DualArray<Real> work_;           //!< device: the arrays of all the columns of a local mesh
    utility::DualArray<int> ipiv_;
};

}  // namespace bl_turbulence
}  // namespace FElib
