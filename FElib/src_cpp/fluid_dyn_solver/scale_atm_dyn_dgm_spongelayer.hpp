/*
 * @par Description
 * Sponge layer near the top of the domain for the atmospheric dynamical cores (DGM):
 * the Rayleigh damping of the momentum. Ported from
 * FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_spongelayer.F90 (AtmDynSpongeLayer).
 *
 * The tendency of MOMZ (and of MOMX and MOMY, if hveldamp) is -c MOMZ, where
 *   c(z) = 1/(2 tau) (1 - cos(pi (z - height) / (zTop - height)))   for z > height,
 * i.e. c = 0 at the height and 1/tau at the top of the domain. As in Fortran, z is that of
 * the computational mesh (pos_en), not the altitude over a topography.
 *
 * Differences from the Fortran version:
 *  - The parameters are given instead of read from the namelist.
 *  - c does not depend on the time, so it is calculated once in the constructor (Fortran: at
 *    every call), and the elements below the layer are skipped.
 *  - c = 0 at z <= height in any case (in Fortran, 0/0 at the top if height = zTop).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "data/scale_localmeshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace fluid_dyn_solver {

//! Fortran namelist PARAM_ATMOS_DYN_SPONGELAYER (the same defaults).
struct SpongeLayerParams {
    double wdamp_tau = -1.0;     //< SL_WDAMP_TAU: the shortest damping time [s]; < 0: 10 dt
    double wdamp_height = -1.0;  //< SL_WDAMP_HEIGHT: the height of the bottom of the layer [m]
    int wdamp_layer = -1;        //< SL_WDAMP_LAYER: if > 0, the height is the bottom of this layer of elements (from 1)
    bool hveldamp = false;       //< SL_HORIVELDAMP_FLAG: whether MOMX and MOMY are damped
};

class AtmDynSpongeLayer {
public:
    using Real = double;

    //! @param mesh mesh (regional or global); must outlive the object.
    //! @param dt time step of the dynamical core [s].
    //! @throws std::invalid_argument if wdamp_layer is larger than the number of the layers, or 0 <= wdamp_tau < dt.
    AtmDynSpongeLayer(const mesh::MeshBase3D& mesh, const SpongeLayerParams& params, Real dt);

    //! Adds the damping to the tendencies of local mesh n (Fortran AddTend) in the interior
    //! elements. The kernels are on queue kQueueDefault; AddTend does not wait for them.
    //! @param MOMX_dt, MOMY_dt, MOMZ_dt (Np, >= Ne) device views; MOMX_dt and MOMY_dt are not used without hveldamp.
    //! @throws std::invalid_argument if a field is not on local mesh n, or for the shape of a view.
    void AddTend(int n, utility::DeviceView<Real, 2> MOMX_dt, utility::DeviceView<Real, 2> MOMY_dt,
                 utility::DeviceView<Real, 2> MOMZ_dt, const data::LocalMeshField3D& MOMX,
                 const data::LocalMeshField3D& MOMY, const data::LocalMeshField3D& MOMZ) const;

    Real Tau() const noexcept { return tau_; }
    Real Height() const noexcept { return height_; }
    //! The first element of the layer in local mesh n (Ne if there is none).
    std::size_t FirstElem(int n) const { return coef_.at(static_cast<std::size_t>(n)).ke0; }
    //! c [s-1] of the elements ke >= FirstElem(n): (Np, Ne - FirstElem(n)).
    utility::HostView<const Real, 2> Coef(int n) const;

private:
    struct LocalCoef {
        std::size_t ke0 = 0, ne = 0;  // the first element and the number of the elements of the layer
        utility::DualArray<Real> c;
    };

    const mesh::MeshBase3D* mesh_;
    Real tau_, height_;
    bool hveldamp_;
    std::vector<LocalCoef> coef_;
};

}  // namespace fluid_dyn_solver
}  // namespace FElib
