/*
 * @par Description
 * The vertical eddy viscosity and diffusivity of the boundary layer turbulence by the Mellor-Yamada-Nakanishi-Niino
 * (MYNN) Level 2 closure. Ported from FElib/src/bl_turbulence/scale_atm_phy_bl_dgm_mynn_lv2.F90.
 *
 * Only the diagnostic closure is used: no prognostic turbulent kinetic energy and no nonlocal mixing. From the
 * vertical gradients of the wind, PT and Rtot at a node:
 *   S2 = G_ij du^i/dz du^j/dz (the horizontal metric for the contravariant components of the wind; (du/dz)^2 +
 *   (dv/dz)^2 on the regional mesh),  N2 = g (dPT/dz / PT + dRtot/dz / Rtot),  Ri = N2 / S2,
 *   Rf (the flux Richardson number), S_M and S_H from Ri,
 *   l = k z' L_INF / (k z' + L_INF),  k: the Karman constant, z': the height over the surface,
 *   q^2 = 2 TKE = B1 l^2 S_M (1 - Rf) S2,  Nu = l q S_M,  Kh = l q S_H.
 * The discretization of the gradients is that of AtmPhyTbDgmCommon: central values at the faces, and
 * dq/dz = (d(rho q)/dz - q drho/dz) / rho.
 *
 * As in Fortran:
 *  - The derivatives are those along the computational coordinate: GsqrtV of the terrain-following coordinate is not
 *    taken into account.
 *
 * Differences from the Fortran version:
 *  - The parameters are given instead of read from the namelist.
 *  - The arguments without effect (MOMZ, DRHOT, PRES_hyd, PRES, is_bound) are left out.
 *
 * References: Mellor and Yamada (1982, Rev. Geophys. Space Phys.), Nakanishi and Niino (2009, J. Meteor. Soc. Japan),
 * Blackadar (1962, J. Geophys. Res.).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>

#include "data/scale_meshfield_base.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace bl_turbulence {

using Real = double;

//! Fortran namelist PARAM_ATMOS_PHY_BL_DGM_MYNN_LV2 (the same defaults).
struct MynnLv2Params {
    Real L_INF = 100.0;   //!< the upper limit of the mixing length [m]
    Real L_MIN = 1.0e-6;  //!< the lower limit of k z' + L_INF [m]
};

//! The closure at a node; trivially copyable, for the kernels.
class MynnLv2Closure {
public:
    static constexpr Real B1 = 24.0;

    struct Stability {
        Real Rf, S_M, S_H;
    };

    //! The flux Richardson number and the stability functions for the gradient Richardson number Ri.
    inline Stability Calc(Real Ri) const
    {
        constexpr Real kEpsRf = 1.0e-10;
        const Real discriminant = Ri * Ri + 2.0 * AF12 * (Rf1 - 2.0 * Rf2) * Ri + (AF12 * Rf1) * (AF12 * Rf1);
        const Real Rf_root = 0.5 / AF12 * (Ri + AF12 * Rf1 - std::sqrt(Max(discriminant, 0.0)));
        const Real Rf = Rf_root < Rfc - kEpsRf ? Rf_root : Rfc - kEpsRf;

        const Real S_H = 3.0 * A2 * (G1 + G2) * (Rfc - Rf) / Max(1.0 - Rf, kEpsRf);
        const Real diff = Rf2 - Rf;
        const Real denom_m = std::abs(diff) >= kEpsRf ? diff : (diff < 0.0 ? -kEpsRf : kEpsRf);
        const Real S_M = S_H * AF12 * (Rf1 - Rf) / denom_m;
        return {Rf, Max(S_M, 0.0), Max(S_H, 0.0)};
    }

    //! The larger one (not std::max, whose references prevent the vectorization).
    static inline Real Max(Real a, Real b) { return a > b ? a : b; }

private:
    static constexpr Real A1 = 1.18, A2 = 0.665, B2 = 15.0;
    static constexpr Real C1 = 0.137, C2 = 0.75, C3 = 0.352, C5 = 0.2, G1 = 0.235;
    static constexpr Real G2 = (2.0 * A1 * (3.0 - 2.0 * C2) + B2 * (1.0 - C3)) / B1;
    static constexpr Real F1 = B1 * (G1 - C1) + 2.0 * A1 * (3.0 - 2.0 * C2) + 3.0 * A2 * (1.0 - C3) * (1.0 - C5);
    static constexpr Real F2 = B1 * (G1 + G2) - 3.0 * A1 * (1.0 - C2);
    static constexpr Real Rf1 = B1 * (G1 - C1) / F1, Rf2 = B1 * G1 / F2, Rfc = G1 / (G1 + G2);
    static constexpr Real AF12 = A1 * F1 / (A2 * F2);
};

//! The variables of the atmosphere. Their halos at the bottom and the top of the domain must be filled (by the
//! halo exchange, which sets the values of the inner side there); the lateral ones are not used.
struct MynnLv2Input {
    const data::MeshField3D &DDENS, &MOMX, &MOMY, &DENS_hyd;
    const data::MeshField3D& PT;    //!< potential temperature [K]
    const data::MeshField3D& Rtot;  //!< gas constant [J/kg/K]
};

class AtmPhyBlDgmMynnLv2 {
public:
    //! @param mesh mesh; must outlive the object.
    AtmPhyBlDgmMynnLv2(const mesh::MeshBase3D& mesh, const MynnLv2Params& params);

    //! The coefficients [m2/s] and the turbulent kinetic energy [m2/s2] in the interior
    //! (Fortran atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef).
    //! @param op element operation for the element of the mesh.
    void CalVViscDiffCoef(data::MeshField3D& Nu, data::MeshField3D& Kh, data::MeshField3D& TKE, const MynnLv2Input& in,
                          fluid_dyn_solver::ElemOpRef op);

private:
    const mesh::MeshBase3D* mesh_;
    MynnLv2Params params_;
    utility::DualArray<Real> del_flux_;  //!< work of a local mesh: the terms of the bottom and top faces
};

}  // namespace bl_turbulence
}  // namespace FElib
