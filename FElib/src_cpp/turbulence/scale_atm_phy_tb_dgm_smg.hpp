/*
 * @par Description
 * Smagorinsky-type turbulence scheme with the dependence on the static stability (Brown et al.
 * 1994, Q. J. R. Meteorol. Soc.) on the regional domain. Ported from
 * FElib/src/turbulence/scale_atm_phy_tb_dgm_smg.F90; the gradients are those of
 * AtmPhyTbDgmCommon::CalGrad.
 *
 * With the gradient Richardson number Ri, Nu = lambda^2 |S| fm(Ri) and Kh = Nu / Pr(Ri); both are 0
 * for Ri >= 0.25, and otherwise limited to [EPS, NU_MAX].
 *
 * Differences from the Fortran version:
 *  - The parameters are given instead of read from the namelist.
 *  - The mixing length lambda does not depend on the time, so it is calculated once in the
 *    constructor (Fortran: at every call). The metrics of the mesh must have been set.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "common/scale_const.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_common.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace turbulence {

//! Fortran namelist PARAM_ATMOS_PHY_TB_DGM_SMG (the same defaults).
struct TbSmgParams {
    Real Cs = 0.13;              //< Smagorinsky constant (Scotti et al. 1993)
    Real nu_max = 10000.0;       //< NU_MAX [m2/s]
    Real filter_fac = 2.0;       //< filter length / grid spacing
    bool consistent_tke = true;  //< whether the stress includes the isotropic part, -2/3 rho TKE
};

//! The coefficients of the scheme at node i, the coef of AtmPhyTbDgmCommon::CalStressFlux; the global scheme
//! (AtmPhyTbDgmGlobalSmg) uses the same.
class SmgEddyCoef {
public:
    //! @param lambda, pt the mixing length and the potential temperature on the device.
    SmgEddyCoef(const TbSmgParams& params, const Real* lambda, const Real* pt)
        : lambda_(lambda),
          pt_(pt),
          grav_(common::Const().GRAV),
          eps_(common::Const().EPS),
          nu_max_(params.nu_max),
          tke_fac_(params.consistent_tke ? 1.0 : 0.0)
    {
    }

    //! @param S2 2 Sij Sij. @param dPTdz the vertical gradient of the potential temperature.
    inline EddyCoef operator()(std::size_t i, Real S2, Real dPTdz) const
    {
        constexpr Real PrN = 0.7;            // Prandtl number in neutral conditions
        constexpr Real RiC = 0.25;           // critical Richardson number
        constexpr Real FmC = 16.0;           // fm = sqrt(1 - c Ri) (unstable)
        constexpr Real FhB = 40.0;           // fh = sqrt(1 - b Ri) / PrN (unstable)
        constexpr Real aN = 0.47958315233127197;  // sqrt(0.23)
        constexpr Real C1 = aN * aN * aN;    // TKE^(3/2) = (dissipation) * lambda_r / C1

        const Real Ri = grav_ / pt_[i] * dPTdz / (S2 > eps_ ? S2 : eps_);
        const bool active = Ri < RiC, unstable = Ri < 0.0;
        // the stability functions of the appendix A of Brown et al. (1994), without branches for the
        // vectorization: the arguments of sqrt are positive in any case
        const Real a = 1.0 - Ri / RiC, a2 = a * a;
        const Real Ri_u = unstable ? Ri : 0.0, Ri_s = active ? Ri : 0.0;
        const Real fm_u = std::sqrt(1.0 - FmC * Ri_u);
        const Real fm = unstable ? fm_u : (active ? a2 * a2 : 0.0);
        const Real Pr0 = unstable ? fm_u / std::sqrt(1.0 - FhB * Ri_u) * PrN : PrN / (1.0 - (1.0 - PrN) / RiC * Ri_s);
        const Real nu0 = lambda_[i] * lambda_[i] * std::sqrt(S2) * fm, kh0 = nu0 / Pr0;
        const Real nu1 = nu0 < nu_max_ ? nu0 : nu_max_, kh1 = kh0 < nu_max_ ? kh0 : nu_max_;
        const Real nu = nu1 > eps_ ? nu1 : eps_, kh = kh1 > eps_ ? kh1 : eps_;
        const Real Pr = nu / kh, d = 1.0 - Ri_s / Pr;
        // the characteristic length of the sub-grid scale
        const Real lr = active ? lambda_[i] * std::sqrt(fm / std::sqrt(d)) : 0.0;

        EddyCoef c;
        c.Nu = active ? nu : 0.0;
        c.Kh = active ? kh : 0.0;
        const Real lr2 = lr * lr;
        const Real E = c.Nu * c.Nu * c.Nu / (lr2 * lr2 + eps_);
        c.TKE = std::pow(E * lr / C1, 2.0 / 3.0);
        c.tke_stress = 2.0 / 3.0 * c.TKE * tke_fac_;
        return c;
    }

private:
    const Real *lambda_, *pt_;
    Real grav_, eps_, nu_max_, tke_fac_;
};

class AtmPhyTbDgmSmg {
public:
    AtmPhyTbDgmSmg(const mesh::MeshBase3D& mesh, const TbSmgParams& params);

    //! The variables of tb in local mesh n from the gradients of common.CalGrad (the latter part of
    //! Fortran atm_phy_tb_dgm_smg_cal_grad).
    void CalStressFlux(const AtmPhyTbDgmCommon& common, int n, TbVars& tb, const TbInput& in) const;

private:
    TbSmgParams params_;
    std::vector<utility::DualArray<Real>> lambda_;  //< (Np, Ne) of each local mesh
};

}  // namespace turbulence
}  // namespace FElib
