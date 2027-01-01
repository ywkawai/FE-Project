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
    Real Cs = 0.13;              //!< Smagorinsky constant (Scotti et al. 1993)
    Real nu_max = 10000.0;       //!< NU_MAX [m2/s]
    Real filter_fac = 2.0;       //!< filter length / grid spacing
    bool consistent_tke = true;  //!< whether the stress includes the isotropic part, -2/3 rho TKE
};

//! The coefficients of the scheme at node i, the calc_coef of CalStressFlux; the global scheme
//! (AtmPhyTbDgmGlobalSmg) uses the same.
class SmgEddyCoef {
public:
    //! @param lambda, PT the mixing length and the potential temperature on the device.
    SmgEddyCoef(const TbSmgParams& params, const Real* lambda, const Real* PT)
        : lambda_(lambda),
          PT_(PT),
          GRAV_(common::Const().GRAV),
          EPS_(common::Const().EPS),
          NU_MAX_(params.nu_max),
          tke_fac_(params.consistent_tke ? 1.0 : 0.0)
    {
    }

    //! Both sides of the branches of Fortran are evaluated, for the vectorization: the arguments of sqrt must be
    //! positive whatever Ri is, so Ri is replaced by 0 on the side that is not used.
    //! @param S2 2 Sij Sij. @param DptDz the vertical gradient of the potential temperature.
    inline EddyCoef operator()(std::size_t i, Real S2, Real DptDz) const
    {
        const Real lambda = lambda_[i];
        const Real Ri = GRAV_ / PT_[i] * DptDz / (S2 > EPS_ ? S2 : EPS_);
        const bool unstable = Ri < 0.0, active = Ri < RiC;  // not active: strongly stable, without turbulence

        // the stability functions fm and fh = fm / Pr of the appendix A of Brown et al. (1994)
        const Real Ri_unstable = unstable ? Ri : 0.0, Ri_active = active ? Ri : 0.0;
        const Real fm_unstable = std::sqrt(1.0 - FmC * Ri_unstable);
        const Real Pr_unstable = fm_unstable / std::sqrt(1.0 - FhB * Ri_unstable) * PrN;
        const Real a = 1.0 - Ri / RiC, a2 = a * a;
        const Real fm_stable = active ? a2 * a2 : 0.0;
        const Real Pr_stable = PrN / (1.0 - (1.0 - PrN) / RiC * Ri_active);
        const Real fm = unstable ? fm_unstable : fm_stable;
        const Real Pr0 = unstable ? Pr_unstable : Pr_stable;

        const Real Nu0 = lambda * lambda * std::sqrt(S2) * fm;
        const Real Nu = Limit(Nu0), Kh = Limit(Nu0 / Pr0);
        const Real Pr = Nu / Kh;
        EddyCoef coef;
        coef.Nu = active ? Nu : 0.0;
        coef.Kh = active ? Kh : 0.0;

        // TKE from the energy dissipation rate and the characteristic length of the sub-grid scale
        const Real lambda_r_active = lambda * std::sqrt(fm / std::sqrt(1.0 - Ri_active / Pr));
        const Real lambda_r = active ? lambda_r_active : 0.0;
        const Real lambda_r2 = lambda_r * lambda_r;
        const Real E = coef.Nu * coef.Nu * coef.Nu / (lambda_r2 * lambda_r2 + EPS_);
        coef.TKE = std::pow(E * lambda_r / C1o, 2.0 / 3.0);
        coef.TKEMulTwoOvThree = 2.0 / 3.0 * coef.TKE * tke_fac_;
        return coef;
    }

private:
    static constexpr Real PrN = 0.7;                  // Prandtl number in neutral conditions
    static constexpr Real RiC = 0.25;                 // critical Richardson number
    static constexpr Real FmC = 16.0;                 // fm = sqrt(1 - c Ri) (unstable)
    static constexpr Real FhB = 40.0;                 // fh = sqrt(1 - b Ri) / PrN (unstable)
    static constexpr Real aN = 0.47958315233127197;   // sqrt(0.23)
    static constexpr Real C1o = aN * aN * aN;         // TKE^(3/2) = (dissipation) * lambda_r / C1o

    //! max(min(nu, NU_MAX), EPS)
    inline Real Limit(Real nu) const
    {
        const Real nu_upper = nu < NU_MAX_ ? nu : NU_MAX_;
        return nu_upper > EPS_ ? nu_upper : EPS_;
    }

    const Real *lambda_, *PT_;
    Real GRAV_, EPS_, NU_MAX_, tke_fac_;
};

class AtmPhyTbDgmSmg {
public:
    AtmPhyTbDgmSmg(const mesh::MeshBase3D& mesh, const TbSmgParams& params);

    //! The variables of tb in local mesh n from the gradients of AtmPhyTbDgmCommon::CalGrad (the latter part of
    //! Fortran atm_phy_tb_dgm_smg_cal_grad).
    void CalStressFlux(int n, TbVars& tb, const TbInput& in) const;

private:
    TbSmgParams params_;
    std::vector<utility::DualArray<Real>> lambda_;  //!< (Np, Ne) of each local mesh
};

}  // namespace turbulence
}  // namespace FElib
