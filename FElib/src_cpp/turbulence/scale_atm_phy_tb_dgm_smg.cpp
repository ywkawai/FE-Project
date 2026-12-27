#include "scale_atm_phy_tb_dgm_smg.hpp"

#include <cmath>

#include "common/scale_const.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace turbulence {

AtmPhyTbDgmSmg::AtmPhyTbDgmSmg(const mesh::MeshBase3D& mesh, const TbSmgParams& params) : params_(params)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        lambda_.push_back(CalcLambda(mesh.LocalMesh(n), params.Cs, params.filter_fac));
    }
}

void AtmPhyTbDgmSmg::CalStressFlux(const AtmPhyTbDgmCommon& common, int n, TbVars& tb, const TbInput& in) const
{
    const Real *const lambda = lambda_[static_cast<std::size_t>(n)].DeviceView().data();
    const Real* const pt = in.PT.Local(n).DeviceData().val.data();
    const Real grav = FElib::common::Const().GRAV, eps = FElib::common::Const().EPS;
    const Real nu_max = params_.nu_max, tke_fac = params_.consistent_tke ? 1.0 : 0.0;

    common.CalStressFlux(n, tb, in, [=](std::size_t i, Real S2, Real dPTdz) {
        constexpr Real PrN = 0.7;            // Prandtl number in neutral conditions
        constexpr Real RiC = 0.25;           // critical Richardson number
        constexpr Real FmC = 16.0;           // fm = sqrt(1 - c Ri) (unstable)
        constexpr Real FhB = 40.0;           // fh = sqrt(1 - b Ri) / PrN (unstable)
        constexpr Real aN = 0.47958315233127197;  // sqrt(0.23)
        constexpr Real C1 = aN * aN * aN;    // TKE^(3/2) = (dissipation) * lambda_r / C1

        const Real Ri = grav / pt[i] * dPTdz / (S2 > eps ? S2 : eps);
        const bool active = Ri < RiC, unstable = Ri < 0.0;
        // the stability functions of the appendix A of Brown et al. (1994), without branches for the
        // vectorization: the arguments of sqrt are positive in any case
        const Real a = 1.0 - Ri / RiC, a2 = a * a;
        const Real Ri_u = unstable ? Ri : 0.0, Ri_s = active ? Ri : 0.0;
        const Real fm_u = std::sqrt(1.0 - FmC * Ri_u);
        const Real fm = unstable ? fm_u : (active ? a2 * a2 : 0.0);
        const Real Pr0 = unstable ? fm_u / std::sqrt(1.0 - FhB * Ri_u) * PrN : PrN / (1.0 - (1.0 - PrN) / RiC * Ri_s);
        const Real nu0 = lambda[i] * lambda[i] * std::sqrt(S2) * fm, kh0 = nu0 / Pr0;
        const Real nu1 = nu0 < nu_max ? nu0 : nu_max, kh1 = kh0 < nu_max ? kh0 : nu_max;
        const Real nu = nu1 > eps ? nu1 : eps, kh = kh1 > eps ? kh1 : eps;
        const Real Pr = nu / kh, d = 1.0 - Ri_s / Pr;
        // the characteristic length of the sub-grid scale
        const Real lr = active ? lambda[i] * std::sqrt(fm / std::sqrt(d)) : 0.0;

        EddyCoef c;
        c.Nu = active ? nu : 0.0;
        c.Kh = active ? kh : 0.0;
        const Real lr2 = lr * lr;
        const Real E = c.Nu * c.Nu * c.Nu / (lr2 * lr2 + eps);
        c.TKE = std::pow(E * lr / C1, 2.0 / 3.0);
        c.tke_stress = 2.0 / 3.0 * c.TKE * tke_fac;
        return c;
    });
}

}  // namespace turbulence
}  // namespace FElib
