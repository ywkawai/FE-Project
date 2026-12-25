#include "scale_atm_phy_tb_dgm_dns.hpp"

namespace FElib {
namespace turbulence {

void AtmPhyTbDgmDns::CalStressFlux(const AtmPhyTbDgmCommon& common, int n, TbVars& tb, const TbInput& in) const
{
    const EddyCoef c{params_.nu, params_.mu, 0.0, 0.0};
    common.CalStressFlux(n, tb, in, [=](std::size_t, Real, Real) { return c; });
}

}  // namespace turbulence
}  // namespace FElib
