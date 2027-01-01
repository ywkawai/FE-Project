#include "scale_atm_phy_tb_dgm_dns.hpp"

#include "turbulence/scale_atm_phy_tb_dgm_kernel.hpp"

namespace FElib {
namespace turbulence {

void AtmPhyTbDgmDns::CalStressFlux(int n, TbVars& tb, const TbInput& in) const
{
    const EddyCoef coef{params_.nu, params_.mu, 0.0, 0.0};
    kernel::CalStressFlux(n, tb, in, [=](std::size_t, Real, Real) { return coef; });
}

}  // namespace turbulence
}  // namespace FElib
