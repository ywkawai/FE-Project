/*
 * @par Description
 * The turbulence scheme for the direct numerical simulation: constant viscosity and diffusivity, and
 * no sub-grid scale kinetic energy. Ported from FElib/src/turbulence/scale_atm_phy_tb_dgm_dns.F90;
 * the gradients are those of AtmPhyTbDgmCommon::CalGrad.
 *
 * Difference from the Fortran version: TKE is set to 0 (Fortran does not set it; it is 0 from the
 * initialization). The parameters are given instead of read from the namelist.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "turbulence/scale_atm_phy_tb_dgm_common.hpp"

namespace FElib {
namespace turbulence {

//! Fortran namelist PARAM_ATMOS_PHY_TB_DGM_DNS (the same defaults, for the air at 20 degC).
struct TbDnsParams {
    Real nu = 1.512e-5;  //< DNS_NU: kinematic viscosity [m2/s]
    Real mu = 1.8e-5;    //< DNS_MU: diffusivity of the heat and the tracers [m2/s]
};

class AtmPhyTbDgmDns {
public:
    explicit AtmPhyTbDgmDns(const TbDnsParams& params) : params_(params) {}

    //! The variables of tb in local mesh n from the gradients of common.CalGrad (the latter part of
    //! Fortran atm_phy_tb_dgm_dns_cal_grad).
    void CalStressFlux(const AtmPhyTbDgmCommon& common, int n, TbVars& tb, const TbInput& in) const;

private:
    TbDnsParams params_;
};

}  // namespace turbulence
}  // namespace FElib
