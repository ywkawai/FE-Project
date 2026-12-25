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

#include <vector>

#include "turbulence/scale_atm_phy_tb_dgm_common.hpp"

namespace FElib {
namespace turbulence {

//! Fortran namelist PARAM_ATMOS_PHY_TB_DGM_SMG (the same defaults).
struct TbSmgParams {
    Real Cs = 0.13;              //< Smagorinsky constant (Scotti et al. 1993)
    Real nu_max = 10000.0;       //< NU_MAX [m2/s]
    Real filter_fac = 2.0;       //< filter length / grid spacing
    bool consistent_tke = true;  //< whether the stress includes the isotropic part, -2/3 rho TKE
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
