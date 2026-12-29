/*
 * @par Description
 * Smagorinsky-type turbulence scheme on the global domain (cubed sphere). Ported from
 * FElib/src/turbulence/scale_atm_phy_tb_dgm_globalsmg.F90. The eddy viscosity and diffusivity are those of the
 * regional scheme (SmgEddyCoef).
 *
 * The components are those of the coordinates of the panel (alpha, beta, z): the momentum, the stress tensor and the
 * heat flux are contravariant, S^ij = (G^im D_m u^j + G^jm D_m u^i) / 2, where D is the covariant derivative, and
 * |S|^2 = 2 S^ij S_ij. The tendencies are the divergence of the stress tensor, including the terms of the Christoffel
 * symbols, and that of the heat flux and the diffusive flux of the tracers.
 *
 * The order of the calls is that of AtmPhyTbDgmCommon, whose gradients are used:
 *   common.CalGrad (with mirror_momz), CalStressFlux, the exchange, CalTend, and for each tracer
 *   common.CalGradQtrc, RaiseIndex, the exchange, CalTendQtrc
 *
 * As in Fortran:
 *  - The terms of the topography (GsqrtV, G13, G23) are not taken into account in the derivatives.
 *  - The horizontal stress and the diffusive fluxes at the bottom and the top are zero, whatever the boundary
 *    conditions are.
 *
 * Differences from the Fortran version:
 *  - Shallow atmosphere only, as MeshCubedSphereDom3D: the terms with shapro_coef are zero and gam is 1.
 *  - The mixing length is calculated once in the constructor. The metrics of the mesh must have been set.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <vector>

#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_common.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_smg.hpp"

namespace FElib {
namespace turbulence {

class AtmPhyTbDgmGlobalSmg {
public:
    //! @param mesh mesh; must outlive the object.
    //! @param params PARAM_ATMOS_PHY_TB_DGM_GLOBALSMG in Fortran, with the same defaults as the regional scheme.
    AtmPhyTbDgmGlobalSmg(const mesh::MeshCubedSphereDom3D& mesh, const TbSmgParams& params);

    //! The variables of tb in local mesh n from the gradients of common.CalGrad (the latter part of
    //! Fortran atm_phy_tb_dgm_globalsmg_cal_grad).
    void CalStressFlux(const AtmPhyTbDgmCommon& common, int n, TbVars& tb, const TbInput& in) const;

    //! The tendencies of MOMX, MOMY, MOMZ and RHOT in local mesh n (Fortran cal_tend).
    template <typename ElemOp>
    void CalTend(AtmPhyTbDgmCommon& common, const ElemOp& op, int n,
                 const std::array<MeshField3D*, kTbTendNum1>& tend, const TbVars& tb, const TbInput& in) const;

    //! Makes the horizontal components of the flux of a tracer (common.CalGradQtrc) contravariant in local mesh n.
    void RaiseIndex(int n, const std::array<MeshField3D*, 3>& DFQ) const;

    //! The tendency of rho q in local mesh n (Fortran cal_tend_qtrc).
    template <typename ElemOp>
    void CalTendQtrc(AtmPhyTbDgmCommon& common, const ElemOp& op, int n, MeshField3D& RHOQ_t,
                     const std::array<MeshField3D*, 3>& DFQ, const TbInput& in) const;

private:
    const mesh::MeshCubedSphereDom3D* mesh_;
    TbSmgParams params_;
    std::vector<utility::DualArray<Real>> lambda_;  //< (Np, Ne) of each local mesh
    std::vector<utility::DualArray<Real>> xy_;      //< (Nfp_v, 2, Ne2D) of each: X = tan(alpha), Y = tan(beta)
};

}  // namespace turbulence
}  // namespace FElib
