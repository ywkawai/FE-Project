#include "scale_atm_phy_tb_dgm_smg.hpp"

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
    const Real* const pt = in.PT.Local(n).DeviceData().val.data();
    common.CalStressFlux(n, tb, in,
                         SmgEddyCoef(params_, lambda_[static_cast<std::size_t>(n)].DeviceView().data(), pt));
}

}  // namespace turbulence
}  // namespace FElib
