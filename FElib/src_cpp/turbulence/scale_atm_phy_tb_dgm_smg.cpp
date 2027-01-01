#include "scale_atm_phy_tb_dgm_smg.hpp"

#include "turbulence/scale_atm_phy_tb_dgm_kernel.hpp"

namespace FElib {
namespace turbulence {

AtmPhyTbDgmSmg::AtmPhyTbDgmSmg(const mesh::MeshBase3D& mesh, const TbSmgParams& params) : params_(params)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        lambda_.push_back(CalcLambda(mesh.LocalMesh(n), params.Cs, params.filter_fac));
    }
}

void AtmPhyTbDgmSmg::CalStressFlux(int n, TbVars& tb, const TbInput& in) const
{
    kernel::CalStressFlux(n, tb, in, SmgEddyCoef(params_, lambda_[n].DeviceData(), kernel::Val(in.PT, n)));
}

}  // namespace turbulence
}  // namespace FElib
