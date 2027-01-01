#include "radiation/scale_atm_phy_rd_dgm_common.hpp"

#include <cstddef>
#include <stdexcept>
#include <variant>

#include "element/scale_element_operation.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace radiation {

using std::size_t;
using Real = double;

void CalcRadiativeHeating(data::MeshField3D& RHOH, const data::MeshField3D& FLX_net, fluid_dyn_solver::ElemOpRef op)
{
    if (&RHOH.Mesh() != &FLX_net.Mesh()) {
        throw std::invalid_argument("CalcRadiativeHeating: the fields are not on the same mesh");
    }
    for (int n = 0; n < RHOH.LocalMeshNum(); ++n) {
        const auto lmesh = RHOH.Local(n).Mesh().DeviceData();
        const auto Escale = lmesh.Escale;
        const auto Gsqrt = lmesh.Gsqrt, GsqrtH = lmesh.GsqrtH, gam = lmesh.gam;
        const size_t Np = gam.extent(0), Nfp_v = GsqrtH.extent(0), Ne = lmesh.Ne, Ne2D = lmesh.Ne2D;
        const utility::DeviceView<Real, 2> rhoh(RHOH.Local(n).DeviceVal().data(), Np, Ne);
        const utility::DeviceView<const Real, 2> flx_net(FLX_net.Local(n).DeviceVal().data(), Np, Ne);

        std::visit([&](const auto* elem_op) { element::ApplyDz(elem_op->DeviceOp(), flx_net, rhoh); }, op);
        utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
            const Real GsqrtV = Gsqrt(p, ke) / (GsqrtH(p % Nfp_v, ke % Ne2D) * (gam(p, ke) * gam(p, ke)));
            const Real E33ovGsqrtV = Escale(p, ke, 2, 2) / GsqrtV;
            rhoh(p, ke) *= -E33ovGsqrtV;
        });
    }
    utility::Fence();
}

}  // namespace radiation
}  // namespace FElib
