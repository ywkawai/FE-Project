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
        const auto m = RHOH.Local(n).Mesh().DeviceData();
        const auto escale = m.Escale;
        const auto gsqrt = m.Gsqrt, gsqrth = m.GsqrtH, gam = m.gam;
        const size_t ne = m.Ne, ne2d = m.Ne2D, nh = gsqrth.extent(0), np = gam.extent(0);
        Real* const rhoh = RHOH.Local(n).DeviceData().val.data();
        const Real* const flx = FLX_net.Local(n).DeviceData().val.data();
        std::visit(
            [&](const auto* o) {
                element::ApplyDz(o->DeviceOp(), utility::DeviceView<const Real, 2>(flx, np, ne),
                                 utility::DeviceView<Real, 2>(rhoh, np, ne));
            },
            op);
        utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
            const Real gsqrtv = gsqrt(p, ke) / (gsqrth(p % nh, ke % ne2d) * (gam(p, ke) * gam(p, ke)));
            rhoh[p + np * ke] *= -escale(p, ke, 2, 2) / gsqrtv;
        });
    }
    utility::Fence();
}

}  // namespace radiation
}  // namespace FElib
