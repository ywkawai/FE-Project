#include "scale_meshutil_vcoord.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {
namespace meshutil_vcoord {

int VCoordTypeID(const std::string& name)
{
    if (name == kTerrainFollowingName) return kTerrainFollowingID;
    throw std::invalid_argument("meshutil_vcoord::VCoordTypeID: unknown vertical coordinate: " + name);
}

void GetMetric(HostView<Real, 2> G13, HostView<Real, 2> G23, HostView<Real, 2> zlev, HostView<Real, 2> GsqrtV,
               HostView<const Real, 2> topo, Real zTop, int vcoord_id, const LocalMesh3D& lcmesh,
               const LocalMesh2D& lcmesh2D)
{
    if (vcoord_id != kTerrainFollowingID) {
        throw std::invalid_argument("meshutil_vcoord::GetMetric: unknown vcoord_id " + std::to_string(vcoord_id));
    }
    const auto& elem = lcmesh.RefElem3D();
    const auto& elem2D = lcmesh2D.RefElem2D();
    const std::size_t np = static_cast<std::size_t>(elem.Np()), ne = static_cast<std::size_t>(lcmesh.Ne());
    const std::size_t neA = static_cast<std::size_t>(lcmesh.NeA());
    const std::size_t np2 = static_cast<std::size_t>(elem2D.Np()), nfp2 = static_cast<std::size_t>(elem2D.NfpTot());
    const std::size_t ne2 = static_cast<std::size_t>(lcmesh2D.Ne()), neA2 = static_cast<std::size_t>(lcmesh2D.NeA());
    for (auto v : {G13, G23, zlev, GsqrtV}) {
        if (v.extent(0) != np || v.extent(1) != neA) {
            throw std::invalid_argument("meshutil_vcoord::GetMetric: G13, G23, zlev, GsqrtV must be (Np, NeA)");
        }
    }
    if (topo.extent(0) != np2 || topo.extent(1) != neA2) {
        throw std::invalid_argument("meshutil_vcoord::GetMetric: topo must be (Np of the 2D element, NeA of lcmesh2D)");
    }
    if (static_cast<std::size_t>(elem.Nfp_v()) != np2 || lcmesh.NeX() != lcmesh2D.NeX() || lcmesh.NeY() != lcmesh2D.NeY()) {
        throw std::invalid_argument("meshutil_vcoord::GetMetric: lcmesh2D is not the 2D mesh of lcmesh");
    }
    if (!(zTop > 0.0)) throw std::invalid_argument("meshutil_vcoord::GetMetric: zTop must be positive");

    // Gradient of the topography: DG derivative with the central flux.
    const auto vmapM = lcmesh2D.VMapM(), vmapP = lcmesh2D.VMapP();
    const auto normal = lcmesh2D.normal_fn();
    const auto Fscale = lcmesh2D.Fscale();
    const auto Escale = lcmesh2D.Escale();
    const auto Dx = elem2D.Dx1(), Dy = elem2D.Dx2(), Lift = elem2D.Lift();
    const Real* const topo_flat = topo.data();
    std::vector<Real> grad(np2 * ne2 * 2);  // (Np2D, Ne2D, 2)
    FELIB_OMP(omp parallel)
    {
        std::vector<Real> fx(nfp2), fy(nfp2);
        FELIB_OMP(omp for)
        for (std::size_t ke = 0; ke < ne2; ++ke) {
            for (std::size_t fp = 0; fp < nfp2; ++fp) {
                const Real dtopo = 0.5 * (topo_flat[vmapP(fp, ke)] - topo_flat[vmapM(fp, ke)]);
                fx[fp] = Fscale(fp, ke) * dtopo * normal(fp, ke, 0);
                fy[fp] = Fscale(fp, ke) * dtopo * normal(fp, ke, 1);
            }
            for (std::size_t p = 0; p < np2; ++p) {
                Real dx = 0.0, dy = 0.0, lx = 0.0, ly = 0.0;
                for (std::size_t q = 0; q < np2; ++q) {
                    dx += Dx(p, q) * topo(q, ke);
                    dy += Dy(p, q) * topo(q, ke);
                }
                for (std::size_t fp = 0; fp < nfp2; ++fp) {
                    lx += Lift(p, fp) * fx[fp];
                    ly += Lift(p, fp) * fy[fp];
                }
                grad[p + np2 * (ke + ne2 * 0)] = Escale(p, ke, 0, 0) * dx + lx;
                grad[p + np2 * (ke + ne2 * 1)] = Escale(p, ke, 1, 1) * dy + ly;
            }
        }
    }

    const auto pos = lcmesh.pos_en();
    const auto emap = lcmesh.EMap3Dto2D();
    const auto h2d = elem.IndexH2Dto3D();
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < ne; ++ke) {
        const std::size_t ke2 = static_cast<std::size_t>(emap(ke));
        for (std::size_t p = 0; p < np; ++p) {
            const std::size_t ph = static_cast<std::size_t>(h2d(p));
            const Real zeta = pos(p, ke, 2), zs = topo(ph, ke2);
            const Real coef = 1.0 - zeta / zTop;
            zlev(p, ke) = zeta + coef * zs;
            GsqrtV(p, ke) = 1.0 - zs / zTop;
            const Real c = -coef / GsqrtV(p, ke);
            G13(p, ke) = c * grad[ph + np2 * (ke2 + ne2 * 0)];
            G23(p, ke) = c * grad[ph + np2 * (ke2 + ne2 * 1)];
        }
    }
}

}  // namespace meshutil_vcoord
}  // namespace mesh
}  // namespace FElib
