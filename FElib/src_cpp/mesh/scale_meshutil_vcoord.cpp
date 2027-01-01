#include "scale_meshutil_vcoord.hpp"

#include <stdexcept>
#include <vector>

#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {
namespace meshutil_vcoord {

int VCoordTypeID(const std::string& name)
{
    if (name == kTerrainFollowingName) return kTerrainFollowingID;
    throw std::invalid_argument("meshutil_vcoord::VCoordTypeID: unknown vertical coordinate: " + name);
}

namespace {

//! Gradient of the topography, GradZs (Np2D, Ne2D, 2): the DG derivative with the central flux.
void CalcGradZs(HostView<Real, 3> GradZs, HostView<const Real, 2> topo, const LocalMesh2D& lcmesh2D)
{
    const auto& elem2D = lcmesh2D.RefElem2D();
    const int Np2D = elem2D.Np(), NfpTot2D = elem2D.NfpTot(), Ne2D = lcmesh2D.Ne();
    const auto VMapM = lcmesh2D.VMapM(), VMapP = lcmesh2D.VMapP();
    const auto normal_fn = lcmesh2D.normal_fn();
    const auto Fscale = lcmesh2D.Fscale();
    const auto Escale = lcmesh2D.Escale();
    const auto Dx2D = elem2D.Dx1(), Dy2D = elem2D.Dx2(), Lift2D = elem2D.Lift();
    const Real* const topo_1d = topo.data();  // indexed by VMapM and VMapP
    FELIB_OMP(omp parallel)
    {
        std::vector<Real> del_flux_x(NfpTot2D), del_flux_y(NfpTot2D);  // times Fscale
        FELIB_OMP(omp for)
        for (int ke2D = 0; ke2D < Ne2D; ++ke2D) {
            for (int fp = 0; fp < NfpTot2D; ++fp) {
                const Real dtopo = 0.5 * (topo_1d[VMapP(fp, ke2D)] - topo_1d[VMapM(fp, ke2D)]);
                del_flux_x[fp] = Fscale(fp, ke2D) * dtopo * normal_fn(fp, ke2D, 0);
                del_flux_y[fp] = Fscale(fp, ke2D) * dtopo * normal_fn(fp, ke2D, 1);
            }
            for (int p = 0; p < Np2D; ++p) {
                Real Fx2D = 0.0, Fy2D = 0.0, LiftDelFlux_x = 0.0, LiftDelFlux_y = 0.0;
                for (int q = 0; q < Np2D; ++q) {
                    Fx2D += Dx2D(p, q) * topo(q, ke2D);
                    Fy2D += Dy2D(p, q) * topo(q, ke2D);
                }
                for (int fp = 0; fp < NfpTot2D; ++fp) {
                    LiftDelFlux_x += Lift2D(p, fp) * del_flux_x[fp];
                    LiftDelFlux_y += Lift2D(p, fp) * del_flux_y[fp];
                }
                GradZs(p, ke2D, 0) = Escale(p, ke2D, 0, 0) * Fx2D + LiftDelFlux_x;
                GradZs(p, ke2D, 1) = Escale(p, ke2D, 1, 1) * Fy2D + LiftDelFlux_y;
            }
        }
    }
}

}  // namespace

void GetMetric(HostView<Real, 2> G13, HostView<Real, 2> G23, HostView<Real, 2> zlev, HostView<Real, 2> GsqrtV,
               HostView<const Real, 2> topo, Real zTop, int vcoord_id, const LocalMesh3D& lcmesh,
               const LocalMesh2D& lcmesh2D)
{
    using meshutil::HasShape;
    using meshutil::Require;
    if (vcoord_id != kTerrainFollowingID) {
        throw std::invalid_argument("meshutil_vcoord::GetMetric: unknown vcoord_id " + std::to_string(vcoord_id));
    }
    const char* who = "meshutil_vcoord::GetMetric";
    const auto& elem = lcmesh.RefElem3D();
    const int Np = elem.Np(), Ne = lcmesh.Ne();
    const int Np2D = lcmesh2D.RefElem2D().Np(), Ne2D = lcmesh2D.Ne();
    for (const auto& v : {G13, G23, zlev, GsqrtV}) {
        Require(HasShape(v, Np, lcmesh.NeA()), who, "G13, G23, zlev, GsqrtV must be (Np, NeA)");
    }
    Require(HasShape(topo, Np2D, lcmesh2D.NeA()), who, "topo must be (Np of the 2D element, NeA of lcmesh2D)");
    Require(elem.Nfp_v() == Np2D && lcmesh.NeX() == lcmesh2D.NeX() && lcmesh.NeY() == lcmesh2D.NeY(), who,
            "lcmesh2D is not the 2D mesh of lcmesh");
    Require(zTop > 0.0, who, "zTop must be positive");

    std::vector<Real> GradZs_buf(Np2D * Ne2D * 2);
    const HostView<Real, 3> GradZs(GradZs_buf.data(), Np2D, Ne2D, 2);
    CalcGradZs(GradZs, topo, lcmesh2D);

    const auto pos_en = lcmesh.pos_en();
    const auto EMap3Dto2D = lcmesh.EMap3Dto2D();
    const auto IndexH2Dto3D = elem.IndexH2Dto3D();
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < Ne; ++ke) {
        const int ke2D = EMap3Dto2D(ke);
        for (int p = 0; p < Np; ++p) {
            const int p2D = IndexH2Dto3D(p);
            const Real zeta = pos_en(p, ke, 2), zs = topo(p2D, ke2D);
            const Real coef = 1.0 - zeta / zTop;
            zlev(p, ke) = zeta + coef * zs;
            GsqrtV(p, ke) = 1.0 - zs / zTop;  // dz/dzeta
            const Real coef_G = -coef / GsqrtV(p, ke);
            G13(p, ke) = coef_G * GradZs(p2D, ke2D, 0);
            G23(p, ke) = coef_G * GradZs(p2D, ke2D, 1);
        }
    }
}

}  // namespace meshutil_vcoord
}  // namespace mesh
}  // namespace FElib
