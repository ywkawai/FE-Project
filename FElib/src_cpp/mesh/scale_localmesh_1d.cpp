#include "scale_localmesh_1d.hpp"

#include <cstddef>
#include <stdexcept>

#include "scale_meshutil_1d.hpp"

namespace FElib {
namespace mesh {

LocalMesh1D::LocalMesh1D(int lcdomID, const element::ElementBase1D& refElem, int myrank, int tileID, int panelID,
                         const std::vector<Real>& FX_lc)
    : LocalMeshBase(lcdomID, refElem, 1, myrank), refElem1D_(&refElem)
{
    if (FX_lc.size() < 2) throw std::invalid_argument("LocalMesh1D: FX_lc must have at least 2 entries");
    for (std::size_t i = 0; i + 1 < FX_lc.size(); ++i) {
        if (!(FX_lc[i] < FX_lc[i + 1])) throw std::invalid_argument("LocalMesh1D: FX_lc must be strictly increasing");
    }

    tileID_ = tileID;
    panelID_ = panelID;
    Ne_ = static_cast<int>(FX_lc.size()) - 1;
    Nv_ = Ne_ + 1;
    NeA_ = Ne_ + 2;
    xmin_ = FX_lc.front();
    xmax_ = FX_lc.back();

    AllocateBase();

    const std::size_t ne = this->ne();
    meshutil1d::GenLineDomain(pos_ev_.HostView<2>(nv(), std::size_t(1)), EToV_.HostView<2>(ne, std::size_t(2)),
                              xmin_, xmax_, HostView<const Real, 1>(FX_lc.data(), FX_lc.size()));

    SetGeometricInfo();

    const auto EToE = EToE_.HostView<2>(ne, nfaces());
    const auto EToF = EToF_.HostView<2>(ne, nfaces());
    meshutil1d::GenConnectivity(EToE, EToF, this->EToV());

    const auto VMapP = VMapP_.HostView<2>(nfpTot(), ne);
    meshutil1d::BuildInteriorMap(VMapM_.HostView<2>(nfpTot(), ne), VMapP, MapM_.HostView<2>(nfpTot(), ne),
                                 MapP_.HostView<2>(nfpTot(), ne), pos_en(), pos_ev(), this->EToE(), this->EToF(),
                                 this->EToV(), refElem.Fmask());

    const std::vector<int> vmapB = meshutil1d::GenPatchBoundaryMap(VMapP, pos_en(), xmin_, xmax_, refElem.Fmask());
    VMapB_ = utility::DualArray<int>(vmapB.size());
    for (std::size_t i = 0; i < vmapB.size(); ++i) VMapB_.HostData()[i] = vmapB[i];

    SyncToDeviceBase();
}

void LocalMesh1D::SetGeometricInfo()
{
    const element::ElementBase1D& elem = *refElem1D_;
    const std::size_t np = this->np(), ne = this->ne(), nfp = static_cast<std::size_t>(elem.Nfp());
    const auto x1 = elem.x1();
    const auto fmask = elem.Fmask();
    const auto EToV = this->EToV();
    const auto pos_ev = this->pos_ev();

    const auto pos_en = pos_en_.HostView<3>(np, ne, std::size_t(1));
    const auto J = J_.HostView<2>(np, ne);
    const auto Escale = Escale_.HostView<4>(np, ne, std::size_t(1), std::size_t(1));
    const auto normal_fn = normal_fn_.HostView<3>(nfpTot(), ne, std::size_t(1));
    const auto sJ = sJ_.HostView<2>(nfpTot(), ne);
    const auto Fscale = Fscale_.HostView<2>(nfpTot(), ne);

    for (std::size_t ke = 0; ke < ne; ++ke) {
        const Real vx0 = pos_ev(static_cast<std::size_t>(EToV(ke, 0)), 0);
        const Real vx1 = pos_ev(static_cast<std::size_t>(EToV(ke, 1)), 0);
        const Real xr = 0.5 * (vx1 - vx0);
        for (std::size_t p = 0; p < np; ++p) {
            pos_en(p, ke, 0) = vx0 + 0.5 * (x1(p) + 1.0) * (vx1 - vx0);
            J(p, ke) = xr;
            Escale(p, ke, 0, 0) = 1.0 / xr;
        }
        for (std::size_t f = 0; f < 2; ++f) {
            for (std::size_t i = 0; i < nfp; ++i) {
                const std::size_t fp = i + f * nfp;
                normal_fn(fp, ke, 0) = (f == 0) ? -1.0 : 1.0;
                sJ(fp, ke) = 1.0;
                Fscale(fp, ke) = sJ(fp, ke) / J(static_cast<std::size_t>(fmask(i, f)), ke);
            }
        }
    }
    // Gsqrt = 1 over all NeA elements is set by AllocateBase (the Fortran
    // version sets only the first Ne and leaves the halo part undefined).
}

LocalMesh1DData<utility::DeviceSpace> LocalMesh1D::DeviceData() const
{
    LocalMesh1DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.xmin = xmin_;
    d.xmax = xmax_;
    return d;
}

}  // namespace mesh
}  // namespace FElib
