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

    meshutil1d::GenLineDomain(pos_ev_.HostView<2>(nv(), 1), EToV_.HostView<2>(ne(), 2), xmin_, xmax_,
                              HostView<const Real, 1>(FX_lc.data(), FX_lc.size()));
    SetGeometricInfo();
    meshutil1d::GenConnectivity(EToE_.HostView<2>(ne(), nfaces()), EToF_.HostView<2>(ne(), nfaces()), EToV());

    const auto VMapP = VMapP_.HostView<2>(nfpTot(), ne());
    meshutil1d::BuildInteriorMap(VMapM_.HostView<2>(nfpTot(), ne()), VMapP, MapM_.HostView<2>(nfpTot(), ne()),
                                 MapP_.HostView<2>(nfpTot(), ne()), pos_en(), pos_ev(), EToE(), EToF(), EToV(),
                                 refElem.Fmask());
    SetVMapB(meshutil1d::GenPatchBoundaryMap(VMapP, pos_en(), xmin_, xmax_, refElem.Fmask()));

    SyncToDeviceBase();
}

void LocalMesh1D::SetGeometricInfo()
{
    const element::ElementBase1D& elem = *refElem1D_;
    const int Np = elem.Np(), Nfp = elem.Nfp(), NfpTot = elem.NfpTot();
    const auto x1 = elem.x1();
    const auto Fmask = elem.Fmask();
    const auto EToV = this->EToV();
    const auto pos_ev = this->pos_ev();

    const auto pos_en = pos_en_.HostView<3>(Np, Ne_, 1);
    const auto J = J_.HostView<2>(Np, Ne_);
    const auto Escale = Escale_.HostView<4>(Np, Ne_, 1, 1);
    const auto normal_fn = normal_fn_.HostView<3>(NfpTot, Ne_, 1);
    const auto sJ = sJ_.HostView<2>(NfpTot, Ne_);
    const auto Fscale = Fscale_.HostView<2>(NfpTot, Ne_);

    for (int ke = 0; ke < Ne_; ++ke) {
        const Real vx[2] = {pos_ev(EToV(ke, 0), 0), pos_ev(EToV(ke, 1), 0)};
        const Real xr = 0.5 * (vx[1] - vx[0]);
        for (int p = 0; p < Np; ++p) {
            pos_en(p, ke, 0) = vx[0] + 0.5 * (x1(p) + 1.0) * (vx[1] - vx[0]);
            J(p, ke) = xr;
            Escale(p, ke, 0, 0) = 1.0 / xr;
        }
        for (int f = 0; f < 2; ++f) {
            for (int i = 0; i < Nfp; ++i) {
                const int fp = i + f * Nfp;
                normal_fn(fp, ke, 0) = (f == 0) ? -1.0 : 1.0;
                sJ(fp, ke) = 1.0;
                Fscale(fp, ke) = sJ(fp, ke) / J(Fmask(i, f), ke);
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
