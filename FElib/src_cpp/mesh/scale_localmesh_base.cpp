#include "scale_localmesh_base.hpp"

#include <algorithm>
#include <stdexcept>

namespace FElib {
namespace mesh {

LocalMeshBase::LocalMeshBase(int lcdomID, const element::ElementBase& refElem, int ndim, int myrank)
    : ndim_(ndim), lcdomID_(lcdomID), PRC_myrank_(myrank), refElem_(&refElem)
{
    if (lcdomID < 0) throw std::invalid_argument("LocalMeshBase: lcdomID must be >= 0");
    if (myrank < 0) throw std::invalid_argument("LocalMeshBase: myrank must be >= 0");
}

void LocalMeshBase::AllocateBase()
{
    using utility::DualArray;
    pos_ev_ = DualArray<Real>(nv() * nd());
    pos_en_ = DualArray<Real>(np() * ne() * nd());
    normal_fn_ = DualArray<Real>(nfpTot() * ne() * nd());
    sJ_ = DualArray<Real>(nfpTot() * ne());
    J_ = DualArray<Real>(np() * ne());
    Escale_ = DualArray<Real>(np() * ne() * nd() * nd());
    Fscale_ = DualArray<Real>(nfpTot() * ne());
    Gsqrt_ = DualArray<Real>(np() * neA());
    std::fill_n(Gsqrt_.HostData(), Gsqrt_.size(), 1.0);

    EToV_ = DualArray<int>(ne() * nvElem());
    EToE_ = DualArray<int>(ne() * nfaces());
    EToF_ = DualArray<int>(ne() * nfaces());
    VMapM_ = DualArray<int>(nfpTot() * ne());
    VMapP_ = DualArray<int>(nfpTot() * ne());
    MapM_ = DualArray<int>(nfpTot() * ne());
    MapP_ = DualArray<int>(nfpTot() * ne());
}

void LocalMeshBase::SetVMapB(const std::vector<int>& VMapB)
{
    VMapB_ = utility::DualArray<int>(VMapB.size());
    std::copy(VMapB.begin(), VMapB.end(), VMapB_.HostData());
}

void LocalMeshBase::SyncToDeviceBase()
{
    pos_ev_.UpdateDevice();
    pos_en_.UpdateDevice();
    normal_fn_.UpdateDevice();
    sJ_.UpdateDevice();
    J_.UpdateDevice();
    Escale_.UpdateDevice();
    Fscale_.UpdateDevice();
    Gsqrt_.UpdateDevice();
    EToV_.UpdateDevice();
    EToE_.UpdateDevice();
    EToF_.UpdateDevice();
    VMapM_.UpdateDevice();
    VMapP_.UpdateDevice();
    MapM_.UpdateDevice();
    MapP_.UpdateDevice();
    VMapB_.UpdateDevice();
}

void LocalMeshBase::FillDeviceData(LocalMeshBaseData<utility::DeviceSpace>& d) const
{
    d.Ne = ne();
    d.NeS = 0;
    d.NeE = ne();
    d.NeA = neA();
    d.Nv = nv();
    d.Ndim = nd();
    d.pos_ev = pos_ev_.DeviceView<2>(nv(), nd());
    d.pos_en = pos_en_.DeviceView<3>(np(), ne(), nd());
    d.normal_fn = normal_fn_.DeviceView<3>(nfpTot(), ne(), nd());
    d.sJ = sJ_.DeviceView<2>(nfpTot(), ne());
    d.J = J_.DeviceView<2>(np(), ne());
    d.Escale = Escale_.DeviceView<4>(np(), ne(), nd(), nd());
    d.Fscale = Fscale_.DeviceView<2>(nfpTot(), ne());
    d.Gsqrt = Gsqrt_.DeviceView<2>(np(), neA());
    d.EToV = EToV_.DeviceView<2>(ne(), nvElem());
    d.EToE = EToE_.DeviceView<2>(ne(), nfaces());
    d.EToF = EToF_.DeviceView<2>(ne(), nfaces());
    d.VMapM = VMapM_.DeviceView<2>(nfpTot(), ne());
    d.VMapP = VMapP_.DeviceView<2>(nfpTot(), ne());
    d.MapM = MapM_.DeviceView<2>(nfpTot(), ne());
    d.MapP = MapP_.DeviceView<2>(nfpTot(), ne());
    d.VMapB = VMapB_.DeviceView();
}

LocalMeshBaseData<utility::DeviceSpace> LocalMeshBase::DeviceData() const
{
    LocalMeshBaseData<utility::DeviceSpace> d;
    FillDeviceData(d);
    return d;
}

}  // namespace mesh
}  // namespace FElib
