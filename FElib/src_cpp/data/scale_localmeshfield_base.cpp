#include "scale_localmeshfield_base.hpp"

#include <stdexcept>
#include <string>

namespace FElib {
namespace data {

LocalMeshFieldBase::LocalMeshFieldBase(const mesh::LocalMeshBase& lcmesh, LocalMeshFieldType data_type)
    : lcmesh_(&lcmesh), data_type_(data_type)
{
    switch (data_type) {
        case LocalMeshFieldType::kNodesVal:
            buf_ = utility::DualArray<Real>(np() * neA());
            break;
        case LocalMeshFieldType::kNodesFaceVal:
            buf_ = utility::DualArray<Real>(nfpTot() * ne());
            break;
        default:
            throw std::invalid_argument("LocalMeshField: unexpected data_type " +
                                        std::to_string(static_cast<int>(data_type)));
    }
}

void LocalMeshFieldBase::Require(LocalMeshFieldType t, const char* what) const
{
    if (data_type_ != t) throw std::logic_error(std::string("LocalMeshField: ") + what);
}

HostView<Real, 2> LocalMeshFieldBase::val()
{
    Require(LocalMeshFieldType::kNodesVal, "val() of a field of face nodes");
    return buf_.HostView<2>(np(), neA());
}

HostView<const Real, 2> LocalMeshFieldBase::val() const
{
    Require(LocalMeshFieldType::kNodesVal, "val() of a field of face nodes");
    return buf_.HostView<2>(np(), neA());
}

HostView<Real, 2> LocalMeshFieldBase::face_val()
{
    Require(LocalMeshFieldType::kNodesFaceVal, "face_val() of a field of all nodes");
    return buf_.HostView<2>(nfpTot(), ne());
}

HostView<const Real, 2> LocalMeshFieldBase::face_val() const
{
    Require(LocalMeshFieldType::kNodesFaceVal, "face_val() of a field of all nodes");
    return buf_.HostView<2>(nfpTot(), ne());
}

void LocalMeshFieldBase::UpdateDevice(utility::Queue q)
{
    if (buf_.size() > 0) buf_.UpdateDevice(q);
}

void LocalMeshFieldBase::UpdateHost(utility::Queue q)
{
    if (buf_.size() > 0) buf_.UpdateHost(q);
}

LocalMeshFieldData<utility::DeviceSpace> LocalMeshFieldBase::DeviceData() const
{
    LocalMeshFieldData<utility::DeviceSpace> d;
    d.Np = np();
    d.Ne = ne();
    d.NeA = neA();
    d.NfpTot = nfpTot();
    if (data_type_ == LocalMeshFieldType::kNodesVal) {
        d.val = buf_.DeviceView<2>(np(), neA());
    } else {
        d.face_val = buf_.DeviceView<2>(nfpTot(), ne());
    }
    return d;
}

}  // namespace data
}  // namespace FElib
