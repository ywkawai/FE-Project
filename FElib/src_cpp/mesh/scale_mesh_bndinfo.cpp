#include "scale_mesh_bndinfo.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

#include "common/scale_const.hpp"

namespace FElib {
namespace mesh {

int BndTypeNameToID(const std::string& bnd_type_name)
{
    const std::string name = bnd_type_name.substr(0, bnd_type_name.find_last_not_of(' ') + 1);
    const std::pair<const char*, int> table[] = {
        {kBndTypeNospecName, kBndTypeNospecID}, {kBndTypePeriodicName, kBndTypePeriodicID},
        {kBndTypeSlipName, kBndTypeSlipID},     {kBndTypeNoslipName, kBndTypeNoslipID},
        {kBndTypeAdiabatName, kBndTypeAdiabatID}, {kBndTypeFixvalName, kBndTypeFixvalID}};
    for (const auto& e : table) {
        if (name == e.first) return e.second;
    }
    throw std::invalid_argument("BndTypeNameToID: " + name + " is not supported");
}

MeshBndInfo::MeshBndInfo(int list_size, std::string tag) : tag_(std::move(tag))
{
    if (list_size < 0) throw std::invalid_argument("MeshBndInfo: list_size must be >= 0");
    list_ = utility::DualArray<int>(list_size);
    val_ = utility::DualArray<Real>(list_size);
    std::fill_n(list_.HostData(), list_size, kBndTypeNospecID);
    std::fill_n(val_.HostData(), list_size, common::Const().UNDEF8);
    if (list_size > 0) {
        list_.UpdateDevice();
        val_.UpdateDevice();
    }
}

void MeshBndInfo::CheckRange(int is, int ie) const
{
    if (is < 0 || is > ie || ie > ListSize()) {
        throw std::invalid_argument("MeshBndInfo::Set: the range must satisfy 0 <= is <= ie <= ListSize()");
    }
}

void MeshBndInfo::Set(int is, int ie, int bnd_type_id)
{
    CheckRange(is, ie);
    std::fill(list_.HostData() + is, list_.HostData() + ie, bnd_type_id);
    if (ie > is) list_.UpdateDevice();
}

void MeshBndInfo::Set(int is, int ie, int bnd_type_id, Real val)
{
    Set(is, ie, bnd_type_id);
    std::fill(val_.HostData() + is, val_.HostData() + ie, val);
    if (ie > is) val_.UpdateDevice();
}

void MeshBndInfo::SetFacenodeList(const std::vector<int>& bnd_type_ids, HostView<const int, 2> VMapP, int Np_interior)
{
    const int NfpTot = VMapP.extent(0), Ne = VMapP.extent(1);
    std::vector<int> p_list, ke_list, type_list;
    for (int ke = 0; ke < Ne; ++ke) {
        for (int p = 0; p < NfpTot; ++p) {
            const int b = VMapP(p, ke) - Np_interior;
            if (b < 0) continue;
            if (b >= ListSize()) {
                throw std::invalid_argument("MeshBndInfo::SetFacenodeList: VMapP points beyond the boundary list");
            }
            const int btype = list_.HostData()[b];
            if (std::find(bnd_type_ids.begin(), bnd_type_ids.end(), btype) == bnd_type_ids.end()) continue;
            p_list.push_back(p);
            ke_list.push_back(ke);
            type_list.push_back(btype);
        }
    }

    const auto assign = [](utility::DualArray<int>& a, const std::vector<int>& v) {
        a = utility::DualArray<int>(v.size());
        std::copy(v.begin(), v.end(), a.HostData());
        if (!v.empty()) a.UpdateDevice();
    };
    assign(fnode_p_, p_list);
    assign(fnode_ke_, ke_list);
    assign(fnode_type_, type_list);
}

MeshBndInfoData<utility::DeviceSpace> MeshBndInfo::DeviceData() const
{
    MeshBndInfoData<utility::DeviceSpace> d;
    d.list_size = list_.size();
    d.fnode_num = fnode_p_.size();
    d.list = list_.DeviceView();
    d.val = val_.DeviceView();
    d.fnode_p = fnode_p_.DeviceView();
    d.fnode_ke = fnode_ke_.DeviceView();
    d.fnode_type = fnode_type_.DeviceView();
    return d;
}

}  // namespace mesh
}  // namespace FElib
