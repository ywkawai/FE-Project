/*
 * @par Description
 * Boundary information of a computational domain: a boundary type (and a
 * value) for each boundary (halo) node of a local mesh. Ported from
 * FElib/src/mesh/scale_mesh_bndinfo.F90.
 *
 * Differences from Fortran (see mesh/PORTING_STATUS.md):
 *  - Indices are 0-based, and the ranges of Set are half-open [is, ie)
 *    (Fortran: is:ie, 1-based and inclusive). fnode_p is a face node index in
 *    [0, NfpTot) and fnode_ke an element index in [0, Ne).
 *  - The object is set up by its constructor (Fortran Init); the arrays are
 *    utility::DualArrays (the Fortran ones are on the device with OpenACC too).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "element/scale_element_base.hpp"
#include "utility/device.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace mesh {

using element::Real;
using utility::HostView;

//! Boundary type IDs and names (Fortran BND_TYPE_*_ID / BND_TYPE_*_NAME).
constexpr int kBndTypeNospecID = 0;
constexpr int kBndTypePeriodicID = 1;
constexpr int kBndTypeSlipID = 2;
constexpr int kBndTypeNoslipID = 3;
constexpr int kBndTypeAdiabatID = 4;
constexpr int kBndTypeFixvalID = 5;
constexpr const char* kBndTypeNospecName = "NONSPEC";
constexpr const char* kBndTypePeriodicName = "PERIODIC";
constexpr const char* kBndTypeSlipName = "SLIP";
constexpr const char* kBndTypeNoslipName = "NOSLIP";
constexpr const char* kBndTypeAdiabatName = "ADIABATIC";
constexpr const char* kBndTypeFixvalName = "FIXVAL";

//! ID of a boundary type name (trailing blanks are ignored, as Fortran's trim).
//! @throws std::invalid_argument for an unknown name.
int BndTypeNameToID(const std::string& bnd_type_name);

//! Sizes and arrays of a MeshBndInfo, as views in memory space MemSpace.
template <typename MemSpace>
struct MeshBndInfoData {
    std::size_t list_size = 0;
    std::size_t fnode_num = 0;
    utility::View<const int, 1, MemSpace> list;        //!< (list_size)
    utility::View<const Real, 1, MemSpace> val;        //!< (list_size)
    utility::View<const int, 1, MemSpace> fnode_p;     //!< (fnode_num)
    utility::View<const int, 1, MemSpace> fnode_ke;    //!< (fnode_num)
    utility::View<const int, 1, MemSpace> fnode_type;  //!< (fnode_num)
};

class MeshBndInfo {
public:
    //! list_size boundary nodes, all of type NONSPEC with value UNDEF8.
    //! @throws std::invalid_argument if list_size < 0.
    explicit MeshBndInfo(int list_size, std::string tag = "");
    MeshBndInfo(const MeshBndInfo&) = delete;
    MeshBndInfo& operator=(const MeshBndInfo&) = delete;
    MeshBndInfo(MeshBndInfo&&) = default;
    MeshBndInfo& operator=(MeshBndInfo&&) = default;

    int ListSize() const noexcept { return static_cast<int>(list_.size()); }
    const std::string& Tag() const noexcept { return tag_; }

    //! Boundary type of each boundary node (list_size).
    HostView<const int, 1> list() const { return list_.HostView(); }
    //! Value of each boundary node (list_size), e.g. for FIXVAL.
    HostView<const Real, 1> val() const { return val_.HostView(); }

    //! Sets the type (and the value) of the boundary nodes [is, ie); copies them to the device.
    //! @throws std::invalid_argument unless 0 <= is <= ie <= ListSize(), or for an unknown name.
    void Set(int is, int ie, int bnd_type_id);
    void Set(int is, int ie, int bnd_type_id, Real val);
    void Set(int is, int ie, const std::string& bnd_type_name) { Set(is, ie, BndTypeNameToID(bnd_type_name)); }
    void Set(int is, int ie, const std::string& bnd_type_name, Real val)
    {
        Set(is, ie, BndTypeNameToID(bnd_type_name), val);
    }

    //! Makes the list of the face nodes whose boundary type is one of
    //! bnd_type_ids (Fortran Set_facenode_list). Face node fp of element ke is
    //! on the boundary when b = VMapP(fp, ke) - Np_interior >= 0; its type is list(b).
    //! The face nodes come in the order of (ke, fp), fp fastest. Copies the list to the device.
    //! @param VMapP (NfpTot, Ne). @param Np_interior Np * Ne.
    //! @throws std::invalid_argument if a boundary index b is not in [0, ListSize()).
    void SetFacenodeList(const std::vector<int>& bnd_type_ids, HostView<const int, 2> VMapP, int Np_interior);

    int FnodeNum() const noexcept { return static_cast<int>(fnode_p_.size()); }
    HostView<const int, 1> fnode_p() const { return fnode_p_.HostView(); }
    HostView<const int, 1> fnode_ke() const { return fnode_ke_.HostView(); }
    HostView<const int, 1> fnode_type() const { return fnode_type_.HostView(); }

    //! Sizes and device views of the arrays.
    MeshBndInfoData<utility::DeviceSpace> DeviceData() const;

private:
    void CheckRange(int is, int ie) const;

    std::string tag_;
    utility::DualArray<int> list_;
    utility::DualArray<Real> val_;
    utility::DualArray<int> fnode_p_, fnode_ke_, fnode_type_;
};

}  // namespace mesh
}  // namespace FElib
