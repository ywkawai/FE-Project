/*
 * @par Description
 * Field data on a local mesh. Ported from FElib/src/data/scale_localmeshfield_base.F90.
 *
 * A local mesh field holds either the values at all the nodes of the local
 * mesh including the halo, val(Np, NeA), or the values at the face nodes,
 * face_val(NfpTot, Ne), as a utility::DualArray (host + device).
 *
 * Differences from Fortran (see data/PORTING_STATUS.md):
 *  - LocalMeshField1D/2D/3D are one class template (aliases below); the
 *    local mesh is held by a non-owning pointer (it must outlive the field).
 *  - The arrays are zero-filled on the host and the device (left undefined in Fortran).
 *  - Asking for the array of the other data type throws std::logic_error
 *    (in Fortran it is simply not allocated).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "element/scale_element_base.hpp"
#include "mesh/scale_localmesh_1d.hpp"
#include "mesh/scale_localmesh_2d.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "mesh/scale_localmesh_base.hpp"
#include "utility/device.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace data {

using element::Real;
using utility::HostView;

//! Data type of a local mesh field (Fortran LOCAL_MESHFIELD_TYPE_*).
enum class LocalMeshFieldType {
    kNodesVal = 1,      //< val(Np, NeA): all the nodes, including the halo
    kNodesFaceVal = 2,  //< face_val(NfpTot, Ne): the face nodes
};

//! Sizes and the device array of a local mesh field. Trivially copyable:
//! capture by value in kernels. Only the array of the field's data type is set
//! (the other one has zero extents).
template <typename MemSpace>
struct LocalMeshFieldData {
    std::size_t Np = 0, Ne = 0, NeA = 0, NfpTot = 0;
    utility::View<Real, 2, MemSpace> val;       //< (Np, NeA)
    utility::View<Real, 2, MemSpace> face_val;  //< (NfpTot, Ne)
};

class LocalMeshFieldBase {
public:
    virtual ~LocalMeshFieldBase() = default;

    LocalMeshFieldType DataType() const noexcept { return data_type_; }
    //! The local mesh, as its base class.
    const mesh::LocalMeshBase& LcMeshBase() const noexcept { return *lcmesh_; }

    //! Values at all the nodes including the halo (Np, NeA).
    //! @throws std::logic_error unless DataType() is kNodesVal.
    HostView<Real, 2> val();
    HostView<const Real, 2> val() const;
    //! Values at the face nodes (NfpTot, Ne).
    //! @throws std::logic_error unless DataType() is kNodesFaceVal.
    HostView<Real, 2> face_val();
    HostView<const Real, 2> face_val() const;

    //! Copies the array host -> device / device -> host (waits on queue q).
    void UpdateDevice(utility::Queue q = utility::kQueueDefault);
    void UpdateHost(utility::Queue q = utility::kQueueDefault);

    //! Sizes and the device array (writable by kernels).
    LocalMeshFieldData<utility::DeviceSpace> DeviceData() const;
    //! DeviceData().val: the device array (Np, NeA) of a kNodesVal field.
    utility::View<Real, 2, utility::DeviceSpace> DeviceVal() const { return DeviceData().val; }

protected:
    LocalMeshFieldBase(const mesh::LocalMeshBase& lcmesh, LocalMeshFieldType data_type);
    LocalMeshFieldBase(const LocalMeshFieldBase&) = delete;
    LocalMeshFieldBase& operator=(const LocalMeshFieldBase&) = delete;
    LocalMeshFieldBase(LocalMeshFieldBase&&) = default;
    LocalMeshFieldBase& operator=(LocalMeshFieldBase&&) = default;

private:
    std::size_t np() const { return static_cast<std::size_t>(lcmesh_->RefElem().Np()); }
    std::size_t ne() const { return static_cast<std::size_t>(lcmesh_->Ne()); }
    std::size_t neA() const { return static_cast<std::size_t>(lcmesh_->NeA()); }
    std::size_t nfpTot() const { return static_cast<std::size_t>(lcmesh_->RefElem().NfpTot()); }
    void Require(LocalMeshFieldType t, const char* what) const;

    const mesh::LocalMeshBase* lcmesh_ = nullptr;
    LocalMeshFieldType data_type_ = LocalMeshFieldType::kNodesVal;
    utility::DualArray<Real> buf_;  //< val or face_val, by data_type_
};

//! A field on a local mesh of type LocalMeshT (Fortran LocalMeshField1D/2D/3D).
template <typename LocalMeshT>
class LocalMeshField final : public LocalMeshFieldBase {
public:
    //! @param lcmesh local mesh; must outlive the field.
    //! @throws std::invalid_argument for an unknown data_type.
    explicit LocalMeshField(const LocalMeshT& lcmesh, LocalMeshFieldType data_type = LocalMeshFieldType::kNodesVal)
        : LocalMeshFieldBase(lcmesh, data_type), lcmesh_t_(&lcmesh)
    {
    }

    //! The local mesh (Fortran mesh).
    const LocalMeshT& Mesh() const noexcept { return *lcmesh_t_; }

private:
    const LocalMeshT* lcmesh_t_ = nullptr;
};

using LocalMeshField1D = LocalMeshField<mesh::LocalMesh1D>;
using LocalMeshField2D = LocalMeshField<mesh::LocalMesh2D>;
using LocalMeshField3D = LocalMeshField<mesh::LocalMesh3D>;

}  // namespace data
}  // namespace FElib
