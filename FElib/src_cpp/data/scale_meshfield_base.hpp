/*
 * @par Description
 * A field on a computational mesh: a local mesh field for each local mesh of
 * the process. Ported from FElib/src/data/scale_meshfield_base.F90.
 *
 * Differences from Fortran (see data/PORTING_STATUS.md):
 *  - MeshField1D/2D/3D are one class template (aliases below). A field is
 *    created by its constructor (Fortran Init); it is movable (e.g. to be kept
 *    in a std::vector) but not copyable. The mesh is held by a non-owning
 *    pointer: it must outlive the field.
 *  - The local mesh index is 0-based (Local(n), n in [0, LocalMeshNum())).
 *  - hist_id and monitor_id start at -1 for every dimension (Fortran leaves
 *    monitor_id of MeshField2D/3D undefined). The names are not truncated
 *    (Fortran: character(len=H_SHORT)).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "mesh/scale_mesh_base1d.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "scale_localmeshfield_base.hpp"

namespace FElib {
namespace data {

//! Base class of the mesh fields of every dimension (Fortran MeshFieldBase).
class MeshFieldBase {
public:
    virtual ~MeshFieldBase() = default;

    const std::string& VarName() const noexcept { return varname_; }
    const std::string& Unit() const noexcept { return unit_; }
    //! IDs for the history output and the monitor (-1: not registered).
    int HistID() const noexcept { return hist_id_; }
    int MonitorID() const noexcept { return monitor_id_; }
    void SetHistID(int id) noexcept { hist_id_ = id; }
    void SetMonitorID(int id) noexcept { monitor_id_ = id; }

    virtual int LocalMeshNum() const noexcept = 0;
    //! Local mesh field of local mesh n (Fortran GetLocalMeshField).
    //! @throws std::out_of_range if n is not in [0, LocalMeshNum()).
    virtual LocalMeshFieldBase& LocalField(int n) = 0;
    virtual const LocalMeshFieldBase& LocalField(int n) const = 0;

    //! A new field (zero, of type kNodesVal) with the same unit on the same mesh.
    virtual std::unique_ptr<MeshFieldBase> NewOnSameMesh(const std::string& varname) const = 0;

    //! Copies every local array host -> device / device -> host.
    void UpdateDevice(utility::Queue q = utility::kQueueDefault);
    void UpdateHost(utility::Queue q = utility::kQueueDefault);

protected:
    MeshFieldBase(std::string varname, std::string unit) : varname_(std::move(varname)), unit_(std::move(unit)) {}
    MeshFieldBase(const MeshFieldBase&) = delete;
    MeshFieldBase& operator=(const MeshFieldBase&) = delete;
    MeshFieldBase(MeshFieldBase&&) = default;
    MeshFieldBase& operator=(MeshFieldBase&&) = default;

private:
    std::string varname_;
    std::string unit_;
    int hist_id_ = -1;
    int monitor_id_ = -1;
};

//! A field on a mesh of type MeshT whose local meshes are LocalMeshT
//! (Fortran MeshField1D/2D/3D).
template <typename MeshT, typename LocalMeshT>
class MeshField final : public MeshFieldBase {
public:
    using LocalField_t = LocalMeshField<LocalMeshT>;

    //! @param mesh mesh; must outlive the field.
    //! @throws std::invalid_argument for an unknown data_type.
    MeshField(std::string varname, std::string unit, const MeshT& mesh,
              LocalMeshFieldType data_type = LocalMeshFieldType::kNodesVal)
        : MeshFieldBase(std::move(varname), std::move(unit)), mesh_(&mesh)
    {
        const int nlocal = mesh.LocalMeshNum();
        local_.reserve(static_cast<std::size_t>(nlocal));
        for (int n = 0; n < nlocal; ++n) local_.emplace_back(mesh.LocalMesh(n), data_type);
    }

    const MeshT& Mesh() const noexcept { return *mesh_; }
    int LocalMeshNum() const noexcept override { return static_cast<int>(local_.size()); }

    //! Local mesh field n (Fortran local(n+1)).
    //! @throws std::out_of_range if n is not in [0, LocalMeshNum()).
    LocalField_t& Local(int n) { return local_.at(static_cast<std::size_t>(n)); }
    const LocalField_t& Local(int n) const { return local_.at(static_cast<std::size_t>(n)); }

    LocalMeshFieldBase& LocalField(int n) override { return Local(n); }
    const LocalMeshFieldBase& LocalField(int n) const override { return Local(n); }

    std::unique_ptr<MeshFieldBase> NewOnSameMesh(const std::string& varname) const override
    {
        return std::make_unique<MeshField>(varname, Unit(), *mesh_);
    }

private:
    const MeshT* mesh_ = nullptr;
    std::vector<LocalField_t> local_;
};

using MeshField1D = MeshField<mesh::MeshBase1D, mesh::LocalMesh1D>;
using MeshField2D = MeshField<mesh::MeshBase2D, mesh::LocalMesh2D>;
using MeshField3D = MeshField<mesh::MeshBase3D, mesh::LocalMesh3D>;

}  // namespace data
}  // namespace FElib
