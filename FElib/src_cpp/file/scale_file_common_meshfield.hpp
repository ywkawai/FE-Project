/*
 * @par Description
 * The layout of mesh fields in files (C++ version of the parts of
 * FElib/src/file/scale_file_common_meshfield.F90), shared by the history output (scale_file_history_meshfield) and
 * the netCDF files of mesh fields (scale_file_base_meshfield):
 *  - the dimensions of each dimension type of a mesh (File_common_meshfield_get_dims*),
 *  - the axes (File_common_meshfield_get_axis*),
 *  - the copy of a field into a buffer on the grid of the file
 *    (File_common_meshfield_put_field*_cartesbuf) and back
 *    (File_common_meshfield_set_cartesbuf_field*, also for one local mesh).
 *
 * The sizes of the dimensions are those of FElib Fortran:
 *  - 1D: the X dimension has the size of the global mesh (NeG * Np), and the
 *    nodes of the local meshes of the process are put from its beginning
 *    (the rest is 0): the 1D files are meant for one process.
 *  - 2D rectangular mesh: the dimensions cover the local meshes of the process
 *    only (sum of NeX * Nfp over the columns of local meshes, likewise in y).
 *    The local meshes of a process must form a rectangle of tiles (always
 *    the case with one local mesh per process); FElib Fortran only writes a
 *    warning when the mesh is generated.
 *  - 3D box mesh: likewise in x and y, and the whole column in z.
 *  - Cubed sphere: likewise on each panel; the panels of the process are stacked
 *    in y in 2D and in z in 3D, and the axis is shifted by the extent of a
 *    panel (PI/2; the depth of the domain) times the panel ID. In 3D, the
 *    dimensions X and Y are those of one panel. If the file has several panels, the
 *    2D fields of the horizontal plane are on X and an additional dimension y_stacked, in which
 *    the panels are stacked, as in the files of the 2D mesh.
 * If the data of all processes are aggregated to a file, FileDimInfo has the size of the global mesh and the position of
 * the process in it. On the cubed sphere, all the panels are stacked, as in the file of a process with all the panels.
 * The buffers are column-major (x fastest), in host memory. The uniform grid
 * (force_uniform_grid) is not ported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base1d.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace file {

using element::Real;

//! A dimension type in a file (Fortran FILE_common_meshfield_diminfo). The
//! names have the postfix of the mesh.
struct FileDimInfo {
    std::string type;                        //!< name of the dimension type (e.g. "XYZ"; "XY" for XYT in 3D)
    int ndim = 0;                            //!< number of the dimensions
    std::array<std::string, 3> dims;         //!< names of the dimensions (ndim)
    std::string name, desc, unit;            //!< of the MeshDimInfo of the dimension type
    std::array<int, 3> count{1, 1, 1};       //!< sizes of the dimensions (ndim)
    std::size_t size = 1;                    //!< product of count
    std::array<int, 3> gsize{0, 0, 0};       //!< sizes in the file aggregated over the processes (0: not supported)
    std::array<int, 3> start{1, 1, 1};       //!< start indices (from 1) of the process in the aggregated file
    std::array<bool, 3> positive_down{};     //!< positive downward (the Z dimension type of a 3D mesh)
};

//! The layout of the fields of a mesh in a file: dimensions, axes and buffers.
class MeshFieldFileLayout {
public:
    //! @param dim_name_postfix appended to the names of the dimensions and of
    //!        the dimension types (for several meshes in the same files).
    //! @param aggregate whether the data of all processes are aggregated to a file.
    //! @throws std::invalid_argument if aggregate with several processes in 1D (not supported).
    MeshFieldFileLayout(const mesh::MeshBase1D& mesh, const std::string& dim_name_postfix, bool aggregate = false);
    //! @throws std::invalid_argument if the local meshes of the process do not
    //!         form a rectangle of tiles (the same one on each of their panels).
    MeshFieldFileLayout(const mesh::MeshBase2D& mesh, const std::string& dim_name_postfix, bool aggregate = false);
    //! For a 3D mesh, the 2D fields of its horizontal plane (Mesh2D()) are
    //! also on the X and Y dimensions (X and y_stacked with several panels in the file).
    //! @throws std::invalid_argument if the local meshes of the process do not
    //!         form a rectangle of tiles (the same one on each of their panels).
    MeshFieldFileLayout(const mesh::MeshBase3D& mesh, const std::string& dim_name_postfix, bool aggregate = false);

    //! Number of the dimensions of the mesh (1, 2 or 3).
    int NDim() const noexcept { return ndim_; }
    const std::string& Postfix() const noexcept { return postfix_; }
    //! Whether the data of all processes are aggregated to a file.
    bool Aggregate() const noexcept { return aggregate_; }
    //! Sizes of the X, Y (and Z) dimensions in the file (1 for the missing ones).
    const std::array<std::size_t, 3>& DimsSize() const noexcept { return dims_size_; }
    //! Size of a buffer of a field of the mesh (the product of DimsSize()).
    std::size_t BufSize() const noexcept { return dims_size_[0] * dims_size_[1] * dims_size_[2]; }
    //! Sizes of a buffer of a 2D field (also of the horizontal plane of a 3D mesh).
    std::array<std::size_t, 2> Dims2DSize() const noexcept
    {
        return layout2D_ ? layout2D_->Dims2DSize() : std::array<std::size_t, 2>{dims_size_[0], dims_size_[1]};
    }
    //! Whether the 2D fields of the horizontal plane of the 3D mesh have the dimension y_stacked.
    bool HasStackedY() const noexcept { return layout2D_ != nullptr; }
    //! The dimension y_stacked and its axis (only if HasStackedY()).
    const FileDimInfo& StackedYInfo() const { return y_stacked_info_; }
    const std::vector<double>& StackedYAxis() const { return layout2D_->Axis(1); }
    //! The dimension types, indexed by the dimension type IDs of the mesh
    //! (MeshBase1D/2D/3D::kDimTypeID_*); the first NDim() are X, Y, Z.
    const std::vector<FileDimInfo>& DimsInfo() const noexcept { return dimsinfo_; }
    //! The axis of dimension d (0: x, 1: y, 2: z; d < NDim()): the positions
    //! of the nodes along it (File_common_meshfield_get_axis*).
    const std::vector<double>& Axis(int d) const { return axis_.at(d); }

    //! The start index (from 1) to write the axis of dimension d, or y_stacked
    //! (File_common_meshfield_get_axis_start). In the aggregated file, each part of an axis is written only by the
    //! process at the start of the other dimensions; negative if this process does not write the axis.
    int AxisStart(int d) const;
    int StackedYAxisStart() const;

    const mesh::MeshBase1D* Mesh1D() const noexcept { return mesh1D_; }
    //! The 2D mesh, or the horizontal plane of the 3D mesh.
    const mesh::MeshBase2D* Mesh2D() const noexcept { return mesh2D_; }
    const mesh::MeshBase3D* Mesh3D() const noexcept { return mesh3D_; }

    //! Copy the host values of a field of this mesh into buf
    //! (File_common_meshfield_put_field*_cartesbuf without the uniform grid).
    //! buf has DimsSize()[0] (1D), Dims2DSize()[0]*[1] (2D, also for the horizontal plane
    //! of a 3D mesh) or BufSize() (3D) elements; the nodes outside the local
    //! meshes of the process (1D) are set to 0.
    //! @throws std::invalid_argument if the field is not on this mesh.
    void PutField(const data::MeshField1D& field, double* buf) const;
    void PutField(const data::MeshField2D& field, double* buf) const;
    void PutField(const data::MeshField3D& field, double* buf) const;

    //! Set the host values of a field of this mesh from buf (the reverse of
    //! PutField; File_common_meshfield_set_cartesbuf_field*). The halo is not set.
    //! @throws std::invalid_argument as PutField.
    void SetField(const double* buf, data::MeshField1D& field) const;
    void SetField(const double* buf, data::MeshField2D& field) const;
    void SetField(const double* buf, data::MeshField3D& field) const;

    //! Set the values val(Np, NeA) of the elements of a local mesh from a
    //! buffer of the grid of a file, whose node (0, 0, 0) of the local mesh is
    //! at (i0_s, j0_s, k0_s) (File_common_meshfield_set_cartesbuf_field*D_local).
    //! @param nx, ny sizes of the first dimensions of buf.
    static void SetLocal(const mesh::LocalMesh1D& lc, const double* buf, std::size_t i0_s,
                         utility::HostView<Real, 2> val);
    static void SetLocal(const mesh::LocalMesh2D& lc, const double* buf, std::size_t nx, std::size_t i0_s,
                         std::size_t j0_s, utility::HostView<Real, 2> val);
    static void SetLocal(const mesh::LocalMesh3D& lc, const double* buf, std::size_t nx, std::size_t ny,
                         std::size_t i0_s, std::size_t j0_s, std::size_t k0_s, utility::HostView<Real, 2> val);

private:
    //! The local meshes of the process arranged on the grid of the file
    //! (Fortran rcdomIJ2LCMeshID, rcdomIJP2LCMeshID, ...): lcid[i + (j + k*nj)*ni]
    //! is the local mesh at column i, row j and level k; xs[i] / ys[j] / zs[k]
    //! are their offsets in the dimensions of the file. The panels are on
    //! successive rows in 2D, on successive levels in 3D.
    struct LocalGrid {
        int ni = 0, nj = 0, nk = 1;
        std::vector<int> lcid;
        std::vector<std::size_t> xs, ys, zs;
        int At(int i, int j, int k = 0) const { return lcid[i + (j + k * nj) * ni]; }
    };

    const mesh::MeshBase1D* mesh1D_ = nullptr;
    const mesh::MeshBase2D* mesh2D_ = nullptr;     //!< also the horizontal plane of mesh3D_
    const mesh::MeshBase3D* mesh3D_ = nullptr;
    std::string postfix_;
    int ndim_ = 0;
    bool aggregate_ = false;
    std::array<std::size_t, 3> dims_size_{1, 1, 1};
    std::array<std::size_t, 3> dims_gsize_{0, 0, 0}, dims_start_{0, 0, 0};  //!< in the aggregated file (from 0)
    std::vector<FileDimInfo> dimsinfo_;
    std::vector<std::vector<double>> axis_;
    LocalGrid grid_;
    //! The layout of the horizontal plane of a 3D mesh, if the file has several panels.
    std::shared_ptr<const MeshFieldFileLayout> layout2D_;
    FileDimInfo y_stacked_info_;

    //! Arrange the local meshes of the 2D mesh (or of the horizontal plane of
    //! the 3D mesh: local mesh n of the 3D mesh is on the tile of local mesh n
    //! of the 2D mesh) on their tiles, and set grid_ (but zs), dims_size_[0..1],
    //! dims_gsize_[0..1] and dims_start_[0..1].
    void ArrangeLocalMeshes(const mesh::MeshBase2D& mesh);
    //! Set the offsets of the levels grid_.zs, and dims_size_[2], dims_gsize_[2] and dims_start_[2].
    void SetZSizes(const mesh::MeshBase3D& mesh, bool is_cubedsphere);
    //! Set dimsinfo_ (File_common_meshfield_get_dims2D/3D).
    void SetDimsInfo2D(const mesh::MeshBase2D& mesh);
    void SetDimsInfo3D(const mesh::MeshBase3D& mesh, bool is_cubedsphere);
    //! Set layout2D_ and y_stacked_info_, and put the 2D fields of the 3D mesh on the dimension y_stacked.
    void SetStackedY(const mesh::MeshBase3D& mesh);
    //! Set axis_, the positions of the nodes along x, y (and z) (File_common_meshfield_get_axis2D/3D).
    void SetAxes2D(const mesh::MeshBase2D& mesh);
    void SetAxes3D(const mesh::MeshBase3D& mesh);
    //! Fortran set_dimension: the dimension type of the ID id, of the type
    //! type, along the axes (0: x, 1: y, 2: z), whose MeshDimInfo are xyz.
    void SetDimension(int id, const mesh::MeshDimInfo& di, const std::string& type, const std::vector<int>& axes,
                      const std::array<const mesh::MeshDimInfo*, 3>& xyz, bool positive_down = false);
};

}  // namespace file
}  // namespace FElib
