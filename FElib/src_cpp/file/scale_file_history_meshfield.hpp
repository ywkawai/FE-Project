/*
 * @par Description
 * History output of mesh fields (C++ version of FElib/src/file/scale_file_history_meshfield.F90).
 *
 * As in Fortran, the files are written by the SCALE library (scale_file_history),
 * through the C binding FElib/src/file/scale_cbind_file_history.F90; this layer
 * computes, from the mesh, the dimensions, the axes and the buffers of the
 * fields, so that the files are the same as those of the Fortran programs. The
 * items, the intervals and the file names are those of PARAM_FILE_HISTORY and
 * HISTORY_ITEM in the configuration file (read by the SCALE library).
 *
 * Usage (after ScaleSetup, CalendarSetup and TimeManagerInit):
 *   FileHistoryMeshField hist(mesh);                 // dimensions and axes; sets up FILE_HISTORY
 *   const int id = FileHistoryMeshField::Reg(q.VarName(), "q", q.Unit(), "X");
 *   ...  each step: TimeManagerAdvance(); FileHistoryMeshField::SetNowDate();
 *   hist.Put(id, q);                                 // copied to the host if it is to be output
 *   FileHistoryMeshField::Write();
 *   ...  at the end: FileHistoryMeshField::Finalize();
 *
 * These functions call Fortran: a program that uses them must also link
 * libScaleFECore (FElib Fortran) and the SCALE library, as for
 * common/scale_cbind_scalelib.hpp.
 *
 * The sizes of the dimensions are those of FElib Fortran
 * (File_common_meshfield_get_dims1D/2D/3D):
 *  - 1D: the X dimension has the size of the global mesh (NeG * Np) in the
 *    file of each process, and the nodes of the local meshes of the process
 *    are written from its beginning (the rest is 0; FElib Fortran leaves it
 *    undefined): the 1D files are meant for one process.
 *  - 2D (MeshRectDom2D): the dimensions cover the local meshes of the process
 *    only (sum of NeX * Nfp over the columns of local meshes, likewise in y):
 *    each process writes its own part of the domain into its own file.
 *    The local meshes of a process must form a rectangle of tiles (always
 *    the case with one local mesh per process); FElib Fortran
 *    (rcdomIJ2LCMeshID) assumes it without checking it, and puts the fields
 *    of more than one row of local meshes at wrong places.
 *  - 3D (MeshCubeDom3D): likewise in x and y (the tiles of the local meshes),
 *    and the whole column in z (the domain is not split vertically). The 2D
 *    fields of the horizontal plane (MeshCubeDom3D::MeshRect2D) can also be
 *    put, with the dimension types XY of the 3D mesh (FILE_HISTORY_meshfield_put2D).
 *    FElib Fortran (File_common_meshfield_get_axis3D) writes the axes beyond
 *    their ends with more than one local mesh per process.
 *
 * The cubed sphere, the uniform grid (force_uniform_grid) of Fortran and the
 * restart files are not ported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base1d.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"

namespace FElib {
namespace file {

using element::Real;

//! A mesh registered for the history output (Fortran: FileHistoryMeshFieldComp).
//! The first one also sets up FILE_HISTORY (FILE_HISTORY_meshfield_setup with
//! the first component).
class FileHistoryMeshField {
public:
    //! Set the dimensions and the axis of a 1D mesh (Fortran set_dim_axis1D).
    //! @param dim_name_postfix appended to the names of the dimensions and of
    //!        the dimension types (for several meshes in the same files).
    explicit FileHistoryMeshField(const mesh::MeshBase1D& mesh, const std::string& dim_name_postfix = "");
    //! Set the dimensions (X, Y, XY, XYT) and the axes (x, y) of a 2D
    //! rectangular mesh (Fortran set_dim_axis2D).
    //! @throws std::invalid_argument if the local meshes of the process do not
    //!         form a rectangle of tiles.
    explicit FileHistoryMeshField(const mesh::MeshRectDom2D& mesh, const std::string& dim_name_postfix = "");
    //! Set the dimensions (X, Y, Z, ZT, XY, XYZ, XYZT; the XYT of Fortran is
    //! of the type XY) and the axes (x, y, z) of a 3D box mesh (Fortran set_dim_axis3D).
    //! @throws std::invalid_argument if the local meshes of the process do not
    //!         form a rectangle of tiles.
    explicit FileHistoryMeshField(const mesh::MeshCubeDom3D& mesh, const std::string& dim_name_postfix = "");

    FileHistoryMeshField(const FileHistoryMeshField&) = delete;
    FileHistoryMeshField& operator=(const FileHistoryMeshField&) = delete;

    //! Register a history item (FILE_HISTORY_reg).
    //! @param dim_type dimension type, e.g. "X" or "XY" (with the postfix of the mesh, if any).
    //! @return the ID of the item (passed to Put).
    static int Reg(const std::string& name, const std::string& desc, const std::string& unit,
                   const std::string& dim_type);

    //! Whether the item is to be output at this step (FILE_HISTORY_query).
    static bool Query(int hstid);

    //! Put a field of this mesh to the item (FILE_HISTORY_meshfield_put1D):
    //! if it is to be output at this step, the field is copied to the host and
    //! arranged element by element (the nodes of each element in order).
    //! @throws std::invalid_argument if the field is not on this mesh.
    void Put(int hstid, const data::MeshField1D& field) const;
    //! Put a field of this mesh to the item (FILE_HISTORY_meshfield_put2D):
    //! the nodes of each element are placed on the (x, y) grid of the file
    //! (File_common_meshfield_put_field2D_cartesbuf without the uniform grid).
    //! For a 3D mesh, the field is on its horizontal plane (MeshRect2D()).
    //! @throws std::invalid_argument if the field is not on this mesh.
    void Put(int hstid, const data::MeshField2D& field) const;
    //! Put a field of this 3D mesh to the item (FILE_HISTORY_meshfield_put3D):
    //! the nodes of each element are placed on the (x, y, z) grid of the file
    //! (File_common_meshfield_put_field3D_cartesbuf without the uniform grid).
    //! @throws std::invalid_argument if the field is not on this mesh.
    void Put(int hstid, const data::MeshField3D& field) const;

    //! FILE_HISTORY_Set_NowDate with the current time of the time manager
    //! (call it after TimeManagerAdvance).
    static void SetNowDate();
    //! FILE_HISTORY_write: write the items put at this step.
    static void Write();
    //! FILE_HISTORY_finalize: close the files. Call it once at the end.
    static void Finalize();

    //! Number of the dimensions of the mesh (1, 2 or 3).
    int NDim() const noexcept { return ndim_; }
    //! Sizes of the X, Y (and Z) dimensions in the file (1 for the missing ones).
    const std::array<std::size_t, 3>& DimsSize() const noexcept { return dims_size_; }
    //! Size of the buffer of a field of the mesh (the product of DimsSize()).
    std::size_t BufSize() const noexcept { return dims_size_[0] * dims_size_[1] * dims_size_[2]; }

private:
    //! The local meshes of the process arranged on the rectangle of their
    //! tiles (Fortran rcdomIJ2LCMeshID): lcid[i + j*ni] is the local mesh at
    //! column i and row j; xs[i] / ys[j] are the offsets of the column / row
    //! in the dimensions of the file.
    struct LocalGrid {
        int ni = 0, nj = 0;
        std::vector<int> lcid;
        std::vector<std::size_t> xs, ys;
    };

    const mesh::MeshBase1D* mesh1D_ = nullptr;
    const mesh::MeshRectDom2D* mesh2D_ = nullptr;  //< also the horizontal plane of mesh3D_
    const mesh::MeshCubeDom3D* mesh3D_ = nullptr;
    std::string postfix_;
    int ndim_ = 0;
    std::array<std::size_t, 3> dims_size_{1, 1, 1};
    LocalGrid grid_;

    //! Arrange the local meshes of the 2D mesh (or of the horizontal plane of
    //! the 3D mesh: local mesh n of the 3D mesh is on the tile of local mesh n
    //! of the 2D mesh) on their tiles, and set grid_ and dims_size_[0..1].
    void ArrangeLocalMeshes(const mesh::MeshRectDom2D& mesh);

    //! Fortran FILE_HISTORY_meshfield_setup for the first component.
    static void SetupIfFirst();

    static int comp_num_;
};

}  // namespace file
}  // namespace FElib
