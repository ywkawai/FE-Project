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
 * As in Fortran, the X dimension has the size of the global mesh (NeG * Np) in
 * the file of each process, and the nodes of the local meshes of the process
 * are written from its beginning (the rest is 0; FElib Fortran leaves it
 * undefined): the files are meant for one process.
 *
 * Only the 1D mesh (MeshBase1D) is supported yet; 2D and 3D follow the same
 * pattern (set_dim_axis2D / 3D of the Fortran module).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base1d.hpp"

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

    FileHistoryMeshField(const FileHistoryMeshField&) = delete;
    FileHistoryMeshField& operator=(const FileHistoryMeshField&) = delete;

    //! Register a history item (FILE_HISTORY_reg).
    //! @param dim_type dimension type, e.g. "X" (with the postfix of the mesh, if any).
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

    //! FILE_HISTORY_Set_NowDate with the current time of the time manager
    //! (call it after TimeManagerAdvance).
    static void SetNowDate();
    //! FILE_HISTORY_write: write the items put at this step.
    static void Write();
    //! FILE_HISTORY_finalize: close the files. Call it once at the end.
    static void Finalize();

    //! Size of the buffer of a field (the number of nodes of the X dimension).
    std::size_t BufSize() const noexcept { return buf_size_; }

private:
    const mesh::MeshBase1D* mesh1D_ = nullptr;
    std::string postfix_;
    std::size_t buf_size_ = 0;

    static int comp_num_;
};

}  // namespace file
}  // namespace FElib
