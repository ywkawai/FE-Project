/*
 * @par Description
 * Restart files of mesh fields (C++ version of
 * FElib/src/file/scale_file_restart_meshfield.F90).
 *
 * The files are those of FElib Fortran: FileBaseMeshField
 * (file/scale_file_base_meshfield.hpp) writes and reads them.
 *
 * Fortran keeps the main restart file in module variables (restart_file,
 * file_main and the flags is_file_main_*). In C++ it is an explicit object,
 * FileRestartMeshField, made by the driver (FILE_restart_meshfield_setup: it
 * reads PARAM_RESTART) and destroyed at the end (FILE_restart_meshfield_finalize).
 * Each component (e.g. the atmosphere, the ocean) has a
 * FileRestartMeshFieldComponent, made in one of two ways, as in Fortran:
 *   - Init1: registered to the main file; its data are written to it and read
 *     from it with the settings of PARAM_RESTART. The first component
 *     registered is the main component of the file.
 *   - Init2: with its own file and its own settings (basenames, title, data type).
 * The methods and the order of the calls are those of Fortran; e.g. in a driver,
 *   file::FileRestartMeshField restart(conf_file, proc.myrank);       // setup
 *   file::FileRestartMeshFieldComponent atm(restart, "ATMOS", nvar, mesh3D);   // Init1
 *   // reading
 *   atm.Open();  atm.ReadVar(MeshBase3D::kDimTypeID_XYZ, "DDENS", ddens);  atm.Close();
 *   // writing (if restart.FlagOutput()): for all the components, Create and
 *   // DefVar, then EndDef and WriteVar, then Close
 *   atm.Create();  atm.DefVar(ddens, "density deviation", 0, MeshBase3D::kDimTypeID_XYZ);
 *   atm.EndDef();  atm.WriteVar(0, ddens);
 *   atm.Close();
 * The file names have the time label of the current time (YYYYMMDD-hhmmss.sss,
 * TIME_gettimelabel) if IN/OUT_POSTFIX_TIMELABEL, and the time of the written
 * data is the current time (TIME_NOWDAYSEC): the time manager of the C binding
 * (common/scale_cbind_scalelib.hpp) must have been initialized.
 *
 * A component registered to the main file keeps a pointer to it: the main
 * file must outlive its components. Only 2D and 3D meshes are supported
 * (Fortran writes and reads only 2D and 3D fields). The indices of the variables (vid)
 * are 0-based (Fortran: from 1).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <optional>
#include <string>

#include "data/scale_meshfield_base.hpp"
#include "file/scale_file_base_meshfield.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace file {

//! The settings of a restart file (Fortran: the members of FILE_restart_meshfield;
//! for the main file, PARAM_RESTART).
struct RestartFileInfo {
    bool flag_output = false;            //!< whether the restart files are written (main file only)
    std::string in_basename;             //!< basename of the input file
    bool in_aggregate = false;           //!< whether the data of all processes are in one input file (PnetCDF)
    bool in_postfix_timelabel = false;   //!< whether the time label is added to in_basename
    std::string out_basename;            //!< basename of the output file (none if empty)
    bool out_aggregate = false;          //!< whether the data of all processes are aggregated to one output file (PnetCDF)
    bool out_postfix_timelabel = true;   //!< whether the time label is added to out_basename
    std::string out_title;               //!< title of the output file
    std::string out_dtype = "DEFAULT";   //!< data type of the output (DEFAULT, REAL4 or REAL8)
};

class FileRestartMeshFieldComponent;

//! The main restart file (Fortran: restart_file and file_main of the module).
class FileRestartMeshField {
public:
    //! FILE_restart_meshfield_setup: reads PARAM_RESTART of conf_file (and logs it).
    //! @param myrank the rank of this process (the files are basename.peNNNNNN.nc)
    //! @throws common::NamelistError if PARAM_RESTART cannot be read
    FileRestartMeshField(const std::string& conf_file, int myrank);
    //! The same with the given settings (no namelist).
    FileRestartMeshField(const RestartFileInfo& info, int myrank);
    //! FILE_restart_meshfield_finalize: closes the main file if it is open.
    ~FileRestartMeshField();

    FileRestartMeshField(const FileRestartMeshField&) = delete;
    FileRestartMeshField& operator=(const FileRestartMeshField&) = delete;

    const RestartFileInfo& Info() const noexcept { return info_; }
    bool FlagOutput() const noexcept { return info_.flag_output; }
    int MyRank() const noexcept { return myrank_; }
    //! The file object of the main file (null before the first component is registered).
    const FileBaseMeshField* File() const noexcept { return file_main_.get(); }

private:
    friend class FileRestartMeshFieldComponent;

    RestartFileInfo info_;
    int myrank_;
    std::unique_ptr<FileBaseMeshField> file_main_;
    bool opened_ = false, created_ = false, enddef_ = false, closed_ = false;

    //! Registers a component (the first one: the main component, ID 0); returns its ID.
    template <typename MeshT>
    int Register(const std::string& comp_name, int var_num, const std::string& dim_name_postfix,
                 const MeshT& mesh);
};

//! The restart data of a component (Fortran FILE_restart_meshfield_component).
class FileRestartMeshFieldComponent {
public:
    //! Init1: registers the component to the main file restart_file.
    FileRestartMeshFieldComponent(FileRestartMeshField& restart_file, const std::string& comp_name, int var_num,
                                  const mesh::MeshBase2D& mesh, const std::string& dim_name_postfix = "");
    FileRestartMeshFieldComponent(FileRestartMeshField& restart_file, const std::string& comp_name, int var_num,
                                  const mesh::MeshBase3D& mesh, const std::string& dim_name_postfix = "");
    //! Init2: a file of its own, with the settings info (info.flag_output is not used).
    FileRestartMeshFieldComponent(const std::string& comp_name, const RestartFileInfo& info, int var_num,
                                  const std::string& dim_name_postfix, const mesh::MeshBase2D& mesh, int myrank);
    FileRestartMeshFieldComponent(const std::string& comp_name, const RestartFileInfo& info, int var_num,
                                  const std::string& dim_name_postfix, const mesh::MeshBase3D& mesh, int myrank);

    FileRestartMeshFieldComponent(const FileRestartMeshFieldComponent&) = delete;
    FileRestartMeshFieldComponent& operator=(const FileRestartMeshFieldComponent&) = delete;

    //! Opens the input file (in_basename[_timelabel]).
    //! @throws std::runtime_error if in_basename is empty
    void Open();
    //! Creates the output file (out_basename[_timelabel]) and, if it is new,
    //! writes the global attributes of the current time. Nothing if out_basename is empty.
    void Create();
    //! Defines the variable vid (0-based) of the field, with the data type out_dtype.
    void DefVar(const data::MeshFieldBase& field, const std::string& desc, int vid, int dim_type_id);
    //! Ends the definitions (writes the axes the first time).
    void EndDef();
    //! Writes the field as the variable vid, at the current time.
    void WriteVar(int vid, const data::MeshField2D& field);
    void WriteVar(int vid, const data::MeshField3D& field);
    //! Reads the variable varname into the field.
    void ReadVar(int dim_type_id, const std::string& varname, data::MeshField2D& field,
                 std::optional<int> step = std::nullopt, std::optional<bool> allow_missing = std::nullopt);
    void ReadVar(int dim_type_id, const std::string& varname, data::MeshField3D& field,
                 std::optional<int> step = std::nullopt, std::optional<bool> allow_missing = std::nullopt);
    //! Closes the file if it is open.
    void Close();

    const RestartFileInfo& Info() const noexcept { return info_; }
    //! The ID of the component in its file (0: the main component).
    int CompId() const noexcept { return comp_id_; }
    //! Whether the component is registered to the main file (Init1).
    bool IsFileMain() const noexcept { return main_ != nullptr; }

private:
    FileRestartMeshField* main_ = nullptr;     //!< Init1: the main file
    std::unique_ptr<FileBaseMeshField> own_;   //!< Init2: the file of the component
    FileBaseMeshField* file_ = nullptr;        //!< the file of the component (main or own)
    RestartFileInfo info_;
    int myrank_ = 0;
    int comp_id_ = 0;

    template <typename MeshT>
    void Init1(FileRestartMeshField& restart_file, const std::string& comp_name, int var_num, const MeshT& mesh,
               const std::string& dim_name_postfix);
    template <typename MeshT>
    void Init2(const std::string& comp_name, const RestartFileInfo& info, int var_num,
               const std::string& dim_name_postfix, const MeshT& mesh, int myrank);
};

}  // namespace file
}  // namespace FElib
