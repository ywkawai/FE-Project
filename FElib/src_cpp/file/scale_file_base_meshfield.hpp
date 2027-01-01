/*
 * @par Description
 * netCDF files of mesh fields (C++ version of FElib/src/file/scale_file_base_meshfield.F90),
 * the base of the restart files.
 *
 * As in Fortran, the files are read and written by the SCALE library
 * (scale_file), through the C binding FElib/src/file/scale_cbind_file.F90;
 * this layer computes the dimensions, the axes and the buffers of the fields
 * from the meshes (file/scale_file_common_meshfield.hpp), so that the files
 * are the same as those of FElib Fortran. Each process reads and writes its
 * own file (basename.peNNNNNN.nc) with its part of the domain.
 *
 * A file holds the variables of one or more components (e.g. the atmosphere
 * and the ocean), each with its mesh and the postfix of the names of its
 * dimensions. The component given to the constructor is the main component
 * (ID 0); the others are registered with RegisterComp (IDs 1, 2, ...).
 *
 * Usage (writing):
 *   FileBaseMeshField file(var_num, mesh3D, "ATMOS");
 *   file.Create(basename, title, "REAL8", proc.myrank);       // defines the axes
 *   file.DefVar(q, "q", 0, MeshBase3D::kDimTypeID_XYZ, "REAL8");
 *   file.EndDef();                                           // writes the axes
 *   file.WriteVar(0, q, t, t);
 *   file.Close();
 * Usage (reading):
 *   file.Open(basename, proc.myrank);
 *   file.ReadVar(MeshBase3D::kDimTypeID_XYZ, "q", q);
 *   file.Close();
 *
 * The indices of the variables (vid) and of the components are 0-based
 * (Fortran: from 1). The uniform grid
 * (force_uniform_grid) is not ported.
 *
 * These functions call Fortran: a program that uses them must also link
 * libScaleFECore (FElib Fortran) and the SCALE library, as for
 * common/scale_cbind_scalelib.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "file/scale_file_common_meshfield.hpp"
#include "mesh/scale_mesh_base1d.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace file {

class FileBaseMeshField {
public:
    //! The global attributes of a file (Get_commonInfo).
    struct CommonInfo {
        std::string title, source, institution;
    };
    //! The information of a variable (Get_dataInfo).
    struct DataInfo {
        std::string description, units, standard_name;
        double time_start = 0.0, time_end = 0.0;
        std::string time_units, calendar;
    };

    //! Register the main component (Fortran Init): its mesh, the number of
    //! its variables and the postfix of the names of its dimensions.
    //! @throws std::invalid_argument if var_num < 0, or if the local meshes of
    //!         the process do not form a rectangle of tiles (2D, 3D).
    FileBaseMeshField(int var_num, const mesh::MeshBase1D& mesh, const std::string& comp_name = "main component",
                      const std::string& dim_name_postfix = "");
    FileBaseMeshField(int var_num, const mesh::MeshBase2D& mesh,
                      const std::string& comp_name = "main component", const std::string& dim_name_postfix = "");
    FileBaseMeshField(int var_num, const mesh::MeshBase3D& mesh,
                      const std::string& comp_name = "main component", const std::string& dim_name_postfix = "");
    //! Closes the file if it is open.
    ~FileBaseMeshField();

    FileBaseMeshField(const FileBaseMeshField&) = delete;
    FileBaseMeshField& operator=(const FileBaseMeshField&) = delete;

    //! Register another component (Fortran Register_comp), before Create.
    //! @return the ID of the component.
    int RegisterComp(const std::string& comp_name, int var_num, const mesh::MeshBase1D& mesh,
                     const std::string& dim_name_postfix);
    int RegisterComp(const std::string& comp_name, int var_num, const mesh::MeshBase2D& mesh,
                     const std::string& dim_name_postfix);
    int RegisterComp(const std::string& comp_name, int var_num, const mesh::MeshBase3D& mesh,
                     const std::string& dim_name_postfix);

    //! Open the file of the process for reading (FILE_open).
    //! @param aggregate whether the data of all processes are in one file (then all the processes must call the
    //!        functions of this class).
    void Open(const std::string& basename, int myrank, bool aggregate = false);
    //! Create the file of the process (FILE_Create) and, if it
    //! did not exist, define the axes of all the components with the data
    //! type dtype ('REAL4', 'REAL8' or 'DEFAULT').
    //! @param time_units, calendar given to FILE_Create if not empty.
    //! @param aggregate whether the data of all processes are aggregated to one file.
    //! @return whether the file had already been created (fileexisted).
    bool Create(const std::string& basename, const std::string& title, const std::string& dtype, int myrank,
                const std::string& time_units = "", const std::string& calendar = "", bool aggregate = false);

    //! Define the variable vid (0-based) of a component, on the dimension type
    //! dim_type_id of its mesh (Fortran Def_Var). With timeinv, the variable
    //! has a time dimension.
    //! @throws std::out_of_range if vid or dim_type_id is out of range.
    void DefVar(const std::string& varname, const std::string& units, const std::string& desc, int vid,
                int dim_type_id, const std::string& datatype, const std::string& standard_name = "",
                std::optional<double> timeinv = std::nullopt, int comp_id = 0);
    //! The same with the name and the unit of a field.
    void DefVar(const data::MeshFieldBase& field, const std::string& desc, int vid, int dim_type_id,
                const std::string& datatype, const std::string& standard_name = "",
                std::optional<double> timeinv = std::nullopt, int comp_id = 0);
    //! End the definitions (FILE_EndDef), and write the axes of all the
    //! components the first time. Nothing is done if no file is open.
    void EndDef();

    //! Write a field of the mesh of a component to the variable vid (Fortran
    //! Write_var1D/2D/3D); the field is copied to the host first. A 2D field
    //! of a 3D component is on the horizontal plane of its mesh.
    //! @param sec_str, sec_end the time interval of the data [s].
    //! @throws std::invalid_argument if the field is not on the mesh of the component.
    void WriteVar(int vid, const data::MeshField1D& field, double sec_str, double sec_end, int comp_id = 0);
    void WriteVar(int vid, const data::MeshField2D& field, double sec_str, double sec_end, int comp_id = 0);
    void WriteVar(int vid, const data::MeshField3D& field, double sec_str, double sec_end, int comp_id = 0);

    //! The global attributes of the time (Fortran Put_GlobalAttribute_time):
    //! Conventions, grid_name, calendar, time_units and time_start.
    void PutGlobalAttributeTime(const std::array<int, 6>& date, double subsec);

    //! Read a variable into a field of the mesh of a component (Fortran
    //! Read_Var); the values are copied to the device. The halo is not set.
    //! @param step the time step (from 1), or the default of FILE_Read.
    //! @param allow_missing whether a missing variable is allowed (then 0), or the default of FILE_Read.
    //! @throws std::invalid_argument if the field is not on the mesh of the component.
    void ReadVar(int dim_type_id, const std::string& varname, data::MeshField1D& field,
                 std::optional<int> step = std::nullopt, std::optional<bool> allow_missing = std::nullopt,
                 int comp_id = 0);
    void ReadVar(int dim_type_id, const std::string& varname, data::MeshField2D& field,
                 std::optional<int> step = std::nullopt, std::optional<bool> allow_missing = std::nullopt,
                 int comp_id = 0);
    void ReadVar(int dim_type_id, const std::string& varname, data::MeshField3D& field,
                 std::optional<int> step = std::nullopt, std::optional<bool> allow_missing = std::nullopt,
                 int comp_id = 0);
    //! Read a variable into the values val(Np, NeA) (host) of a local mesh whose
    //! node (0, 0, 0) is at (i0_s, j0_s, k0_s) of the grid of the file
    //! (Fortran Read_Var with a local mesh).
    void ReadVar(int dim_type_id, const std::string& varname, const mesh::LocalMesh1D& lcmesh, std::size_t i0_s,
                 utility::HostView<Real, 2> val, std::optional<int> step = std::nullopt,
                 std::optional<bool> allow_missing = std::nullopt, int comp_id = 0);
    void ReadVar(int dim_type_id, const std::string& varname, const mesh::LocalMesh2D& lcmesh, std::size_t i0_s,
                 std::size_t j0_s, utility::HostView<Real, 2> val, std::optional<int> step = std::nullopt,
                 std::optional<bool> allow_missing = std::nullopt, int comp_id = 0);
    void ReadVar(int dim_type_id, const std::string& varname, const mesh::LocalMesh3D& lcmesh, std::size_t i0_s,
                 std::size_t j0_s, std::size_t k0_s, utility::HostView<Real, 2> val,
                 std::optional<int> step = std::nullopt, std::optional<bool> allow_missing = std::nullopt,
                 int comp_id = 0);

    CommonInfo GetCommonInfo() const;
    //! @param istep the time step (from 1), or the default of FILE_get_dataInfo.
    DataInfo GetDataInfo(const std::string& varname, std::optional<int> istep = std::nullopt) const;
    //! The number of the time steps of a variable.
    int GetVarStepSize(const std::string& varname) const;

    //! Close the file (FILE_Close), if it is open.
    void Close();

    //! The file ID of the SCALE library (-1 if no file is open).
    int Fid() const noexcept { return fid_; }
    int CompNum() const noexcept { return static_cast<int>(comp_.size()); }
    const std::string& CompName(int comp_id) const { return Comp(comp_id).name; }
    //! The layout of the fields of a component in the file.
    const MeshFieldFileLayout& Layout(int comp_id = 0) const { return *Comp(comp_id).layout; }

private:
    //! A registered component (Fortran FileBaseMeshFieldComp).
    struct Component {
        std::string name;
        std::vector<int> vars_ncid;  //!< the variable IDs of the SCALE library (-1: not defined)
        std::unique_ptr<MeshFieldFileLayout> layout;
        std::int64_t write_buf_amount = 0;  //!< size of the buffer to write the variables to the aggregated file [byte]
    };

    int fid_ = -1;
    bool axes_written_ = false;
    std::vector<Component> comp_;

    int AddComp(const std::string& comp_name, int var_num, std::unique_ptr<MeshFieldFileLayout> layout);
    const Component& Comp(int comp_id) const;
    Component& Comp(int comp_id);
    //! The variable ID of the SCALE library of the variable vid of a component.
    int VarNcid(int vid, const Component& c) const;
    //! Set the layouts for the aggregated file or not.
    void SetAggregate(bool aggregate);
    //! The start indices of the data of the process in the file (1 if not aggregated).
    static std::array<int, 3> Start(const Component& c, const FileDimInfo& di);
    void DefAxes(const Component& c, const std::string& dtype) const;
    void WriteAxes(const Component& c) const;
    //! Read / write the data of the process of a variable on the dimension type di.
    void Read(const std::string& varname, const Component& c, const FileDimInfo& di, double* buf,
              std::optional<int> step, std::optional<bool> allow_missing) const;
    void Write(int vid, const Component& c, const FileDimInfo& di, const double* buf, double sec_str,
               double sec_end) const;
};

}  // namespace file
}  // namespace FElib
