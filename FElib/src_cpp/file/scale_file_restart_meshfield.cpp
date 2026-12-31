#include "scale_file_restart_meshfield.hpp"

#include <stdexcept>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_namelist.hpp"

namespace FElib {
namespace file {

namespace {

//! basename, or basename_timelabel (TIME_gettimelabel).
std::string WithTimeLabel(const std::string& basename, bool postfix_timelabel)
{
    return postfix_timelabel ? basename + "_" + common::TimeLabel() : basename;
}

}  // namespace

// ---- main file -----------------------------------------------------------------

FileRestartMeshField::FileRestartMeshField(const std::string& conf_file, int myrank) : myrank_(myrank)
{
    // FILE_restart_meshfield_setup
    common::ReadNamelist(conf_file, "PARAM_RESTART",
                         {{"OUTPUT_FLAG", info_.flag_output},
                          {"IN_BASENAME", info_.in_basename},
                          {"IN_AGGREGATE", info_.in_aggregate},
                          {"IN_POSTFIX_TIMELABEL", info_.in_postfix_timelabel},
                          {"OUT_BASENAME", info_.out_basename},
                          {"OUT_AGGREGATE", info_.out_aggregate},
                          {"OUT_POSTFIX_TIMELABEL", info_.out_postfix_timelabel},
                          {"OUT_TITLE", info_.out_title},
                          {"OUT_DTYPE", info_.out_dtype}},
                         "FILE_restart_meshfield_setup");
}

FileRestartMeshField::FileRestartMeshField(const RestartFileInfo& info, int myrank) : info_(info), myrank_(myrank)
{
}

FileRestartMeshField::~FileRestartMeshField() = default;

template <typename MeshT>
int FileRestartMeshField::Register(const std::string& comp_name, int var_num, const std::string& dim_name_postfix,
                                   const MeshT& mesh)
{
    if (!file_main_) {
        // The first registered component is the main component (ID 0).
        file_main_ = std::make_unique<FileBaseMeshField>(var_num, mesh, comp_name, dim_name_postfix);
        return 0;
    }
    return file_main_->RegisterComp(comp_name, var_num, mesh, dim_name_postfix);
}

// ---- components ----------------------------------------------------------------

template <typename MeshT>
void FileRestartMeshFieldComponent::Init1(FileRestartMeshField& restart_file, const std::string& comp_name,
                                          int var_num, const MeshT& mesh, const std::string& dim_name_postfix)
{
    comp_id_ = restart_file.Register(comp_name, var_num, dim_name_postfix, mesh);
    main_ = &restart_file;
    file_ = restart_file.file_main_.get();
    info_ = restart_file.info_;
    myrank_ = restart_file.myrank_;
}

template <typename MeshT>
void FileRestartMeshFieldComponent::Init2(const std::string& comp_name, const RestartFileInfo& info, int var_num,
                                          const std::string& dim_name_postfix, const MeshT& mesh, int myrank)
{
    info_ = info;
    own_ = std::make_unique<FileBaseMeshField>(var_num, mesh, comp_name, dim_name_postfix);
    file_ = own_.get();
    comp_id_ = 0;
    myrank_ = myrank;
}

FileRestartMeshFieldComponent::FileRestartMeshFieldComponent(FileRestartMeshField& restart_file,
                                                             const std::string& comp_name, int var_num,
                                                             const mesh::MeshBase2D& mesh,
                                                             const std::string& dim_name_postfix)
{
    Init1(restart_file, comp_name, var_num, mesh, dim_name_postfix);
}

FileRestartMeshFieldComponent::FileRestartMeshFieldComponent(FileRestartMeshField& restart_file,
                                                             const std::string& comp_name, int var_num,
                                                             const mesh::MeshBase3D& mesh,
                                                             const std::string& dim_name_postfix)
{
    Init1(restart_file, comp_name, var_num, mesh, dim_name_postfix);
}

FileRestartMeshFieldComponent::FileRestartMeshFieldComponent(const std::string& comp_name,
                                                             const RestartFileInfo& info, int var_num,
                                                             const std::string& dim_name_postfix,
                                                             const mesh::MeshBase2D& mesh, int myrank)
{
    Init2(comp_name, info, var_num, dim_name_postfix, mesh, myrank);
}

FileRestartMeshFieldComponent::FileRestartMeshFieldComponent(const std::string& comp_name,
                                                             const RestartFileInfo& info, int var_num,
                                                             const std::string& dim_name_postfix,
                                                             const mesh::MeshBase3D& mesh, int myrank)
{
    Init2(comp_name, info, var_num, dim_name_postfix, mesh, myrank);
}

void FileRestartMeshFieldComponent::Open()
{
    const std::string w = "FILE_restart_meshfield_component_open";
    if (info_.in_basename.empty()) throw std::runtime_error(w + ": Restart file is not specified. Check!");
    if (main_) {
        if (main_->opened_) {
            common::LogInfo(w, "Main restart file is already opened. Skipping opening.");
        } else {
            main_->opened_ = true;
        }
    }
    const std::string basename = WithTimeLabel(info_.in_basename, info_.in_postfix_timelabel);
    common::LogInfo(w, "Open restart file");
    // As in Fortran, the main file is opened again by each of its components
    // (SCALE FILE gives the file already opened).
    file_->Open(basename, myrank_, info_.in_aggregate);
}

void FileRestartMeshFieldComponent::Create()
{
    const std::string w = "FILE_restart_meshfield_component_create";
    if (info_.out_basename.empty()) return;
    if (main_) {
        if (main_->created_) {
            common::LogInfo(w, "Main restart file is already created. Skipping creation.");
        } else {
            main_->created_ = true;
        }
    }
    common::LogInfo(w, "Create restart file");
    const std::string basename = WithTimeLabel(info_.out_basename, info_.out_postfix_timelabel);
    common::LogInfo(w, "basename: " + basename);

    // Fortran gives uninitialized time units and calendar to FILE_Create; they
    // are only written as the attributes of the time variable, which restart
    // files do not have (no variable with a time interval): the defaults here.
    const bool existed = file_->Create(basename, info_.out_title, info_.out_dtype, myrank_, "", "", info_.out_aggregate);
    if (!existed) {
        const common::TimeState st = common::TimeManagerState();
        file_->PutGlobalAttributeTime({st.nowdate[0], st.nowdate[1], st.nowdate[2], st.nowdate[3], st.nowdate[4],
                                       st.nowdate[5]},
                                      st.nowsubsec);
    }
}

void FileRestartMeshFieldComponent::DefVar(const data::MeshFieldBase& field, const std::string& desc, int vid,
                                           int dim_type_id)
{
    file_->DefVar(field, desc, vid, dim_type_id, info_.out_dtype, "", std::nullopt, comp_id_);
}

void FileRestartMeshFieldComponent::EndDef()
{
    if (main_) {
        if (main_->enddef_) {
            common::LogInfo("FILE_restart_meshfield_component_enddef",
                            "Main restart file is already in enddef mode. Skipping enddef.");
        } else {
            main_->enddef_ = true;
        }
    }
    file_->EndDef();
}

void FileRestartMeshFieldComponent::WriteVar(int vid, const data::MeshField2D& field)
{
    const double t = common::TimeManagerState().nowdaysec;
    file_->WriteVar(vid, field, t, t, comp_id_);
}

void FileRestartMeshFieldComponent::WriteVar(int vid, const data::MeshField3D& field)
{
    const double t = common::TimeManagerState().nowdaysec;
    file_->WriteVar(vid, field, t, t, comp_id_);
}

void FileRestartMeshFieldComponent::ReadVar(int dim_type_id, const std::string& varname, data::MeshField2D& field,
                                            std::optional<int> step, std::optional<bool> allow_missing)
{
    file_->ReadVar(dim_type_id, varname, field, step, allow_missing, comp_id_);
}

void FileRestartMeshFieldComponent::ReadVar(int dim_type_id, const std::string& varname, data::MeshField3D& field,
                                            std::optional<int> step, std::optional<bool> allow_missing)
{
    file_->ReadVar(dim_type_id, varname, field, step, allow_missing, comp_id_);
}

void FileRestartMeshFieldComponent::Close()
{
    const std::string w = "FILE_restart_meshfield_component_close";
    if (main_) {
        if (main_->closed_) {
            common::LogInfo(w, "Main restart file is already closed. Skipping closure.");
        } else {
            main_->closed_ = true;
        }
    }
    if (file_->Fid() != -1) {
        common::LogInfo(w, "Close restart file");
        file_->Close();
    }
}

}  // namespace file
}  // namespace FElib
