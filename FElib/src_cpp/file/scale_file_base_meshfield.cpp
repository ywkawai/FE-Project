#include "scale_file_base_meshfield.hpp"

#include <climits>
#include <cstdint>
#include <stdexcept>
#include <type_traits>

// bind(C) routines in FElib/src/file/scale_cbind_file.F90
extern "C" {
void felib_cbind_file_open(const char* basename, int rankid, int aggregate, int* fid);
void felib_cbind_file_create(const char* basename, const char* title, int rankid, int aggregate,
                             const char* time_units, const char* calendar, int* fid, int* existed);
void felib_cbind_file_def_axis(int fid, const char* name, const char* desc, const char* units, const char* dim_name,
                               const char* datatype, int dim_size);
void felib_cbind_file_write_axis(int fid, const char* name, const double* val, int n, int start);
void felib_cbind_file_set_attribute_text(int fid, const char* vname, const char* key, const char* val);
void felib_cbind_file_set_attribute_double(int fid, const char* vname, const char* key, const double* val, int n);
void felib_cbind_file_def_variable(int fid, const char* varname, const char* desc, const char* units,
                                   const char* standard_name, int ndims, const char* dims, const char* datatype,
                                   int has_timeinv, double timeinv, int* vid);
void felib_cbind_file_enddef(int fid);
void felib_cbind_file_attach_buffer(int fid, std::int64_t buf_amount);
void felib_cbind_file_write(int vid, const double* var, int ndims, const int* shape, const int* start, double sec_str,
                            double sec_end);
void felib_cbind_file_read(int fid, const char* varname, double* var, int ndims, const int* shape, const int* start,
                           const int* gsize, int step, int allow_missing);
void felib_cbind_file_close(int fid);
void felib_cbind_file_get_attribute_text(int fid, const char* vname, const char* key, char* val, int len);
void felib_cbind_file_get_step_size(int fid, const char* varname, int* len);
void felib_cbind_file_get_data_info(int fid, const char* varname, int istep, int slen, char* description,
                                    char* units, char* standard_name, double* time_start, double* time_end,
                                    char* time_units, char* calendar);
void felib_cbind_file_get_cftunits(const int* date, char* tunits, int len);
void felib_cbind_calendar_get_name(char* name, int len);
}

namespace FElib {
namespace file {

static_assert(std::is_same_v<Real, double>, "the C binding passes double");

namespace {

constexpr int kStrLen = 1025;  // buffers of the strings returned by the C binding

int ToInt(std::size_t n)
{
    if (n > static_cast<std::size_t>(INT_MAX)) {
        throw std::invalid_argument("FileBaseMeshField: a dimension is too large for the C binding");
    }
    return static_cast<int>(n);
}

template <typename FieldT, typename MeshT>
void CheckMesh(const FieldT& field, const MeshT* mesh, const std::string& comp_name)
{
    using BaseT = std::decay_t<decltype(field.Mesh())>;  // MeshBase1D/2D/3D
    if (mesh == nullptr || static_cast<const BaseT*>(mesh) != &field.Mesh()) {
        throw std::invalid_argument("FileBaseMeshField: the field " + field.VarName() +
                                    " is not on the mesh of the component " + comp_name);
    }
}

//! The dimension type of the 2D fields (also of the horizontal plane of a 3D mesh).
const FileDimInfo& DimInfo2D(const MeshFieldFileLayout& layout)
{
    const int id = layout.Mesh3D() ? static_cast<int>(mesh::MeshBase3D::kDimTypeID_XY)
                                   : static_cast<int>(mesh::MeshBase2D::kDimTypeID_XY);
    return layout.DimsInfo()[static_cast<std::size_t>(id)];
}

}  // namespace

// ---- components ----------------------------------------------------------------

FileBaseMeshField::FileBaseMeshField(int var_num, const mesh::MeshBase1D& mesh, const std::string& comp_name,
                                     const std::string& dim_name_postfix)
{
    RegisterComp(comp_name, var_num, mesh, dim_name_postfix);
}

FileBaseMeshField::FileBaseMeshField(int var_num, const mesh::MeshBase2D& mesh, const std::string& comp_name,
                                     const std::string& dim_name_postfix)
{
    RegisterComp(comp_name, var_num, mesh, dim_name_postfix);
}

FileBaseMeshField::FileBaseMeshField(int var_num, const mesh::MeshBase3D& mesh, const std::string& comp_name,
                                     const std::string& dim_name_postfix)
{
    RegisterComp(comp_name, var_num, mesh, dim_name_postfix);
}

FileBaseMeshField::~FileBaseMeshField()
{
    if (fid_ != -1) felib_cbind_file_close(fid_);
}

int FileBaseMeshField::AddComp(const std::string& comp_name, int var_num, std::unique_ptr<MeshFieldFileLayout> layout)
{
    if (var_num < 0) throw std::invalid_argument("FileBaseMeshField: var_num must be >= 0");
    Component c;
    c.name = comp_name;
    c.vars_ncid.assign(static_cast<std::size_t>(var_num), -1);
    c.layout = std::move(layout);
    comp_.push_back(std::move(c));
    return static_cast<int>(comp_.size()) - 1;
}

int FileBaseMeshField::RegisterComp(const std::string& comp_name, int var_num, const mesh::MeshBase1D& mesh,
                                    const std::string& dim_name_postfix)
{
    if (var_num < 0) throw std::invalid_argument("FileBaseMeshField: var_num must be >= 0");
    return AddComp(comp_name, var_num, std::make_unique<MeshFieldFileLayout>(mesh, dim_name_postfix));
}

int FileBaseMeshField::RegisterComp(const std::string& comp_name, int var_num, const mesh::MeshBase2D& mesh,
                                    const std::string& dim_name_postfix)
{
    if (var_num < 0) throw std::invalid_argument("FileBaseMeshField: var_num must be >= 0");
    return AddComp(comp_name, var_num, std::make_unique<MeshFieldFileLayout>(mesh, dim_name_postfix));
}

int FileBaseMeshField::RegisterComp(const std::string& comp_name, int var_num, const mesh::MeshBase3D& mesh,
                                    const std::string& dim_name_postfix)
{
    if (var_num < 0) throw std::invalid_argument("FileBaseMeshField: var_num must be >= 0");
    return AddComp(comp_name, var_num, std::make_unique<MeshFieldFileLayout>(mesh, dim_name_postfix));
}

const FileBaseMeshField::Component& FileBaseMeshField::Comp(int comp_id) const
{
    if (comp_id < 0 || comp_id >= CompNum()) {
        throw std::out_of_range("FileBaseMeshField: invalid component ID " + std::to_string(comp_id));
    }
    return comp_[static_cast<std::size_t>(comp_id)];
}

FileBaseMeshField::Component& FileBaseMeshField::Comp(int comp_id)
{
    return const_cast<Component&>(static_cast<const FileBaseMeshField*>(this)->Comp(comp_id));
}

int FileBaseMeshField::VarNcid(int vid, const Component& c) const
{
    if (vid < 0 || static_cast<std::size_t>(vid) >= c.vars_ncid.size()) {
        throw std::out_of_range("FileBaseMeshField: invalid variable index " + std::to_string(vid) +
                                " of the component " + c.name);
    }
    return c.vars_ncid[static_cast<std::size_t>(vid)];
}

// ---- open, create, define ------------------------------------------------------

void FileBaseMeshField::SetAggregate(bool aggregate)
{
    for (Component& c : comp_) {
        const MeshFieldFileLayout& l = *c.layout;
        if (l.Aggregate() == aggregate) continue;
        std::unique_ptr<MeshFieldFileLayout> layout;
        if (l.Mesh1D()) {
            layout = std::make_unique<MeshFieldFileLayout>(*l.Mesh1D(), l.Postfix(), aggregate);
        } else if (l.Mesh3D()) {
            layout = std::make_unique<MeshFieldFileLayout>(*l.Mesh3D(), l.Postfix(), aggregate);
        } else {
            layout = std::make_unique<MeshFieldFileLayout>(*l.Mesh2D(), l.Postfix(), aggregate);
        }
        c.layout = std::move(layout);
    }
}

std::array<int, 3> FileBaseMeshField::Start(const Component& c, const FileDimInfo& di)
{
    return c.layout->Aggregate() ? di.start : std::array<int, 3>{1, 1, 1};
}

void FileBaseMeshField::Open(const std::string& basename, int myrank, bool aggregate)
{
    SetAggregate(aggregate);
    felib_cbind_file_open(basename.c_str(), myrank, aggregate ? 1 : 0, &fid_);
}

bool FileBaseMeshField::Create(const std::string& basename, const std::string& title, const std::string& dtype,
                               int myrank, const std::string& time_units, const std::string& calendar,
                               bool aggregate)
{
    SetAggregate(aggregate);
    int existed = 0;
    felib_cbind_file_create(basename.c_str(), title.c_str(), myrank, aggregate ? 1 : 0, time_units.c_str(),
                            calendar.c_str(), &fid_, &existed);
    if (existed == 0) {
        for (Component& c : comp_) {
            DefAxes(c, dtype);
            c.write_buf_amount = 0;
        }
        axes_written_ = false;
    }
    return existed != 0;
}

void FileBaseMeshField::DefAxes(const Component& c, const std::string& dtype) const
{
    // Fortran def_axes: the X, Y (and Z) dimension types, each on its own dimension.
    const auto dim_size = [&](const FileDimInfo& di) { return c.layout->Aggregate() ? di.gsize[0] : ToInt(di.size); };
    for (int d = 0; d < c.layout->NDim(); ++d) {
        const FileDimInfo& di = c.layout->DimsInfo()[static_cast<std::size_t>(d)];
        felib_cbind_file_def_axis(fid_, di.name.c_str(), di.desc.c_str(), di.unit.c_str(), di.name.c_str(),
                                  dtype.c_str(), dim_size(di));
    }
    if (c.layout->HasStackedY()) {
        const FileDimInfo& di = c.layout->StackedYInfo();
        felib_cbind_file_def_axis(fid_, di.name.c_str(), di.desc.c_str(), di.unit.c_str(), di.name.c_str(),
                                  dtype.c_str(), dim_size(di));
    }
}

void FileBaseMeshField::WriteAxes(const Component& c) const
{
    // Fortran write_axes (File_common_meshfield_get_axis*)
    const int ndim = c.layout->NDim();
    for (int d = 0; d < ndim; ++d) {
        const FileDimInfo& di = c.layout->DimsInfo()[static_cast<std::size_t>(d)];
        const std::vector<double>& v = c.layout->Axis(d);
        felib_cbind_file_write_axis(fid_, di.name.c_str(), v.data(), ToInt(v.size()), c.layout->AxisStart(d));
    }
    if (ndim == 3) {
        const FileDimInfo& dz = c.layout->DimsInfo()[2];
        if (dz.positive_down[0]) felib_cbind_file_set_attribute_text(fid_, dz.name.c_str(), "positive", "down");
    }
    if (c.layout->HasStackedY()) {
        const std::vector<double>& v = c.layout->StackedYAxis();
        felib_cbind_file_write_axis(fid_, c.layout->StackedYInfo().name.c_str(), v.data(), ToInt(v.size()),
                                    c.layout->StackedYAxisStart());
    }
}

void FileBaseMeshField::DefVar(const std::string& varname, const std::string& units, const std::string& desc,
                               int vid, int dim_type_id, const std::string& datatype,
                               const std::string& standard_name, std::optional<double> timeinv, int comp_id)
{
    Component& c = Comp(comp_id);
    VarNcid(vid, c);  // the range of vid
    const FileDimInfo& di = c.layout->DimsInfo().at(static_cast<std::size_t>(dim_type_id));
    std::string dims;
    for (int n = 0; n < di.ndim; ++n) dims += (n == 0 ? "" : " ") + di.dims[static_cast<std::size_t>(n)];
    int ncid = -1;
    felib_cbind_file_def_variable(fid_, varname.c_str(), desc.c_str(), units.c_str(), standard_name.c_str(),
                                  di.ndim, dims.c_str(), datatype.c_str(), timeinv ? 1 : 0,
                                  timeinv ? *timeinv : 0.0, &ncid);
    c.vars_ncid[static_cast<std::size_t>(vid)] = ncid;
    c.write_buf_amount += static_cast<std::int64_t>(di.size * sizeof(double));
}

void FileBaseMeshField::DefVar(const data::MeshFieldBase& field, const std::string& desc, int vid, int dim_type_id,
                               const std::string& datatype, const std::string& standard_name,
                               std::optional<double> timeinv, int comp_id)
{
    DefVar(field.VarName(), field.Unit(), desc, vid, dim_type_id, datatype, standard_name, timeinv, comp_id);
}

void FileBaseMeshField::EndDef()
{
    if (fid_ == -1) return;
    felib_cbind_file_enddef(fid_);
    if (!axes_written_) {
        for (const Component& c : comp_) WriteAxes(c);
        axes_written_ = true;

        // In the aggregated file, the variables are kept in a buffer until the file is closed.
        std::int64_t buf_amount = 0;
        for (const Component& c : comp_) buf_amount += c.write_buf_amount;
        felib_cbind_file_attach_buffer(fid_, buf_amount);
    }
}

void FileBaseMeshField::PutGlobalAttributeTime(const std::array<int, 6>& date, double subsec)
{
    felib_cbind_file_set_attribute_text(fid_, "global", "Conventions", "CF-1.6");
    felib_cbind_file_set_attribute_text(fid_, "global", "grid_name", "hoge");

    std::string tunits = "seconds", calendar_name;
    if (date[0] > 0) {
        char buf[kStrLen];
        felib_cbind_file_get_cftunits(date.data(), buf, kStrLen);
        tunits = buf;
        felib_cbind_calendar_get_name(buf, kStrLen);
        calendar_name = buf;
    }
    if (!calendar_name.empty()) {
        felib_cbind_file_set_attribute_text(fid_, "global", "calendar", calendar_name.c_str());
    }
    felib_cbind_file_set_attribute_text(fid_, "global", "time_units", tunits.c_str());
    felib_cbind_file_set_attribute_double(fid_, "global", "time_start", &subsec, 1);
}

// ---- write ---------------------------------------------------------------------

void FileBaseMeshField::Write(int vid, const Component& c, const FileDimInfo& di, const double* buf, double sec_str,
                              double sec_end) const
{
    felib_cbind_file_write(VarNcid(vid, c), buf, di.ndim, di.count.data(), Start(c, di).data(), sec_str, sec_end);
}

void FileBaseMeshField::WriteVar(int vid, const data::MeshField1D& field, double sec_str, double sec_end,
                                 int comp_id)
{
    const Component& c = Comp(comp_id);
    CheckMesh(field, c.layout->Mesh1D(), c.name);
    if (fid_ == -1) return;
    // The host copy of a field is a mirror of the device data: refreshing it
    // does not change the field.
    const_cast<data::MeshField1D&>(field).UpdateHost();
    const auto& n = c.layout->DimsSize();
    std::vector<double> buf(n[0]);
    c.layout->PutField(field, buf.data());
    Write(vid, c, c.layout->DimsInfo()[mesh::MeshBase1D::kDimTypeID_X], buf.data(), sec_str, sec_end);
}

void FileBaseMeshField::WriteVar(int vid, const data::MeshField2D& field, double sec_str, double sec_end,
                                 int comp_id)
{
    const Component& c = Comp(comp_id);
    CheckMesh(field, c.layout->Mesh2D(), c.name);
    if (fid_ == -1) return;
    const_cast<data::MeshField2D&>(field).UpdateHost();
    const auto n = c.layout->Dims2DSize();
    std::vector<double> buf(n[0] * n[1]);
    c.layout->PutField(field, buf.data());
    Write(vid, c, DimInfo2D(*c.layout), buf.data(), sec_str, sec_end);
}

void FileBaseMeshField::WriteVar(int vid, const data::MeshField3D& field, double sec_str, double sec_end,
                                 int comp_id)
{
    const Component& c = Comp(comp_id);
    CheckMesh(field, c.layout->Mesh3D(), c.name);
    if (fid_ == -1) return;
    const_cast<data::MeshField3D&>(field).UpdateHost();
    std::vector<double> buf(c.layout->BufSize());
    c.layout->PutField(field, buf.data());
    Write(vid, c, c.layout->DimsInfo()[mesh::MeshBase3D::kDimTypeID_XYZ], buf.data(), sec_str, sec_end);
}

// ---- read ----------------------------------------------------------------------

void FileBaseMeshField::Read(const std::string& varname, const Component& c, const FileDimInfo& di, double* buf,
                             std::optional<int> step, std::optional<bool> allow_missing) const
{
    felib_cbind_file_read(fid_, varname.c_str(), buf, di.ndim, di.count.data(), Start(c, di).data(), di.gsize.data(),
                          step ? *step : 0, allow_missing ? (*allow_missing ? 1 : 0) : -1);
}

void FileBaseMeshField::ReadVar(int dim_type_id, const std::string& varname, data::MeshField1D& field,
                                std::optional<int> step, std::optional<bool> allow_missing, int comp_id)
{
    const Component& c = Comp(comp_id);
    CheckMesh(field, c.layout->Mesh1D(), c.name);
    if (fid_ == -1) return;
    // Fortran: the size of the dimension type dim_type_id.
    const FileDimInfo& di = c.layout->DimsInfo().at(static_cast<std::size_t>(dim_type_id));
    const std::size_t n = di.size;
    std::vector<double> buf(n);
    Read(varname, c, di, buf.data(), step, allow_missing);
    c.layout->SetField(buf.data(), field);
    field.UpdateDevice();
}

void FileBaseMeshField::ReadVar(int, const std::string& varname, data::MeshField2D& field, std::optional<int> step,
                                std::optional<bool> allow_missing, int comp_id)
{
    const Component& c = Comp(comp_id);
    CheckMesh(field, c.layout->Mesh2D(), c.name);
    if (fid_ == -1) return;
    // Fortran: the sizes of the 2D fields, whatever dim_type_id.
    const auto n = c.layout->Dims2DSize();
    std::vector<double> buf(n[0] * n[1]);
    Read(varname, c, DimInfo2D(*c.layout), buf.data(), step, allow_missing);
    c.layout->SetField(buf.data(), field);
    field.UpdateDevice();
}

void FileBaseMeshField::ReadVar(int, const std::string& varname, data::MeshField3D& field, std::optional<int> step,
                                std::optional<bool> allow_missing, int comp_id)
{
    const Component& c = Comp(comp_id);
    CheckMesh(field, c.layout->Mesh3D(), c.name);
    if (fid_ == -1) return;
    std::vector<double> buf(c.layout->BufSize());
    Read(varname, c, c.layout->DimsInfo()[mesh::MeshBase3D::kDimTypeID_XYZ], buf.data(), step, allow_missing);
    c.layout->SetField(buf.data(), field);
    field.UpdateDevice();
}

void FileBaseMeshField::ReadVar(int dim_type_id, const std::string& varname, const mesh::LocalMesh1D& lcmesh,
                                std::size_t i0_s, utility::HostView<Real, 2> val, std::optional<int> step,
                                std::optional<bool> allow_missing, int comp_id)
{
    const Component& c = Comp(comp_id);
    if (fid_ == -1) return;
    const FileDimInfo& di = c.layout->DimsInfo().at(static_cast<std::size_t>(dim_type_id));
    const std::size_t n = di.size;
    if (i0_s + static_cast<std::size_t>(lcmesh.Ne()) * static_cast<std::size_t>(lcmesh.RefElem().Np()) > n) {
        throw std::invalid_argument("FileBaseMeshField::ReadVar: the local mesh is beyond the dimension");
    }
    std::vector<double> buf(n);
    Read(varname, c, di, buf.data(), step, allow_missing);
    MeshFieldFileLayout::SetLocal(lcmesh, buf.data(), i0_s, val);
}

void FileBaseMeshField::ReadVar(int, const std::string& varname, const mesh::LocalMesh2D& lcmesh, std::size_t i0_s,
                                std::size_t j0_s, utility::HostView<Real, 2> val, std::optional<int> step,
                                std::optional<bool> allow_missing, int comp_id)
{
    const Component& c = Comp(comp_id);
    if (fid_ == -1) return;
    const auto n = c.layout->Dims2DSize();
    const std::size_t nfp = static_cast<std::size_t>(lcmesh.RefElem2D().Nfp());
    if (i0_s + static_cast<std::size_t>(lcmesh.NeX()) * nfp > n[0] ||
        j0_s + static_cast<std::size_t>(lcmesh.NeY()) * nfp > n[1]) {
        throw std::invalid_argument("FileBaseMeshField::ReadVar: the local mesh is beyond the dimensions");
    }
    std::vector<double> buf(n[0] * n[1]);
    Read(varname, c, DimInfo2D(*c.layout), buf.data(), step, allow_missing);
    MeshFieldFileLayout::SetLocal(lcmesh, buf.data(), n[0], i0_s, j0_s, val);
}

void FileBaseMeshField::ReadVar(int, const std::string& varname, const mesh::LocalMesh3D& lcmesh, std::size_t i0_s,
                                std::size_t j0_s, std::size_t k0_s, utility::HostView<Real, 2> val,
                                std::optional<int> step, std::optional<bool> allow_missing, int comp_id)
{
    const Component& c = Comp(comp_id);
    if (fid_ == -1) return;
    const auto& n = c.layout->DimsSize();
    const element::ElementBase3D& e = lcmesh.RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(e.Nnode_h1D()), nv = static_cast<std::size_t>(e.Nnode_v());
    if (i0_s + static_cast<std::size_t>(lcmesh.NeX()) * nh > n[0] ||
        j0_s + static_cast<std::size_t>(lcmesh.NeY()) * nh > n[1] ||
        k0_s + static_cast<std::size_t>(lcmesh.NeZ()) * nv > n[2]) {
        throw std::invalid_argument("FileBaseMeshField::ReadVar: the local mesh is beyond the dimensions");
    }
    std::vector<double> buf(c.layout->BufSize());
    Read(varname, c, c.layout->DimsInfo()[mesh::MeshBase3D::kDimTypeID_XYZ], buf.data(), step, allow_missing);
    MeshFieldFileLayout::SetLocal(lcmesh, buf.data(), n[0], n[1], i0_s, j0_s, k0_s, val);
}

// ---- information, close --------------------------------------------------------

FileBaseMeshField::CommonInfo FileBaseMeshField::GetCommonInfo() const
{
    CommonInfo info;
    char buf[kStrLen];
    felib_cbind_file_get_attribute_text(fid_, "global", "title", buf, kStrLen);
    info.title = buf;
    felib_cbind_file_get_attribute_text(fid_, "global", "source", buf, kStrLen);
    info.source = buf;
    felib_cbind_file_get_attribute_text(fid_, "global", "institution", buf, kStrLen);
    info.institution = buf;
    return info;
}

FileBaseMeshField::DataInfo FileBaseMeshField::GetDataInfo(const std::string& varname,
                                                            std::optional<int> istep) const
{
    DataInfo info;
    char desc[kStrLen], units[kStrLen], sname[kStrLen], tunits[kStrLen], cal[kStrLen];
    felib_cbind_file_get_data_info(fid_, varname.c_str(), istep ? *istep : 0, kStrLen, desc, units, sname,
                                   &info.time_start, &info.time_end, tunits, cal);
    info.description = desc;
    info.units = units;
    info.standard_name = sname;
    info.time_units = tunits;
    info.calendar = cal;
    return info;
}

int FileBaseMeshField::GetVarStepSize(const std::string& varname) const
{
    int len = 0;
    felib_cbind_file_get_step_size(fid_, varname.c_str(), &len);
    return len;
}

void FileBaseMeshField::Close()
{
    if (fid_ != -1) {
        felib_cbind_file_close(fid_);
        fid_ = -1;
    }
}

}  // namespace file
}  // namespace FElib
