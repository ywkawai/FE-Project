#include "scale_file_history_meshfield.hpp"

#include <climits>
#include <stdexcept>
#include <type_traits>
#include <vector>

// bind(C) routines in FElib/src/file/scale_cbind_file_history.F90
extern "C" {
void felib_cbind_file_history_setup();
void felib_cbind_file_history_get_aggregate(int* aggregate);
void felib_cbind_file_history_set_nowdate();
void felib_cbind_file_history_set_dim(const char* dim_type, int ndims, const char* dims, const int* count,
                                      const int* gsize, const int* start);
void felib_cbind_file_history_set_axis(const char* name, const char* desc, const char* unit, const char* dim,
                                       const double* var, int n, int down, int gsize, int start);
void felib_cbind_file_history_reg(const char* name, const char* desc, const char* unit, const char* dim_type,
                                  int* itemid);
void felib_cbind_file_history_query(int itemid, int* do_put);
void felib_cbind_file_history_put1d(int itemid, const double* var, int n);
void felib_cbind_file_history_put2d(int itemid, const double* var, int nx, int ny);
void felib_cbind_file_history_put3d(int itemid, const double* var, int nx, int ny, int nz);
void felib_cbind_file_history_write();
void felib_cbind_file_history_finalize();
}

namespace FElib {
namespace file {

static_assert(std::is_same_v<Real, double>, "the C binding passes double");

int FileHistoryMeshField::comp_num_ = 0;

namespace {

int ToInt(std::size_t n)
{
    if (n > static_cast<std::size_t>(INT_MAX)) {
        throw std::invalid_argument("FileHistoryMeshField: a dimension is too large for the C binding");
    }
    return static_cast<int>(n);
}

template <typename FieldT, typename MeshT>
void CheckMesh(const FieldT& field, const MeshT* mesh)
{
    using BaseT = std::decay_t<decltype(field.Mesh())>;  // MeshBase1D/2D/3D
    if (mesh == nullptr || static_cast<const BaseT*>(mesh) != &field.Mesh()) {
        throw std::invalid_argument("FileHistoryMeshField::Put: the field " + field.VarName() +
                                    " is not on the mesh of this history component");
    }
}

}  // namespace

void FileHistoryMeshField::SetDimsAxes() const
{
    // Dimensions, in the order of the dimension types (Fortran set_dimension
    // + the loop of set_dim_axis*D; in 3D, XYT has the type XY).
    for (const FileDimInfo& d : layout_.DimsInfo()) {
        std::string names;
        for (int n = 0; n < d.ndim; ++n) names += (n == 0 ? "" : " ") + d.dims[static_cast<std::size_t>(n)];
        felib_cbind_file_history_set_dim(d.type.c_str(), d.ndim, names.c_str(), d.count.data(), d.gsize.data(),
                                         d.start.data());
    }
    // Axes x, y, z: the dimension types X, Y, Z (the first NDim()). In the aggregated file, each part of an axis is
    // written only by the process at the start of the other dimensions (-1: not written).
    for (int a = 0; a < layout_.NDim(); ++a) {
        const FileDimInfo& d = layout_.DimsInfo()[static_cast<std::size_t>(a)];
        const std::vector<double>& v = layout_.Axis(a);
        felib_cbind_file_history_set_axis(d.name.c_str(), d.desc.c_str(), d.unit.c_str(), d.name.c_str(), v.data(),
                                          ToInt(v.size()), d.positive_down[0] ? 1 : 0, d.gsize[0], layout_.AxisStart(a));
    }
    if (layout_.HasStackedY()) {
        const FileDimInfo& d = layout_.StackedYInfo();
        const std::vector<double>& v = layout_.StackedYAxis();
        felib_cbind_file_history_set_axis(d.name.c_str(), d.desc.c_str(), d.unit.c_str(), d.name.c_str(), v.data(),
                                          ToInt(v.size()), 0, d.gsize[0], layout_.StackedYAxisStart());
    }
}

bool FileHistoryMeshField::SetupIfFirst()
{
    // The first mesh also sets up FILE_HISTORY (FILE_HISTORY_meshfield_setup).
    if (comp_num_ == 0) felib_cbind_file_history_setup();
    ++comp_num_;
    int aggregate = 0;
    felib_cbind_file_history_get_aggregate(&aggregate);
    return aggregate != 0;
}

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshBase1D& mesh, const std::string& dim_name_postfix)
    : layout_(mesh, dim_name_postfix, SetupIfFirst())
{
    SetDimsAxes();
}

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshBase2D& mesh, const std::string& dim_name_postfix)
    : layout_(mesh, dim_name_postfix, SetupIfFirst())
{
    SetDimsAxes();
}

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshBase3D& mesh, const std::string& dim_name_postfix)
    : layout_(mesh, dim_name_postfix, SetupIfFirst())
{
    SetDimsAxes();
}

void FileHistoryMeshField::Put(int hstid, const data::MeshField1D& field) const
{
    CheckMesh(field, layout_.Mesh1D());
    if (!Query(hstid)) return;
    // The host copy of a field is a mirror of the device data: refreshing it
    // does not change the field.
    const_cast<data::MeshField1D&>(field).UpdateHost();
    std::vector<double> buf(layout_.DimsSize()[0]);
    layout_.PutField(field, buf.data());
    felib_cbind_file_history_put1d(hstid, buf.data(), ToInt(buf.size()));
}

void FileHistoryMeshField::Put(int hstid, const data::MeshField2D& field) const
{
    CheckMesh(field, layout_.Mesh2D());
    if (!Query(hstid)) return;
    const_cast<data::MeshField2D&>(field).UpdateHost();
    const auto n = layout_.Dims2DSize();
    std::vector<double> buf(n[0] * n[1]);  // also for the horizontal plane of a 3D mesh
    layout_.PutField(field, buf.data());
    felib_cbind_file_history_put2d(hstid, buf.data(), ToInt(n[0]), ToInt(n[1]));
}

void FileHistoryMeshField::Put(int hstid, const data::MeshField3D& field) const
{
    CheckMesh(field, layout_.Mesh3D());
    if (!Query(hstid)) return;
    const_cast<data::MeshField3D&>(field).UpdateHost();
    const auto& n = layout_.DimsSize();
    std::vector<double> buf(layout_.BufSize());
    layout_.PutField(field, buf.data());
    felib_cbind_file_history_put3d(hstid, buf.data(), ToInt(n[0]), ToInt(n[1]), ToInt(n[2]));
}

// ---- common --------------------------------------------------------------------

int FileHistoryMeshField::Reg(const std::string& name, const std::string& desc, const std::string& unit,
                              const std::string& dim_type)
{
    int id = 0;
    felib_cbind_file_history_reg(name.c_str(), desc.c_str(), unit.c_str(), dim_type.c_str(), &id);
    return id;
}

bool FileHistoryMeshField::Query(int hstid)
{
    int do_put = 0;
    felib_cbind_file_history_query(hstid, &do_put);
    return do_put != 0;
}

void FileHistoryMeshField::SetNowDate() { felib_cbind_file_history_set_nowdate(); }
void FileHistoryMeshField::Write() { felib_cbind_file_history_write(); }
void FileHistoryMeshField::Finalize()
{
    felib_cbind_file_history_finalize();
    comp_num_ = 0;
}

}  // namespace file
}  // namespace FElib
