#include "scale_file_history_meshfield.hpp"

#include <stdexcept>
#include <type_traits>

// bind(C) routines in FElib/src/file/scale_cbind_file_history.F90
extern "C" {
void felib_cbind_file_history_setup();
void felib_cbind_file_history_set_nowdate();
void felib_cbind_file_history_set_dim(const char* dim_type, int ndims, const char* dims, const int* count);
void felib_cbind_file_history_set_axis(const char* name, const char* desc, const char* unit, const char* dim,
                                       const double* var, int n);
void felib_cbind_file_history_reg(const char* name, const char* desc, const char* unit, const char* dim_type,
                                  int* itemid);
void felib_cbind_file_history_query(int itemid, int* do_put);
void felib_cbind_file_history_put1d(int itemid, const double* var, int n);
void felib_cbind_file_history_write();
void felib_cbind_file_history_finalize();
}

namespace FElib {
namespace file {

static_assert(std::is_same_v<Real, double>, "the C binding passes double");

int FileHistoryMeshField::comp_num_ = 0;

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshBase1D& mesh, const std::string& dim_name_postfix)
    : mesh1D_(&mesh), postfix_(dim_name_postfix)
{
    using mesh::MeshBase1D;
    const std::size_t np = static_cast<std::size_t>(mesh.RefElem().Np());
    // The size of the X dimension is that of the global mesh, as in Fortran
    // (File_common_meshfield_get_dims1D: NeG * Np).
    buf_size_ = static_cast<std::size_t>(mesh.NeG()) * np;
    const int count = static_cast<int>(buf_size_);

    // Dimensions (Fortran set_dim_axis1D): X and XT, both along the x dimension.
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase1D::kDimTypeID_X);
    const std::string xname = dx.name + postfix_;
    felib_cbind_file_history_set_dim(("X" + postfix_).c_str(), 1, xname.c_str(), &count);
    felib_cbind_file_history_set_dim(("XT" + postfix_).c_str(), 1, xname.c_str(), &count);

    // Axis: the positions of the nodes, element by element
    // (File_common_meshfield_get_axis1D).
    std::vector<double> x(buf_size_, 0.0);
    std::size_t i0 = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const mesh::LocalMesh1D& lc = mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const std::size_t ne = static_cast<std::size_t>(lc.Ne());
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t p = 0; p < np; ++p) {
                if (i0 + p + ke * np < x.size()) x[i0 + p + ke * np] = pos(p, ke, 0);
            }
        }
        i0 += ne * np;
    }
    felib_cbind_file_history_set_axis(xname.c_str(), dx.desc.c_str(), dx.unit.c_str(), xname.c_str(), x.data(),
                                      count);

    // The first mesh also sets up FILE_HISTORY (FILE_HISTORY_meshfield_setup).
    if (comp_num_ == 0) felib_cbind_file_history_setup();
    ++comp_num_;
}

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

void FileHistoryMeshField::Put(int hstid, const data::MeshField1D& field) const
{
    if (&field.Mesh() != mesh1D_) {
        throw std::invalid_argument("FileHistoryMeshField::Put: the field " + field.VarName() +
                                    " is not on the mesh of this history component");
    }
    if (!Query(hstid)) return;

    // The host copy of a field is a mirror of the device data: refreshing it
    // does not change the field.
    const_cast<data::MeshField1D&>(field).UpdateHost();

    // File_common_meshfield_put_field1D_cartesbuf (without the uniform grid)
    const std::size_t np = static_cast<std::size_t>(mesh1D_->RefElem().Np());
    std::vector<double> buf(buf_size_, 0.0);
    std::size_t i0 = 0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto val = field.Local(n).val();
        const std::size_t ne = static_cast<std::size_t>(mesh1D_->LocalMesh(n).Ne());
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t p = 0; p < np; ++p) {
                if (i0 + p + ke * np < buf.size()) buf[i0 + p + ke * np] = val(p, ke);
            }
        }
        i0 += ne * np;
    }
    felib_cbind_file_history_put1d(hstid, buf.data(), static_cast<int>(buf.size()));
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
