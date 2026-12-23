#include "scale_file_history_meshfield.hpp"

#include <algorithm>
#include <climits>
#include <stdexcept>
#include <type_traits>

// bind(C) routines in FElib/src/file/scale_cbind_file_history.F90
extern "C" {
void felib_cbind_file_history_setup();
void felib_cbind_file_history_set_nowdate();
void felib_cbind_file_history_set_dim(const char* dim_type, int ndims, const char* dims, const int* count);
void felib_cbind_file_history_set_axis(const char* name, const char* desc, const char* unit, const char* dim,
                                       const double* var, int n, int down);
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

//! FILE_HISTORY_Set_Dim of a dimension type (Fortran set_dimension + the loop
//! of set_dim_axis*): the type and the names of the dimensions get the postfix.
void SetDim(const std::string& type, const std::vector<std::string>& dims, const std::vector<int>& count,
            const std::string& postfix)
{
    std::string names;
    for (const std::string& d : dims) names += (names.empty() ? "" : " ") + d + postfix;
    felib_cbind_file_history_set_dim((type + postfix).c_str(), static_cast<int>(dims.size()), names.c_str(),
                                     count.data());
}

void SetAxis(const mesh::MeshDimInfo& di, const std::string& postfix, const std::vector<double>& var)
{
    const std::string name = di.name + postfix;
    felib_cbind_file_history_set_axis(name.c_str(), di.desc.c_str(), di.unit.c_str(), name.c_str(), var.data(),
                                      ToInt(var.size()), di.positive_down ? 1 : 0);
}

}  // namespace

void FileHistoryMeshField::SetupIfFirst()
{
    // The first mesh also sets up FILE_HISTORY (FILE_HISTORY_meshfield_setup).
    if (comp_num_ == 0) felib_cbind_file_history_setup();
    ++comp_num_;
}

// ---- 1D ------------------------------------------------------------------------

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshBase1D& mesh, const std::string& dim_name_postfix)
    : mesh1D_(&mesh), postfix_(dim_name_postfix), ndim_(1)
{
    using mesh::MeshBase1D;
    const std::size_t np = static_cast<std::size_t>(mesh.RefElem().Np());
    // The size of the X dimension is that of the global mesh, as in Fortran
    // (File_common_meshfield_get_dims1D: NeG * Np).
    dims_size_[0] = static_cast<std::size_t>(mesh.NeG()) * np;
    const std::vector<int> count{ToInt(dims_size_[0])};

    // Dimensions (Fortran set_dim_axis1D): X and XT, both along the x dimension.
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase1D::kDimTypeID_X);
    SetDim("X", {dx.name}, count, postfix_);
    SetDim("XT", {dx.name}, count, postfix_);

    // Axis: the positions of the nodes, element by element
    // (File_common_meshfield_get_axis1D).
    std::vector<double> x(dims_size_[0], 0.0);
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
    SetAxis(dx, postfix_, x);

    SetupIfFirst();
}

void FileHistoryMeshField::Put(int hstid, const data::MeshField1D& field) const
{
    if (mesh1D_ == nullptr || &field.Mesh() != mesh1D_) {
        throw std::invalid_argument("FileHistoryMeshField::Put: the field " + field.VarName() +
                                    " is not on the mesh of this history component");
    }
    if (!Query(hstid)) return;

    // The host copy of a field is a mirror of the device data: refreshing it
    // does not change the field.
    const_cast<data::MeshField1D&>(field).UpdateHost();

    // File_common_meshfield_put_field1D_cartesbuf (without the uniform grid)
    const std::size_t np = static_cast<std::size_t>(mesh1D_->RefElem().Np());
    std::vector<double> buf(BufSize(), 0.0);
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
    felib_cbind_file_history_put1d(hstid, buf.data(), ToInt(buf.size()));
}

// ---- 2D ------------------------------------------------------------------------

void FileHistoryMeshField::ArrangeLocalMeshes(const mesh::MeshRectDom2D& mesh)
{
    const int nlocal = mesh.LocalMeshNum();
    const int nprcx = mesh.NprcX();

    // The rectangle of the tiles of the local meshes (tile t = i + j*NprcX).
    int imin = INT_MAX, imax = INT_MIN, jmin = INT_MAX, jmax = INT_MIN;
    for (int n = 0; n < nlocal; ++n) {
        const int t = mesh.LocalMesh(n).TileID();
        imin = std::min(imin, t % nprcx);
        imax = std::max(imax, t % nprcx);
        jmin = std::min(jmin, t / nprcx);
        jmax = std::max(jmax, t / nprcx);
    }
    LocalGrid& g = grid_;
    g.ni = imax - imin + 1;
    g.nj = jmax - jmin + 1;
    g.lcid.assign(static_cast<std::size_t>(g.ni) * static_cast<std::size_t>(g.nj), -1);
    bool rect = (g.ni * g.nj == nlocal);
    for (int n = 0; n < nlocal && rect; ++n) {
        const int t = mesh.LocalMesh(n).TileID();
        int& id = g.lcid[static_cast<std::size_t>((t % nprcx - imin) + (t / nprcx - jmin) * g.ni)];
        rect = (id < 0);
        id = n;
    }
    if (!rect) {
        throw std::invalid_argument("FileHistoryMeshField: the local meshes of the process must form a rectangle of tiles");
    }
    const std::size_t nfp = static_cast<std::size_t>(mesh.RefElem2D().Nfp());
    auto lc_at = [&](int i, int j) -> const mesh::LocalMesh2D& {
        return mesh.LocalMesh(g.lcid[static_cast<std::size_t>(i + j * g.ni)]);
    };

    // Sizes and offsets of the columns / rows (File_common_meshfield_get_dims2D/3D).
    g.xs.assign(static_cast<std::size_t>(g.ni) + 1, 0);
    g.ys.assign(static_cast<std::size_t>(g.nj) + 1, 0);
    for (int i = 0; i < g.ni; ++i) g.xs[i + 1] = g.xs[i] + static_cast<std::size_t>(lc_at(i, 0).NeX()) * nfp;
    for (int j = 0; j < g.nj; ++j) g.ys[j + 1] = g.ys[j] + static_cast<std::size_t>(lc_at(0, j).NeY()) * nfp;
    dims_size_[0] = g.xs[g.ni];
    dims_size_[1] = g.ys[g.nj];
}

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshRectDom2D& mesh, const std::string& dim_name_postfix)
    : mesh2D_(&mesh), postfix_(dim_name_postfix), ndim_(2)
{
    using mesh::MeshBase2D;
    ArrangeLocalMeshes(mesh);
    const LocalGrid& g = grid_;
    const std::size_t nfp = static_cast<std::size_t>(mesh.RefElem2D().Nfp());
    auto lc_at = [&](int i, int j) -> const mesh::LocalMesh2D& {
        return mesh.LocalMesh(g.lcid[static_cast<std::size_t>(i + j * g.ni)]);
    };
    const int cx = ToInt(dims_size_[0]), cy = ToInt(dims_size_[1]);

    // Dimensions (Fortran set_dim_axis2D, in the order of the dimension types).
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase2D::kDimTypeID_X);
    const mesh::MeshDimInfo& dy = mesh.DimInfo(MeshBase2D::kDimTypeID_Y);
    SetDim("X", {dx.name}, {cx}, postfix_);
    SetDim("Y", {dy.name}, {cy}, postfix_);
    SetDim("XY", {dx.name, dy.name}, {cx, cy}, postfix_);
    SetDim("XYT", {dx.name, dy.name}, {cx, cy}, postfix_);

    // Axes: x of the nodes on the south face of the elements of the first
    // row, y of those on the west face of the first column
    // (File_common_meshfield_get_axis2D).
    const auto fmask = mesh.RefElem2D().Fmask();
    std::vector<double> x(dims_size_[0]), y(dims_size_[1]);
    for (int i = 0; i < g.ni; ++i) {
        const mesh::LocalMesh2D& lc = lc_at(i, 0);
        const auto pos = lc.pos_en();
        for (int ex = 0; ex < lc.NeX(); ++ex) {
            for (std::size_t p = 0; p < nfp; ++p) {
                x[g.xs[i] + p + static_cast<std::size_t>(ex) * nfp] =
                    pos(static_cast<std::size_t>(fmask(p, 0)), static_cast<std::size_t>(ex), 0);
            }
        }
    }
    for (int j = 0; j < g.nj; ++j) {
        const mesh::LocalMesh2D& lc = lc_at(0, j);
        const auto pos = lc.pos_en();
        for (int ey = 0; ey < lc.NeY(); ++ey) {
            const std::size_t ke = static_cast<std::size_t>(ey) * static_cast<std::size_t>(lc.NeX());
            for (std::size_t p = 0; p < nfp; ++p) {
                y[g.ys[j] + p + static_cast<std::size_t>(ey) * nfp] =
                    pos(static_cast<std::size_t>(fmask(p, 3)), ke, 1);
            }
        }
    }
    SetAxis(dx, postfix_, x);
    SetAxis(dy, postfix_, y);

    SetupIfFirst();
}

void FileHistoryMeshField::Put(int hstid, const data::MeshField2D& field) const
{
    if (mesh2D_ == nullptr || &field.Mesh() != static_cast<const mesh::MeshBase2D*>(mesh2D_)) {
        throw std::invalid_argument("FileHistoryMeshField::Put: the field " + field.VarName() +
                                    " is not on the mesh of this history component");
    }
    if (!Query(hstid)) return;
    const_cast<data::MeshField2D&>(field).UpdateHost();

    // File_common_meshfield_put_field2D_cartesbuf (without the uniform grid):
    // node (i2, j2) of element (i1, j1) of the local mesh at column i, row j
    // goes to (xs[i] + i2 + i1*Nfp, ys[j] + j2 + j1*Nfp).
    const std::size_t nfp = static_cast<std::size_t>(mesh2D_->RefElem2D().Nfp());
    const std::size_t nx = dims_size_[0];
    std::vector<double> buf(dims_size_[0] * dims_size_[1], 0.0);  // also for a 3D mesh
    const LocalGrid& g = grid_;
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const int n = g.lcid[static_cast<std::size_t>(i + j * g.ni)];
            const mesh::LocalMesh2D& lc = mesh2D_->LocalMesh(n);
            const auto val = field.Local(n).val();
            const std::size_t nex = static_cast<std::size_t>(lc.NeX());
            const std::size_t ney = static_cast<std::size_t>(lc.NeY());
            for (std::size_t j1 = 0; j1 < ney; ++j1) {
                for (std::size_t i1 = 0; i1 < nex; ++i1) {
                    const std::size_t ke = i1 + j1 * nex;
                    for (std::size_t j2 = 0; j2 < nfp; ++j2) {
                        const std::size_t jj = g.ys[j] + j2 + j1 * nfp;
                        for (std::size_t i2 = 0; i2 < nfp; ++i2) {
                            buf[g.xs[i] + i2 + i1 * nfp + jj * nx] = val(i2 + j2 * nfp, ke);
                        }
                    }
                }
            }
        }
    }
    felib_cbind_file_history_put2d(hstid, buf.data(), ToInt(dims_size_[0]), ToInt(dims_size_[1]));
}

// ---- 3D ------------------------------------------------------------------------

FileHistoryMeshField::FileHistoryMeshField(const mesh::MeshCubeDom3D& mesh, const std::string& dim_name_postfix)
    : mesh2D_(&mesh.MeshRect2D()), mesh3D_(&mesh), postfix_(dim_name_postfix), ndim_(3)
{
    using mesh::MeshBase3D;
    // x and y: the local meshes on their tiles, as in 2D (the 2D reference
    // element has Nfp = Nnode_h1D nodes on a face).
    ArrangeLocalMeshes(mesh.MeshRect2D());
    const LocalGrid& g = grid_;
    auto lc_at = [&](int i, int j) -> const mesh::LocalMesh3D& {
        return mesh.LocalMesh(g.lcid[static_cast<std::size_t>(i + j * g.ni)]);
    };
    const element::ElementBase3D& elem = mesh.RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(elem.Nnode_h1D());
    const std::size_t nv = static_cast<std::size_t>(elem.Nnode_v());
    // z: the whole column (NprcZ = 1: a single layer of local meshes).
    dims_size_[2] = static_cast<std::size_t>(lc_at(0, 0).NeZ()) * nv;
    const int cx = ToInt(dims_size_[0]), cy = ToInt(dims_size_[1]), cz = ToInt(dims_size_[2]);

    // Dimensions (Fortran set_dim_axis3D, in the order of the dimension types
    // of File_common_meshfield_get_dims3D, which gives the type XY to XYT).
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase3D::kDimTypeID_X);
    const mesh::MeshDimInfo& dy = mesh.DimInfo(MeshBase3D::kDimTypeID_Y);
    const mesh::MeshDimInfo& dz = mesh.DimInfo(MeshBase3D::kDimTypeID_Z);
    SetDim("X", {dx.name}, {cx}, postfix_);
    SetDim("Y", {dy.name}, {cy}, postfix_);
    SetDim("Z", {dz.name}, {cz}, postfix_);
    SetDim("ZT", {dz.name}, {cz}, postfix_);
    SetDim("XY", {dx.name, dy.name}, {cx, cy}, postfix_);
    SetDim("XY", {dx.name, dy.name}, {cx, cy}, postfix_);
    SetDim("XYZ", {dx.name, dy.name, dz.name}, {cx, cy, cz}, postfix_);
    SetDim("XYZT", {dx.name, dy.name, dz.name}, {cx, cy, cz}, postfix_);

    // Axes (File_common_meshfield_get_axis3D): x of the bottom nodes on the
    // south face of the elements of the first row and layer, y of those on
    // the west face of the first column and layer, z of the nodes of the
    // first vertical line of the elements of the first column and row.
    const auto fmask_h = elem.Fmask_h();
    const auto colmask = elem.Colmask();
    std::vector<double> x(dims_size_[0]), y(dims_size_[1]), z(dims_size_[2]);
    for (int i = 0; i < g.ni; ++i) {
        const mesh::LocalMesh3D& lc = lc_at(i, 0);
        const auto pos = lc.pos_en();
        for (int ex = 0; ex < lc.NeX(); ++ex) {
            for (std::size_t p = 0; p < nh; ++p) {
                x[g.xs[i] + p + static_cast<std::size_t>(ex) * nh] =
                    pos(static_cast<std::size_t>(fmask_h(p, 0)), static_cast<std::size_t>(ex), 0);
            }
        }
    }
    for (int j = 0; j < g.nj; ++j) {
        const mesh::LocalMesh3D& lc = lc_at(0, j);
        const auto pos = lc.pos_en();
        for (int ey = 0; ey < lc.NeY(); ++ey) {
            const std::size_t ke = static_cast<std::size_t>(ey) * static_cast<std::size_t>(lc.NeX());
            for (std::size_t p = 0; p < nh; ++p) {
                y[g.ys[j] + p + static_cast<std::size_t>(ey) * nh] = pos(static_cast<std::size_t>(fmask_h(p, 3)), ke, 1);
            }
        }
    }
    {
        const mesh::LocalMesh3D& lc = lc_at(0, 0);
        const auto pos = lc.pos_en();
        const std::size_t nexy = static_cast<std::size_t>(lc.NeX()) * static_cast<std::size_t>(lc.NeY());
        for (int ez = 0; ez < lc.NeZ(); ++ez) {
            const std::size_t ke = static_cast<std::size_t>(ez) * nexy;
            for (std::size_t p = 0; p < nv; ++p) {
                z[p + static_cast<std::size_t>(ez) * nv] = pos(static_cast<std::size_t>(colmask(p, 0)), ke, 2);
            }
        }
    }
    SetAxis(dx, postfix_, x);
    SetAxis(dy, postfix_, y);
    SetAxis(dz, postfix_, z);

    SetupIfFirst();
}

void FileHistoryMeshField::Put(int hstid, const data::MeshField3D& field) const
{
    if (mesh3D_ == nullptr || &field.Mesh() != static_cast<const mesh::MeshBase3D*>(mesh3D_)) {
        throw std::invalid_argument("FileHistoryMeshField::Put: the field " + field.VarName() +
                                    " is not on the mesh of this history component");
    }
    if (!Query(hstid)) return;
    const_cast<data::MeshField3D&>(field).UpdateHost();

    // File_common_meshfield_put_field3D_cartesbuf (without the uniform grid):
    // node (i2, j2, k2) of element (i1, j1, k1) of the local mesh at column i,
    // row j goes to (xs[i] + i2 + i1*Nnode_h1D, ys[j] + j2 + j1*Nnode_h1D, k2 + k1*Nnode_v).
    const element::ElementBase3D& elem = mesh3D_->RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(elem.Nnode_h1D());
    const std::size_t nv = static_cast<std::size_t>(elem.Nnode_v());
    const std::size_t nx = dims_size_[0], ny = dims_size_[1];
    std::vector<double> buf(BufSize(), 0.0);
    const LocalGrid& g = grid_;
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const int n = g.lcid[static_cast<std::size_t>(i + j * g.ni)];
            const mesh::LocalMesh3D& lc = mesh3D_->LocalMesh(n);
            const auto val = field.Local(n).val();
            const std::size_t nex = static_cast<std::size_t>(lc.NeX());
            const std::size_t ney = static_cast<std::size_t>(lc.NeY());
            const std::size_t nez = static_cast<std::size_t>(lc.NeZ());
            for (std::size_t k1 = 0; k1 < nez; ++k1) {
                for (std::size_t j1 = 0; j1 < ney; ++j1) {
                    for (std::size_t i1 = 0; i1 < nex; ++i1) {
                        const std::size_t ke = i1 + j1 * nex + k1 * nex * ney;
                        for (std::size_t k2 = 0; k2 < nv; ++k2) {
                            const std::size_t kk = k2 + k1 * nv;
                            for (std::size_t j2 = 0; j2 < nh; ++j2) {
                                const std::size_t jj = g.ys[j] + j2 + j1 * nh;
                                for (std::size_t i2 = 0; i2 < nh; ++i2) {
                                    buf[g.xs[i] + i2 + i1 * nh + (jj + kk * ny) * nx] =
                                        val(i2 + j2 * nh + k2 * nh * nh, ke);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    felib_cbind_file_history_put3d(hstid, buf.data(), ToInt(dims_size_[0]), ToInt(dims_size_[1]),
                                   ToInt(dims_size_[2]));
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
