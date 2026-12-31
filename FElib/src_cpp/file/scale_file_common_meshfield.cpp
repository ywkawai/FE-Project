#include "scale_file_common_meshfield.hpp"

#include <algorithm>
#include <climits>
#include <stdexcept>
#include <type_traits>

#include "mesh/scale_mesh_cubedspheredom2d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

namespace FElib {
namespace file {

namespace {

int ToInt(std::size_t n)
{
    if (n > static_cast<std::size_t>(INT_MAX)) {
        throw std::invalid_argument("MeshFieldFileLayout: a dimension is too large for the files");
    }
    return static_cast<int>(n);
}

template <typename FieldT, typename MeshT>
void CheckMesh(const FieldT& field, const MeshT* mesh, const char* what)
{
    using BaseT = std::decay_t<decltype(field.Mesh())>;  // MeshBase1D/2D/3D
    if (mesh == nullptr || static_cast<const BaseT*>(mesh) != &field.Mesh()) {
        throw std::invalid_argument(std::string("MeshFieldFileLayout::") + what + ": the field " + field.VarName() +
                                    " is not on the mesh of the layout");
    }
}

constexpr std::size_t kPanelNum = 6;  // panels of the cubed sphere

}  // namespace

int MeshFieldFileLayout::AxisStart(int d) const
{
    if (!aggregate_) return 1;
    for (int n = 0; n < ndim_; ++n) {
        if (n != d && dims_start_[static_cast<std::size_t>(n)] > 0) return -1;
    }
    return ToInt(dims_start_.at(static_cast<std::size_t>(d))) + 1;
}

int MeshFieldFileLayout::StackedYAxisStart() const
{
    // The layout of the 2D fields of the horizontal plane, where the panels are stacked in y.
    return layout2D_->AxisStart(1);
}

void MeshFieldFileLayout::SetDimension(int id, const mesh::MeshDimInfo& di, const std::string& type,
                                       const std::vector<int>& axes,
                                       const std::array<const mesh::MeshDimInfo*, 3>& xyz, bool positive_down)
{
    FileDimInfo& d = dimsinfo_.at(static_cast<std::size_t>(id));
    d.name = di.name + postfix_;
    d.unit = di.unit;
    d.desc = di.desc;
    d.type = type + postfix_;
    d.ndim = static_cast<int>(axes.size());
    d.size = 1;
    for (std::size_t n = 0; n < axes.size(); ++n) {
        const std::size_t a = static_cast<std::size_t>(axes[n]);
        d.dims[n] = xyz[a]->name + postfix_;
        d.count[n] = ToInt(dims_size_[a]);
        d.size *= dims_size_[a];
        d.gsize[n] = ToInt(dims_gsize_[a]);
        d.start[n] = ToInt(dims_start_[a]) + 1;
        d.positive_down[n] = positive_down;
    }
}

// ---- 1D ------------------------------------------------------------------------

MeshFieldFileLayout::MeshFieldFileLayout(const mesh::MeshBase1D& mesh, const std::string& dim_name_postfix, bool aggregate)
    : mesh1D_(&mesh), postfix_(dim_name_postfix), ndim_(1), aggregate_(aggregate)
{
    using mesh::MeshBase1D;
    const std::size_t np = static_cast<std::size_t>(mesh.RefElem().Np());
    // The size of the X dimension is that of the global mesh, as in Fortran
    // (File_common_meshfield_get_dims1D: NeG * Np).
    dims_size_[0] = static_cast<std::size_t>(mesh.NeG()) * np;
    // The aggregated file is supported only with a single process.
    dims_gsize_[0] = (mesh.PrcNum() == 1) ? dims_size_[0] : 0;
    if (aggregate && dims_gsize_[0] == 0) {
        throw std::invalid_argument(
            "MeshFieldFileLayout: the aggregated file is not supported for the 1D mesh with several processes");
    }

    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase1D::kDimTypeID_X);
    const std::array<const mesh::MeshDimInfo*, 3> xyz{&dx, nullptr, nullptr};
    dimsinfo_.resize(MeshBase1D::kDimTypeNum);
    SetDimension(MeshBase1D::kDimTypeID_X, dx, "X", {0}, xyz);
    SetDimension(MeshBase1D::kDimTypeID_XT, mesh.DimInfo(MeshBase1D::kDimTypeID_XT), "XT", {0}, xyz);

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
    axis_.push_back(std::move(x));
}

void MeshFieldFileLayout::PutField(const data::MeshField1D& field, double* buf) const
{
    CheckMesh(field, mesh1D_, "PutField");
    // File_common_meshfield_put_field1D_cartesbuf (without the uniform grid)
    const std::size_t np = static_cast<std::size_t>(mesh1D_->RefElem().Np());
    const std::size_t n_buf = dims_size_[0];
    std::fill(buf, buf + n_buf, 0.0);
    std::size_t i0 = 0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto val = field.Local(n).val();
        const std::size_t ne = static_cast<std::size_t>(mesh1D_->LocalMesh(n).Ne());
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t p = 0; p < np; ++p) {
                if (i0 + p + ke * np < n_buf) buf[i0 + p + ke * np] = val(p, ke);
            }
        }
        i0 += ne * np;
    }
}

void MeshFieldFileLayout::SetField(const double* buf, data::MeshField1D& field) const
{
    CheckMesh(field, mesh1D_, "SetField");
    // File_common_meshfield_set_cartesbuf_field1D: the local meshes one after another.
    std::size_t i0 = 0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const mesh::LocalMesh1D& lc = mesh1D_->LocalMesh(n);
        const std::size_t ne_np = static_cast<std::size_t>(lc.Ne()) * static_cast<std::size_t>(lc.RefElem().Np());
        if (i0 + ne_np > dims_size_[0]) {
            throw std::invalid_argument("MeshFieldFileLayout::SetField: the local meshes are beyond the X dimension");
        }
        SetLocal(lc, buf, i0, field.Local(n).val());
        i0 += ne_np;
    }
}

void MeshFieldFileLayout::SetLocal(const mesh::LocalMesh1D& lc, const double* buf, std::size_t i0_s,
                                   utility::HostView<Real, 2> val)
{
    const std::size_t np = static_cast<std::size_t>(lc.RefElem().Np());
    const std::size_t ne = static_cast<std::size_t>(lc.Ne());
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) val(p, ke) = buf[i0_s + p + ke * np];
    }
}

// ---- 2D ------------------------------------------------------------------------

void MeshFieldFileLayout::ArrangeLocalMeshes(const mesh::MeshBase2D& mesh)
{
    const int nlocal = mesh.LocalMeshNum();
    const int nprcx = mesh.NprcX(), nprcy = mesh.NprcY();

    // The box of the tiles of the local meshes (tile t = i + (j + panel*NprcY)*NprcX).
    struct Tile {
        int i, j, p;
    };
    const auto tile = [&](int n) {
        const int t = mesh.LocalMesh(n).TileID();
        return Tile{t % nprcx, t / nprcx % nprcy, t / (nprcx * nprcy)};
    };
    Tile lo{INT_MAX, INT_MAX, INT_MAX}, hi{INT_MIN, INT_MIN, INT_MIN};
    for (int n = 0; n < nlocal; ++n) {
        const Tile t = tile(n);
        lo = {std::min(lo.i, t.i), std::min(lo.j, t.j), std::min(lo.p, t.p)};
        hi = {std::max(hi.i, t.i), std::max(hi.j, t.j), std::max(hi.p, t.p)};
    }
    LocalGrid& g = grid_;
    const int nj = hi.j - lo.j + 1, np = hi.p - lo.p + 1;
    g.ni = hi.i - lo.i + 1;
    g.nj = (ndim_ == 2) ? nj * np : nj;
    g.nk = (ndim_ == 2) ? 1 : np;
    g.lcid.assign(static_cast<std::size_t>(g.ni) * static_cast<std::size_t>(nj * np), -1);
    bool rect = (g.ni * nj * np == nlocal);
    for (int n = 0; n < nlocal && rect; ++n) {
        const Tile t = tile(n);
        int& id = g.lcid[static_cast<std::size_t>(t.i - lo.i + (t.j - lo.j + (t.p - lo.p) * nj) * g.ni)];
        rect = (id < 0);
        id = n;
    }
    if (!rect) {
        throw std::invalid_argument(
            "MeshFieldFileLayout: the local meshes of the process must form a rectangle of tiles (the same one on each "
            "of their panels)");
    }
    const std::size_t nfp = static_cast<std::size_t>(mesh.RefElem2D().Nfp());

    // Sizes and offsets of the columns / rows (File_common_meshfield_get_dims2D/3D).
    g.xs.assign(static_cast<std::size_t>(g.ni) + 1, 0);
    g.ys.assign(static_cast<std::size_t>(g.nj) + 1, 0);
    for (int i = 0; i < g.ni; ++i) {
        g.xs[i + 1] = g.xs[i] + static_cast<std::size_t>(mesh.LocalMesh(g.At(i, 0)).NeX()) * nfp;
    }
    for (int j = 0; j < g.nj; ++j) {
        g.ys[j + 1] = g.ys[j] + static_cast<std::size_t>(mesh.LocalMesh(g.At(0, j)).NeY()) * nfp;
    }
    dims_size_[0] = g.xs[g.ni];
    dims_size_[1] = g.ys[g.nj];

    // Position in the global domain. On the cubed sphere, the panels are stacked in y in 2D (in z in 3D: see the
    // constructor), as in the file of a process with all the panels.
    const std::size_t nx = static_cast<std::size_t>(mesh.LocalMesh(0).NeX()) * nfp;
    const std::size_t ny = static_cast<std::size_t>(mesh.LocalMesh(0).NeY()) * nfp;
    dims_gsize_[0] = static_cast<std::size_t>(nprcx) * nx;
    dims_gsize_[1] = static_cast<std::size_t>(nprcy) * ny;
    dims_start_[0] = static_cast<std::size_t>(lo.i) * nx;
    dims_start_[1] = static_cast<std::size_t>(lo.j) * ny;
    if (ndim_ == 2 && dynamic_cast<const mesh::MeshCubedSphereDom2D*>(&mesh)) {
        dims_start_[1] += static_cast<std::size_t>(lo.p) * dims_gsize_[1];
        dims_gsize_[1] *= kPanelNum;
    }
}

MeshFieldFileLayout::MeshFieldFileLayout(const mesh::MeshBase2D& mesh, const std::string& dim_name_postfix, bool aggregate)
    : mesh2D_(&mesh), postfix_(dim_name_postfix), ndim_(2), aggregate_(aggregate)
{
    using mesh::MeshBase2D;
    ArrangeLocalMeshes(mesh);
    const LocalGrid& g = grid_;
    const std::size_t nfp = static_cast<std::size_t>(mesh.RefElem2D().Nfp());
    auto lc_at = [&](int i, int j) -> const mesh::LocalMesh2D& {
        return mesh.LocalMesh(g.At(i, j));
    };

    // Dimension types (File_common_meshfield_get_dims2D).
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase2D::kDimTypeID_X);
    const mesh::MeshDimInfo& dy = mesh.DimInfo(MeshBase2D::kDimTypeID_Y);
    const std::array<const mesh::MeshDimInfo*, 3> xyz{&dx, &dy, nullptr};
    dimsinfo_.resize(MeshBase2D::kDimTypeNum);
    SetDimension(MeshBase2D::kDimTypeID_X, dx, "X", {0}, xyz);
    SetDimension(MeshBase2D::kDimTypeID_Y, dy, "Y", {1}, xyz);
    SetDimension(MeshBase2D::kDimTypeID_XY, mesh.DimInfo(MeshBase2D::kDimTypeID_XY), "XY", {0, 1}, xyz);
    SetDimension(MeshBase2D::kDimTypeID_XYT, mesh.DimInfo(MeshBase2D::kDimTypeID_XYT), "XYT", {0, 1}, xyz);

    // Axes: x of the nodes on the south face of the elements of the first
    // row, y of those on the west face of the first column
    // (File_common_meshfield_get_axis2D), shifted by the panel.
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
        const Real y0 = static_cast<Real>(lc.PanelID()) * (mesh.ymax_gl() - mesh.ymin_gl());
        for (int ey = 0; ey < lc.NeY(); ++ey) {
            const std::size_t ke = static_cast<std::size_t>(ey) * static_cast<std::size_t>(lc.NeX());
            for (std::size_t p = 0; p < nfp; ++p) {
                y[g.ys[j] + p + static_cast<std::size_t>(ey) * nfp] =
                    pos(static_cast<std::size_t>(fmask(p, 3)), ke, 1) + y0;
            }
        }
    }
    axis_.push_back(std::move(x));
    axis_.push_back(std::move(y));
}

void MeshFieldFileLayout::PutField(const data::MeshField2D& field, double* buf) const
{
    CheckMesh(field, mesh2D_, "PutField");
    if (layout2D_) return layout2D_->PutField(field, buf);
    // File_common_meshfield_put_field2D_cartesbuf (without the uniform grid):
    // node (i2, j2) of element (i1, j1) of the local mesh at column i, row j
    // goes to (xs[i] + i2 + i1*Nfp, ys[j] + j2 + j1*Nfp).
    const std::size_t nfp = static_cast<std::size_t>(mesh2D_->RefElem2D().Nfp());
    const std::size_t nx = dims_size_[0];
    const LocalGrid& g = grid_;
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const int n = g.At(i, j);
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
}

void MeshFieldFileLayout::SetField(const double* buf, data::MeshField2D& field) const
{
    CheckMesh(field, mesh2D_, "SetField");
    if (layout2D_) return layout2D_->SetField(buf, field);
    // File_common_meshfield_set_cartesbuf_field2D
    const LocalGrid& g = grid_;
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const int n = g.At(i, j);
            SetLocal(mesh2D_->LocalMesh(n), buf, dims_size_[0], g.xs[i], g.ys[j], field.Local(n).val());
        }
    }
}

void MeshFieldFileLayout::SetLocal(const mesh::LocalMesh2D& lc, const double* buf, std::size_t nx, std::size_t i0_s,
                                   std::size_t j0_s, utility::HostView<Real, 2> val)
{
    const std::size_t nfp = static_cast<std::size_t>(lc.RefElem2D().Nfp());
    const std::size_t nex = static_cast<std::size_t>(lc.NeX());
    const std::size_t ney = static_cast<std::size_t>(lc.NeY());
    for (std::size_t j1 = 0; j1 < ney; ++j1) {
        for (std::size_t i1 = 0; i1 < nex; ++i1) {
            const std::size_t ke = i1 + j1 * nex;
            for (std::size_t j2 = 0; j2 < nfp; ++j2) {
                const std::size_t jj = j0_s + j2 + j1 * nfp;
                for (std::size_t i2 = 0; i2 < nfp; ++i2) {
                    val(i2 + j2 * nfp, ke) = buf[i0_s + i2 + i1 * nfp + jj * nx];
                }
            }
        }
    }
}

// ---- 3D ------------------------------------------------------------------------

MeshFieldFileLayout::MeshFieldFileLayout(const mesh::MeshBase3D& mesh, const std::string& dim_name_postfix, bool aggregate)
    : mesh2D_(&mesh.Mesh2D()), mesh3D_(&mesh), postfix_(dim_name_postfix), ndim_(3), aggregate_(aggregate)
{
    using mesh::MeshBase3D;
    // x and y: the local meshes on their tiles, as in 2D (the 2D reference
    // element has Nfp = Nnode_h1D nodes on a face).
    ArrangeLocalMeshes(mesh.Mesh2D());
    LocalGrid& g = grid_;
    auto lc_at = [&](int i, int j) -> const mesh::LocalMesh3D& {
        return mesh.LocalMesh(g.At(i, j));
    };
    const element::ElementBase3D& elem = mesh.RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(elem.Nnode_h1D());
    const std::size_t nv = static_cast<std::size_t>(elem.Nnode_v());
    // z: the whole column (NprcZ = 1: a single layer of local meshes) of each panel.
    g.zs.assign(static_cast<std::size_t>(g.nk) + 1, 0);
    for (int k = 0; k < g.nk; ++k) {
        g.zs[k + 1] = g.zs[k] + static_cast<std::size_t>(mesh.LocalMesh(g.At(0, 0, k)).NeZ()) * nv;
    }
    dims_size_[2] = g.zs[g.nk];
    const bool is_cubedsphere = dynamic_cast<const mesh::MeshCubedSphereDom3D*>(&mesh) != nullptr;
    dims_gsize_[2] = is_cubedsphere ? kPanelNum * g.zs[1] : dims_size_[2];
    dims_start_[2] = static_cast<std::size_t>(mesh.LocalMesh(g.At(0, 0)).PanelID()) * g.zs[1];

    // Dimension types (File_common_meshfield_get_dims3D, which gives the type
    // XY to XYT).
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase3D::kDimTypeID_X);
    const mesh::MeshDimInfo& dy = mesh.DimInfo(MeshBase3D::kDimTypeID_Y);
    const mesh::MeshDimInfo& dz = mesh.DimInfo(MeshBase3D::kDimTypeID_Z);
    const std::array<const mesh::MeshDimInfo*, 3> xyz{&dx, &dy, &dz};
    dimsinfo_.resize(MeshBase3D::kDimTypeNum);
    SetDimension(MeshBase3D::kDimTypeID_X, dx, "X", {0}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_Y, dy, "Y", {1}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_Z, dz, "Z", {2}, xyz, dz.positive_down);
    if (is_cubedsphere) {
        // The value of the axis is shifted for each panel (see below).
        dimsinfo_[static_cast<std::size_t>(MeshBase3D::kDimTypeID_Z)].desc += " + (panel ID - 1)*(zmax - zmin)";
    }
    SetDimension(MeshBase3D::kDimTypeID_ZT, mesh.DimInfo(MeshBase3D::kDimTypeID_ZT), "ZT", {2}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XY, mesh.DimInfo(MeshBase3D::kDimTypeID_XY), "XY", {0, 1}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XYT, mesh.DimInfo(MeshBase3D::kDimTypeID_XYT), "XY", {0, 1}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XYZ, mesh.DimInfo(MeshBase3D::kDimTypeID_XYZ), "XYZ", {0, 1, 2}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XYZT, mesh.DimInfo(MeshBase3D::kDimTypeID_XYZT), "XYZT", {0, 1, 2}, xyz);
    if (g.nk > 1 || (is_cubedsphere && aggregate)) {
        layout2D_ = std::make_shared<const MeshFieldFileLayout>(mesh.Mesh2D(), postfix_, aggregate);
        y_stacked_info_ = layout2D_->DimsInfo()[static_cast<std::size_t>(mesh::MeshBase2D::kDimTypeID_Y)];
        y_stacked_info_.name = "y_stacked" + postfix_;
        y_stacked_info_.desc += " + (panel ID - 1)*pi/2";
        y_stacked_info_.dims[0] = y_stacked_info_.name;
        for (const int id : {MeshBase3D::kDimTypeID_XY, MeshBase3D::kDimTypeID_XYT}) {
            FileDimInfo& d = dimsinfo_[static_cast<std::size_t>(id)];
            d.dims[1] = y_stacked_info_.name;
            d.count[1] = y_stacked_info_.count[0];
            d.gsize[1] = y_stacked_info_.gsize[0];
            d.start[1] = y_stacked_info_.start[0];
            d.size = dims_size_[0] * y_stacked_info_.size;
        }
    }

    // Axes (File_common_meshfield_get_axis3D): x of the bottom nodes on the
    // south face of the elements of the first row and layer, y of those on
    // the west face of the first column and layer, z of the nodes of the
    // first vertical line of the elements of the first column and row,
    // shifted by the panel.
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
                y[g.ys[j] + p + static_cast<std::size_t>(ey) * nh] =
                    pos(static_cast<std::size_t>(fmask_h(p, 3)), ke, 1);
            }
        }
    }
    for (int k = 0; k < g.nk; ++k) {
        const mesh::LocalMesh3D& lc = mesh.LocalMesh(g.At(0, 0, k));
        const Real z0 = static_cast<Real>(lc.PanelID()) * (mesh.zmax_gl() - mesh.zmin_gl());
        const auto pos = lc.pos_en();
        const std::size_t nexy = static_cast<std::size_t>(lc.NeX()) * static_cast<std::size_t>(lc.NeY());
        for (int ez = 0; ez < lc.NeZ(); ++ez) {
            const std::size_t ke = static_cast<std::size_t>(ez) * nexy;
            for (std::size_t p = 0; p < nv; ++p) {
                z[g.zs[k] + p + static_cast<std::size_t>(ez) * nv] =
                    pos(static_cast<std::size_t>(colmask(p, 0)), ke, 2) + z0;
            }
        }
    }
    axis_.push_back(std::move(x));
    axis_.push_back(std::move(y));
    axis_.push_back(std::move(z));
}

void MeshFieldFileLayout::PutField(const data::MeshField3D& field, double* buf) const
{
    CheckMesh(field, mesh3D_, "PutField");
    // File_common_meshfield_put_field3D_cartesbuf (without the uniform grid):
    // node (i2, j2, k2) of element (i1, j1, k1) of the local mesh at column i,
    // row j, level k goes to (xs[i] + i2 + i1*Nnode_h1D, ys[j] + j2 + j1*Nnode_h1D, zs[k] + k2 + k1*Nnode_v).
    const element::ElementBase3D& elem = mesh3D_->RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(elem.Nnode_h1D());
    const std::size_t nv = static_cast<std::size_t>(elem.Nnode_v());
    const std::size_t nx = dims_size_[0], ny = dims_size_[1];
    const LocalGrid& g = grid_;
    for (int k = 0; k < g.nk; ++k) {
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                const int n = g.At(i, j, k);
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
                                const std::size_t kk = g.zs[k] + k2 + k1 * nv;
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
    }
}

void MeshFieldFileLayout::SetField(const double* buf, data::MeshField3D& field) const
{
    CheckMesh(field, mesh3D_, "SetField");
    // File_common_meshfield_set_cartesbuf_field3D
    const LocalGrid& g = grid_;
    for (int k = 0; k < g.nk; ++k) {
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                const int n = g.At(i, j, k);
                SetLocal(mesh3D_->LocalMesh(n), buf, dims_size_[0], dims_size_[1], g.xs[i], g.ys[j], g.zs[k],
                         field.Local(n).val());
            }
        }
    }
}

void MeshFieldFileLayout::SetLocal(const mesh::LocalMesh3D& lc, const double* buf, std::size_t nx, std::size_t ny,
                                   std::size_t i0_s, std::size_t j0_s, std::size_t k0_s,
                                   utility::HostView<Real, 2> val)
{
    const element::ElementBase3D& elem = lc.RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(elem.Nnode_h1D());
    const std::size_t nv = static_cast<std::size_t>(elem.Nnode_v());
    const std::size_t nex = static_cast<std::size_t>(lc.NeX());
    const std::size_t ney = static_cast<std::size_t>(lc.NeY());
    const std::size_t nez = static_cast<std::size_t>(lc.NeZ());
    for (std::size_t k1 = 0; k1 < nez; ++k1) {
        for (std::size_t j1 = 0; j1 < ney; ++j1) {
            for (std::size_t i1 = 0; i1 < nex; ++i1) {
                const std::size_t ke = i1 + j1 * nex + k1 * nex * ney;
                for (std::size_t k2 = 0; k2 < nv; ++k2) {
                    const std::size_t kk = k0_s + k2 + k1 * nv;
                    for (std::size_t j2 = 0; j2 < nh; ++j2) {
                        const std::size_t jj = j0_s + j2 + j1 * nh;
                        for (std::size_t i2 = 0; i2 < nh; ++i2) {
                            val(i2 + j2 * nh + k2 * nh * nh, ke) = buf[i0_s + i2 + i1 * nh + (jj + kk * ny) * nx];
                        }
                    }
                }
            }
        }
    }
}

}  // namespace file
}  // namespace FElib
