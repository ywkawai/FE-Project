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
    if (n > INT_MAX) {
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

// PutLocal: the reverse of MeshFieldFileLayout::SetLocal. Node (i2, j2, k2) of element (i1, j1, k1) of the local mesh
// goes to (i0_s + i2 + i1*nh, j0_s + j2 + j1*nh, k0_s + k2 + k1*nv) in buf(nx, ny, :).

void PutLocal(const mesh::LocalMesh2D& lc, utility::HostView<const Real, 2> val, double* buf, std::size_t nx,
              std::size_t i0_s, std::size_t j0_s)
{
    const std::size_t nfp = lc.RefElem2D().Nfp();
    const std::size_t nex = lc.NeX(), ney = lc.NeY();
    for (std::size_t j1 = 0; j1 < ney; ++j1) {
        for (std::size_t i1 = 0; i1 < nex; ++i1) {
            const std::size_t ke = i1 + j1 * nex;
            for (std::size_t j2 = 0; j2 < nfp; ++j2) {
                const std::size_t jj = j0_s + j2 + j1 * nfp;
                for (std::size_t i2 = 0; i2 < nfp; ++i2) {
                    buf[i0_s + i2 + i1 * nfp + jj * nx] = val(i2 + j2 * nfp, ke);
                }
            }
        }
    }
}

void PutLocal(const mesh::LocalMesh3D& lc, utility::HostView<const Real, 2> val, double* buf, std::size_t nx,
              std::size_t ny, std::size_t i0_s, std::size_t j0_s, std::size_t k0_s)
{
    const element::ElementBase3D& elem = lc.RefElem3D();
    const std::size_t nh = elem.Nnode_h1D(), nv = elem.Nnode_v();
    const std::size_t nex = lc.NeX(), ney = lc.NeY(), nez = lc.NeZ();
    for (std::size_t k1 = 0; k1 < nez; ++k1) {
        for (std::size_t j1 = 0; j1 < ney; ++j1) {
            for (std::size_t i1 = 0; i1 < nex; ++i1) {
                const std::size_t ke = i1 + j1 * nex + k1 * nex * ney;
                for (std::size_t k2 = 0; k2 < nv; ++k2) {
                    const std::size_t kk = k0_s + k2 + k1 * nv;
                    for (std::size_t j2 = 0; j2 < nh; ++j2) {
                        const std::size_t jj = j0_s + j2 + j1 * nh;
                        for (std::size_t i2 = 0; i2 < nh; ++i2) {
                            buf[i0_s + i2 + i1 * nh + (jj + kk * ny) * nx] = val(i2 + j2 * nh + k2 * nh * nh, ke);
                        }
                    }
                }
            }
        }
    }
}

}  // namespace

int MeshFieldFileLayout::AxisStart(int d) const
{
    if (!aggregate_) return 1;
    for (int n = 0; n < ndim_; ++n) {
        if (n != d && dims_start_[n] > 0) return -1;
    }
    return ToInt(dims_start_.at(d)) + 1;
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
    FileDimInfo& d = dimsinfo_.at(id);
    d.name = di.name + postfix_;
    d.unit = di.unit;
    d.desc = di.desc;
    d.type = type + postfix_;
    d.ndim = static_cast<int>(axes.size());
    d.size = 1;
    for (std::size_t n = 0; n < axes.size(); ++n) {
        const std::size_t a = axes[n];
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
    const std::size_t np = mesh.RefElem().Np();
    // The size of the X dimension is that of the global mesh, as in Fortran
    // (File_common_meshfield_get_dims1D: NeG * Np).
    dims_size_[0] = mesh.NeG() * np;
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
        const std::size_t ne = lc.Ne();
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
    const std::size_t np = mesh1D_->RefElem().Np();
    const std::size_t n_buf = dims_size_[0];
    std::fill(buf, buf + n_buf, 0.0);
    std::size_t i0 = 0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto val = field.Local(n).val();
        const std::size_t ne = mesh1D_->LocalMesh(n).Ne();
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
    const std::size_t np = mesh1D_->RefElem().Np();
    std::size_t i0 = 0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const mesh::LocalMesh1D& lc = mesh1D_->LocalMesh(n);
        const std::size_t ne_np = lc.Ne() * np;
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
    const std::size_t np = lc.RefElem().Np();
    const std::size_t ne = lc.Ne();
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
    g.lcid.assign(g.ni * nj * np, -1);
    bool rect = (g.ni * nj * np == nlocal);
    for (int n = 0; n < nlocal && rect; ++n) {
        const Tile t = tile(n);
        int& id = g.lcid[t.i - lo.i + (t.j - lo.j + (t.p - lo.p) * nj) * g.ni];
        rect = (id < 0);
        id = n;
    }
    if (!rect) {
        throw std::invalid_argument(
            "MeshFieldFileLayout: the local meshes of the process must form a rectangle of tiles (the same one on each "
            "of their panels)");
    }
    const std::size_t nfp = mesh.RefElem2D().Nfp();

    // Sizes and offsets of the columns / rows (File_common_meshfield_get_dims2D/3D).
    g.xs.assign(g.ni + 1, 0);
    g.ys.assign(g.nj + 1, 0);
    for (int i = 0; i < g.ni; ++i) {
        g.xs[i + 1] = g.xs[i] + mesh.LocalMesh(g.At(i, 0)).NeX() * nfp;
    }
    for (int j = 0; j < g.nj; ++j) {
        g.ys[j + 1] = g.ys[j] + mesh.LocalMesh(g.At(0, j)).NeY() * nfp;
    }
    dims_size_[0] = g.xs[g.ni];
    dims_size_[1] = g.ys[g.nj];

    // Position in the global domain. On the cubed sphere, the panels are stacked in y in 2D (in z in 3D: see
    // SetZSizes), as in the file of a process with all the panels.
    const std::size_t nx = mesh.LocalMesh(0).NeX() * nfp;
    const std::size_t ny = mesh.LocalMesh(0).NeY() * nfp;
    dims_gsize_[0] = nprcx * nx;
    dims_gsize_[1] = nprcy * ny;
    dims_start_[0] = lo.i * nx;
    dims_start_[1] = lo.j * ny;
    if (ndim_ == 2 && dynamic_cast<const mesh::MeshCubedSphereDom2D*>(&mesh)) {
        dims_start_[1] += lo.p * dims_gsize_[1];
        dims_gsize_[1] *= kPanelNum;
    }
}

MeshFieldFileLayout::MeshFieldFileLayout(const mesh::MeshBase2D& mesh, const std::string& dim_name_postfix, bool aggregate)
    : mesh2D_(&mesh), postfix_(dim_name_postfix), ndim_(2), aggregate_(aggregate)
{
    ArrangeLocalMeshes(mesh);
    SetDimsInfo2D(mesh);
    SetAxes2D(mesh);
}

void MeshFieldFileLayout::SetDimsInfo2D(const mesh::MeshBase2D& mesh)
{
    using mesh::MeshBase2D;
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase2D::kDimTypeID_X);
    const mesh::MeshDimInfo& dy = mesh.DimInfo(MeshBase2D::kDimTypeID_Y);
    const std::array<const mesh::MeshDimInfo*, 3> xyz{&dx, &dy, nullptr};
    dimsinfo_.resize(MeshBase2D::kDimTypeNum);
    SetDimension(MeshBase2D::kDimTypeID_X, dx, "X", {0}, xyz);
    SetDimension(MeshBase2D::kDimTypeID_Y, dy, "Y", {1}, xyz);
    SetDimension(MeshBase2D::kDimTypeID_XY, mesh.DimInfo(MeshBase2D::kDimTypeID_XY), "XY", {0, 1}, xyz);
    SetDimension(MeshBase2D::kDimTypeID_XYT, mesh.DimInfo(MeshBase2D::kDimTypeID_XYT), "XYT", {0, 1}, xyz);
}

void MeshFieldFileLayout::SetAxes2D(const mesh::MeshBase2D& mesh)
{
    const LocalGrid& g = grid_;
    const int nfp = mesh.RefElem2D().Nfp();
    const auto fmask = mesh.RefElem2D().Fmask();
    std::vector<double> x(dims_size_[0]), y(dims_size_[1]);

    //- x: the nodes on the south face of the elements of the first row
    for (int i = 0; i < g.ni; ++i) {
        const mesh::LocalMesh2D& lc = mesh.LocalMesh(g.At(i, 0));
        const auto pos = lc.pos_en();
        for (int ex = 0; ex < lc.NeX(); ++ex) {
            for (int p = 0; p < nfp; ++p) x[g.xs[i] + p + ex * nfp] = pos(fmask(p, 0), ex, 0);
        }
    }

    //- y: the nodes on the west face of the elements of the first column, shifted by the panel
    for (int j = 0; j < g.nj; ++j) {
        const mesh::LocalMesh2D& lc = mesh.LocalMesh(g.At(0, j));
        const auto pos = lc.pos_en();
        const Real y0 = lc.PanelID() * (mesh.ymax_gl() - mesh.ymin_gl());
        for (int ey = 0; ey < lc.NeY(); ++ey) {
            const int ke = ey * lc.NeX();
            for (int p = 0; p < nfp; ++p) y[g.ys[j] + p + ey * nfp] = pos(fmask(p, 3), ke, 1) + y0;
        }
    }
    axis_.push_back(std::move(x));
    axis_.push_back(std::move(y));
}

void MeshFieldFileLayout::PutField(const data::MeshField2D& field, double* buf) const
{
    CheckMesh(field, mesh2D_, "PutField");
    if (layout2D_) return layout2D_->PutField(field, buf);
    // File_common_meshfield_put_field2D_cartesbuf (without the uniform grid)
    const LocalGrid& g = grid_;
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const int n = g.At(i, j);
            PutLocal(mesh2D_->LocalMesh(n), field.Local(n).val(), buf, dims_size_[0], g.xs[i], g.ys[j]);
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
    const std::size_t nfp = lc.RefElem2D().Nfp();
    const std::size_t nex = lc.NeX();
    const std::size_t ney = lc.NeY();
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
    const bool is_cubedsphere = dynamic_cast<const mesh::MeshCubedSphereDom3D*>(&mesh) != nullptr;
    //- x and y: the local meshes on their tiles, as in 2D
    //  (the 2D reference element has Nfp = Nnode_h1D nodes on a face)
    ArrangeLocalMeshes(mesh.Mesh2D());
    //- z: the whole column of each panel
    SetZSizes(mesh, is_cubedsphere);

    SetDimsInfo3D(mesh, is_cubedsphere);
    if (grid_.nk > 1 || (is_cubedsphere && aggregate)) SetStackedY(mesh);
    SetAxes3D(mesh);
}

void MeshFieldFileLayout::SetZSizes(const mesh::MeshBase3D& mesh, bool is_cubedsphere)
{
    // (NprcZ = 1: a single layer of local meshes)
    LocalGrid& g = grid_;
    const std::size_t nv = mesh.RefElem3D().Nnode_v();
    g.zs.assign(g.nk + 1, 0);
    for (int k = 0; k < g.nk; ++k) {
        g.zs[k + 1] = g.zs[k] + mesh.LocalMesh(g.At(0, 0, k)).NeZ() * nv;
    }
    dims_size_[2] = g.zs[g.nk];
    dims_gsize_[2] = is_cubedsphere ? kPanelNum * g.zs[1] : dims_size_[2];
    dims_start_[2] = mesh.LocalMesh(g.At(0, 0)).PanelID() * g.zs[1];
}

void MeshFieldFileLayout::SetDimsInfo3D(const mesh::MeshBase3D& mesh, bool is_cubedsphere)
{
    using mesh::MeshBase3D;
    const mesh::MeshDimInfo& dx = mesh.DimInfo(MeshBase3D::kDimTypeID_X);
    const mesh::MeshDimInfo& dy = mesh.DimInfo(MeshBase3D::kDimTypeID_Y);
    const mesh::MeshDimInfo& dz = mesh.DimInfo(MeshBase3D::kDimTypeID_Z);
    const std::array<const mesh::MeshDimInfo*, 3> xyz{&dx, &dy, &dz};
    dimsinfo_.resize(MeshBase3D::kDimTypeNum);
    SetDimension(MeshBase3D::kDimTypeID_X, dx, "X", {0}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_Y, dy, "Y", {1}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_Z, dz, "Z", {2}, xyz, dz.positive_down);
    if (is_cubedsphere) {
        // The value of the axis is shifted for each panel (see SetAxes3D).
        dimsinfo_[MeshBase3D::kDimTypeID_Z].desc += " + (panel ID - 1)*(zmax - zmin)";
    }
    SetDimension(MeshBase3D::kDimTypeID_ZT, mesh.DimInfo(MeshBase3D::kDimTypeID_ZT), "ZT", {2}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XY, mesh.DimInfo(MeshBase3D::kDimTypeID_XY), "XY", {0, 1}, xyz);
    // (the type of XYT is XY, as in Fortran)
    SetDimension(MeshBase3D::kDimTypeID_XYT, mesh.DimInfo(MeshBase3D::kDimTypeID_XYT), "XY", {0, 1}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XYZ, mesh.DimInfo(MeshBase3D::kDimTypeID_XYZ), "XYZ", {0, 1, 2}, xyz);
    SetDimension(MeshBase3D::kDimTypeID_XYZT, mesh.DimInfo(MeshBase3D::kDimTypeID_XYZT), "XYZT", {0, 1, 2}, xyz);
}

void MeshFieldFileLayout::SetStackedY(const mesh::MeshBase3D& mesh)
{
    using mesh::MeshBase3D;
    layout2D_ = std::make_shared<const MeshFieldFileLayout>(mesh.Mesh2D(), postfix_, aggregate_);
    y_stacked_info_ = layout2D_->DimsInfo()[mesh::MeshBase2D::kDimTypeID_Y];
    y_stacked_info_.name = "y_stacked" + postfix_;
    y_stacked_info_.desc += " + (panel ID - 1)*pi/2";
    y_stacked_info_.dims[0] = y_stacked_info_.name;
    for (const int id : {MeshBase3D::kDimTypeID_XY, MeshBase3D::kDimTypeID_XYT}) {
        FileDimInfo& d = dimsinfo_[id];
        d.dims[1] = y_stacked_info_.name;
        d.count[1] = y_stacked_info_.count[0];
        d.gsize[1] = y_stacked_info_.gsize[0];
        d.start[1] = y_stacked_info_.start[0];
        d.size = dims_size_[0] * y_stacked_info_.size;
    }
}

void MeshFieldFileLayout::SetAxes3D(const mesh::MeshBase3D& mesh)
{
    const LocalGrid& g = grid_;
    const element::ElementBase3D& elem = mesh.RefElem3D();
    const int nh = elem.Nnode_h1D(), nv = elem.Nnode_v();
    const auto fmask_h = elem.Fmask_h();
    const auto colmask = elem.Colmask();
    std::vector<double> x(dims_size_[0]), y(dims_size_[1]), z(dims_size_[2]);

    //- x: the bottom nodes on the south face of the elements of the first row and layer
    for (int i = 0; i < g.ni; ++i) {
        const mesh::LocalMesh3D& lc = mesh.LocalMesh(g.At(i, 0));
        const auto pos = lc.pos_en();
        for (int ex = 0; ex < lc.NeX(); ++ex) {
            for (int p = 0; p < nh; ++p) x[g.xs[i] + p + ex * nh] = pos(fmask_h(p, 0), ex, 0);
        }
    }

    //- y: the bottom nodes on the west face of the elements of the first column and layer
    for (int j = 0; j < g.nj; ++j) {
        const mesh::LocalMesh3D& lc = mesh.LocalMesh(g.At(0, j));
        const auto pos = lc.pos_en();
        for (int ey = 0; ey < lc.NeY(); ++ey) {
            const int ke = ey * lc.NeX();
            for (int p = 0; p < nh; ++p) y[g.ys[j] + p + ey * nh] = pos(fmask_h(p, 3), ke, 1);
        }
    }

    //- z: the first vertical line of the elements of the first column and row, shifted by the panel
    for (int k = 0; k < g.nk; ++k) {
        const mesh::LocalMesh3D& lc = mesh.LocalMesh(g.At(0, 0, k));
        const auto pos = lc.pos_en();
        const Real z0 = lc.PanelID() * (mesh.zmax_gl() - mesh.zmin_gl());
        for (int ez = 0; ez < lc.NeZ(); ++ez) {
            const int ke = ez * lc.NeX() * lc.NeY();
            for (int p = 0; p < nv; ++p) z[g.zs[k] + p + ez * nv] = pos(colmask(p, 0), ke, 2) + z0;
        }
    }
    axis_.push_back(std::move(x));
    axis_.push_back(std::move(y));
    axis_.push_back(std::move(z));
}

void MeshFieldFileLayout::PutField(const data::MeshField3D& field, double* buf) const
{
    CheckMesh(field, mesh3D_, "PutField");
    // File_common_meshfield_put_field3D_cartesbuf (without the uniform grid)
    const LocalGrid& g = grid_;
    for (int k = 0; k < g.nk; ++k) {
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                const int n = g.At(i, j, k);
                PutLocal(mesh3D_->LocalMesh(n), field.Local(n).val(), buf, dims_size_[0], dims_size_[1], g.xs[i],
                         g.ys[j], g.zs[k]);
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
    const std::size_t nh = elem.Nnode_h1D();
    const std::size_t nv = elem.Nnode_v();
    const std::size_t nex = lc.NeX();
    const std::size_t ney = lc.NeY();
    const std::size_t nez = lc.NeZ();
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
