/*
 * Unit test of MeshFieldFileLayout (file/scale_file_common_meshfield) on the
 * cubed sphere, without files and MPI: the meshes of all the ranks are made here.
 *  - The sizes of the dimensions: the panels of a process are stacked in y (2D), in z (3D).
 *  - The axes give the coordinates of the nodes of the buffer: a field that is a
 *    function of (panel, alpha, beta, z) is found in the buffer at the panel and the
 *    coordinates decoded from the axes.
 *  - SetField is the reverse of PutField.
 *  - The local meshes that do not form a rectangle, and the 2D fields on a 3D mesh
 *    with several panels per process, are errors.
 */

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "file/scale_file_common_meshfield.hpp"
#include "mesh/scale_mesh_cubedspheredom2d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

using namespace FElib;
using namespace FElib::test;
using file::MeshFieldFileLayout;

namespace {

constexpr int kNeG = 4, kNeGZ = 3, kP = 3, kPv = 2;
constexpr double kR = 2.0, kZmin = 1.0, kZmax = 4.0;

double Value(int panel, double x, double y, double z) { return 1000.0 * panel + 100.0 * x + 10.0 * y + z; }

template <typename FieldT>
void Fill(FieldT& f)
{
    for (int n = 0; n < f.LocalMeshNum(); ++n) {
        const auto& lc = f.Mesh().LocalMesh(n);
        const auto pos = lc.pos_en();
        auto val = f.Local(n).val();
        for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (std::size_t p = 0; p < pos.extent(0); ++p) {
                val(p, ke) = Value(lc.PanelID(), pos(p, ke, 0), pos(p, ke, 1), pos.extent(2) > 2 ? pos(p, ke, 2) : 0.0);
            }
        }
    }
}

template <typename FieldT>
double MaxDiff(const FieldT& a, const FieldT& b)
{
    double d = 0.0;
    for (int n = 0; n < a.LocalMeshNum(); ++n) {
        const auto va = a.Local(n).val(), vb = b.Local(n).val();
        const std::size_t ne = static_cast<std::size_t>(a.Mesh().LocalMesh(n).Ne());
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t p = 0; p < va.extent(0); ++p) d = std::max(d, std::fabs(va(p, ke) - vb(p, ke)));
        }
    }
    return d;
}

//! The panel and the coordinate of a position on an axis, which is shifted by extent per panel.
struct Coord {
    int panel;
    double v;
};
Coord Decode(double a, int panel, double extent) { return {panel, a - panel * extent}; }

void CheckRank(int nprocs, int nlocal, int rank)
{
    const std::string w = std::to_string(nprocs) + " x " + std::to_string(nlocal) + ", rank " + std::to_string(rank);
    const double pi = common::Const().PI;
    const int ntile1d = static_cast<int>(std::lround(std::sqrt(nprocs * nlocal / 6)));
    const int per_panel = ntile1d * ntile1d;
    const int np = (nlocal + per_panel - 1) / per_panel;      // panels of the process
    const int panel0 = rank * nlocal / per_panel;
    const int nt = nlocal / np;                               // tiles of the process on a panel
    const int ni = std::min(nt, ntile1d), nj = nt / ni;
    const std::size_t nx = static_cast<std::size_t>(ni * (kNeG / ntile1d) * (kP + 1));
    const std::size_t ny = static_cast<std::size_t>(nj * (kNeG / ntile1d) * (kP + 1));
    const std::size_t nz = static_cast<std::size_t>(kNeGZ * (kPv + 1));
    const std::size_t npz = static_cast<std::size_t>(np);
    const double tol = 1e-10;

    const element::QuadrilateralElement elem2(kP, false);
    const mesh::MeshCubedSphereDom2D mesh2(kNeG, kNeG, kR, elem2, nlocal, nprocs, rank);
    {
        const MeshFieldFileLayout layout(mesh2, "_a");
        const auto& d = layout.DimsSize();
        Check(d[0] == nx && d[1] == ny * npz && d[2] == 1, w + ": sizes in 2D");
        const auto& info = layout.DimsInfo();
        Check(info[0].name == "x_a" && info[0].unit == "1" && info[2].type == "XY_a" && info[2].count[1] == int(d[1]),
              w + ": dimension types in 2D");
        data::MeshField2D f("f", "1", mesh2), g("g", "1", mesh2);
        Fill(f);
        std::vector<double> buf(layout.BufSize(), -1.0);
        layout.PutField(f, buf.data());
        double dmax = 0.0;
        for (std::size_t j = 0; j < d[1]; ++j) {
            const Coord y = Decode(layout.Axis(1)[j], panel0 + static_cast<int>(j / ny), 0.5 * pi);
            for (std::size_t i = 0; i < nx; ++i) {
                dmax = std::max(dmax, std::fabs(buf[i + j * nx] - Value(y.panel, layout.Axis(0)[i], y.v, 0.0)));
            }
        }
        Check(dmax < tol, w + ": buffer in 2D, difference " + std::to_string(dmax));
        layout.SetField(buf.data(), g);
        Check(MaxDiff(f, g) == 0.0, w + ": SetField in 2D");
    }

    const element::HexahedralElement elem3(kP, kPv, false);
    const mesh::MeshCubedSphereDom3D mesh3(kNeG, kNeG, kNeGZ, kR, kZmin, kZmax, elem3, nlocal, nprocs, rank);
    {
        const MeshFieldFileLayout layout(mesh3, "");
        const auto& d = layout.DimsSize();
        Check(d[0] == nx && d[1] == ny && d[2] == nz * npz, w + ": sizes in 3D");
        data::MeshField3D f("f", "1", mesh3), g("g", "1", mesh3);
        Fill(f);
        std::vector<double> buf(layout.BufSize(), -1.0);
        layout.PutField(f, buf.data());
        double dmax = 0.0;
        for (std::size_t k = 0; k < d[2]; ++k) {
            const Coord z = Decode(layout.Axis(2)[k], panel0 + static_cast<int>(k / nz), kZmax - kZmin);
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t i = 0; i < nx; ++i) {
                    dmax = std::max(dmax, std::fabs(buf[i + (j + k * ny) * nx] -
                                                    Value(z.panel, layout.Axis(0)[i], layout.Axis(1)[j], z.v)));
                }
            }
        }
        Check(dmax < tol, w + ": buffer in 3D, difference " + std::to_string(dmax));
        layout.SetField(buf.data(), g);
        Check(MaxDiff(f, g) == 0.0, w + ": SetField in 3D");

        // the fields of the horizontal plane
        data::MeshField2D fh("fh", "1", mesh3.Mesh2D()), gh("gh", "1", mesh3.Mesh2D());
        Fill(fh);
        std::vector<double> bufh(nx * ny * npz, -1.0);
        const auto dh = layout.Dims2DSize();
        const std::vector<double>& yh = layout.HasStackedY() ? layout.StackedYAxis() : layout.Axis(1);
        Check(dh[0] == nx && dh[1] == ny * npz && yh.size() == dh[1] && layout.HasStackedY() == (npz > 1),
              w + ": sizes of the horizontal plane");
        layout.PutField(fh, bufh.data());
        dmax = 0.0;
        for (std::size_t j = 0; j < dh[1]; ++j) {
            const int panel = panel0 + static_cast<int>(j / ny);
            const double y = layout.HasStackedY() ? Decode(yh[j], panel, 0.5 * pi).v : yh[j];
            for (std::size_t i = 0; i < nx; ++i) {
                dmax = std::max(dmax, std::fabs(bufh[i + j * nx] - Value(panel, layout.Axis(0)[i], y, 0.0)));
            }
        }
        Check(dmax < tol, w + ": horizontal plane, difference " + std::to_string(dmax));
        layout.SetField(bufh.data(), gh);
        Check(MaxDiff(fh, gh) == 0.0, w + ": SetField on the horizontal plane");
    }
}

}  // namespace

int main()
{
    return RunTestMain("test_layout_cubedsphere_cpp", [] {
        // (processes, local meshes): 1, 2, 3, 6 panels per process; parts of a panel
        const std::vector<std::pair<int, int>> cases = {{1, 6}, {2, 3}, {3, 2}, {6, 1}, {1, 24}, {2, 12},
                                                        {6, 4}, {12, 2}, {24, 1}};
        for (const auto& [nprocs, nlocal] : cases) {
            for (int rank = 0; rank < nprocs; ++rank) CheckRank(nprocs, nlocal, rank);
        }
        // 24 tiles on 4 processes: one panel and a half each
        const element::QuadrilateralElement elem2(kP, false);
        const mesh::MeshCubedSphereDom2D mesh2(kNeG, kNeG, kR, elem2, 6, 4, 0);
        bool thrown = false;
        try {
            const MeshFieldFileLayout layout(mesh2, "");
        } catch (const std::invalid_argument&) {
            thrown = true;
        }
        Check(thrown, "std::invalid_argument for local meshes that are not a rectangle");
    });
}
