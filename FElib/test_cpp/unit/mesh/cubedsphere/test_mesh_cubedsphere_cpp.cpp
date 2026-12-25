/*
 * @par Description
 * Unit test of the cubed-sphere meshes (MeshCubedSphereDom2D, MeshCubedSphereDom3D,
 * meshutil_cubedsphere). The connectivity of the tiles is checked with the
 * positions on the sphere (from lon and lat) of the nodes on both sides, and the
 * metrics with the area of the sphere and the lengths and angles of the edges.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"
#include "mesh/scale_meshutil_cubedsphere.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using namespace FElib::test;
using FElib::element::HexahedralElement;
using FElib::element::QuadrilateralElement;
using FElib::mesh::LocalMesh2D;
using FElib::mesh::MeshCubedSphereDom2D;
using FElib::mesh::MeshCubedSphereDom3D;
namespace mcs = FElib::mesh::meshutil_cubedsphere;
using Real = double;
using std::size_t;

namespace {

const Real PI = FElib::common::Const().PI;

struct Point {
    Real x, y, z;
};
Real Dist(const Point& a, const Point& b) { return std::hypot(a.x - b.x, std::hypot(a.y - b.y, a.z - b.z)); }

Point OnSphere(Real lon, Real lat) { return {std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon), std::sin(lat)}; }

//! Position on the unit sphere of the k-th node of the boundary face f of a local mesh, in the order of VMapB.
struct Side {
    std::vector<Point> pos;
    std::vector<Real> gsqrt;
};
Side GetSide(const LocalMesh2D& lc, int f)
{
    const size_t np = lc.RefElem2D().Np(), len = static_cast<size_t>(lc.NeX() * lc.RefElem2D().Nfp());  // NeX = NeY
    const auto lon = lc.lon(), lat = lc.lat(), g = lc.Gsqrt();
    Side s;
    for (size_t k = 0; k < len; ++k) {
        const size_t v = static_cast<size_t>(lc.VMapB()(f * len + k));
        s.pos.push_back(OnSphere(lon(v % np, v / np), lat(v % np, v / np)));
        s.gsqrt.push_back(g(v % np, v / np));
    }
    return s;
}

//! n x n tiles on each panel, distributed over nprocs processes (the meshes of all the ranks are built here).
void TestConnectivity(int n, int nprocs)
{
    const int ntile = 6 * n * n, nlocal = ntile / nprocs;
    const std::string tag = "n = " + std::to_string(n) + ", " + std::to_string(nprocs) + " processes: ";
    const QuadrilateralElement elem(3, false);
    std::vector<std::unique_ptr<MeshCubedSphereDom2D>> mesh;
    for (int r = 0; r < nprocs; ++r) mesh.push_back(std::make_unique<MeshCubedSphereDom2D>(2 * n, 2 * n, 2.0, elem, nlocal, nprocs, r));
    const auto tmap = mesh[0]->TileID_globalMap(), fmap = mesh[0]->TileFaceID_globalMap();
    const auto pmap = mesh[0]->TilePanelID_globalMap(), rmap = mesh[0]->TileFaceReversed_globalMap();
    const auto lmap = mesh[0]->TileID_global2localMap(), rank = mesh[0]->PRCrank_globalMap();
    const auto local = [&](int t) -> const LocalMesh2D& { return mesh[rank(t)]->LocalMesh(lmap(t)); };

    bool ok_id = true, ok_sym = true, ok_halo = true;
    Real e_pos = 0.0, e_g = 0.0;
    int nreversed = 0;
    for (int t = 0; t < ntile; ++t) {
        const LocalMesh2D& lc = local(t);
        const int i = t % n, j = t / n % n;
        ok_id = ok_id && lc.TileID() == t && lc.PanelID() == t / (n * n) && lc.NeX() == 2 && lc.NeY() == 2 &&
                std::abs(lc.xmin() - (-0.25 + 0.5 * i / n) * PI) < 1e-14 &&
                std::abs(lc.ymax() - (-0.25 + 0.5 * (j + 1) / n) * PI) < 1e-14;
        for (int f = 0; f < 4; ++f) {
            const int tn = tmap(f, t), fn = fmap(f, t);
            ok_sym = ok_sym && tmap(fn, tn) == t && fmap(fn, tn) == f && rmap(fn, tn) == rmap(f, t) &&
                     pmap(f, t) == tn / (n * n) && tn != t;
            nreversed += rmap(f, t);
            const Side own = GetSide(lc, f), nb = GetSide(local(tn), fn);
            const size_t len = own.pos.size();
            for (size_t k = 0; k < len; ++k) {
                const size_t kn = rmap(f, t) ? len - 1 - k : k;
                e_pos = std::max(e_pos, Dist(own.pos[k], nb.pos[kn]));
                e_g = std::max(e_g, std::abs(own.gsqrt[k] - nb.gsqrt[kn]));
                // the halo nodes: the value of the own side
                const size_t b = f * len + k, np = elem.Np();
                ok_halo = ok_halo && lc.Gsqrt()(b % np, lc.Ne() + b / np) == own.gsqrt[k];
            }
        }
    }
    Check(ok_id, tag + "tile, panel and extent of the local meshes");
    Check(ok_sym, tag + "the maps are symmetric");
    Check(nreversed == 8 * n, tag + "4 of the 12 panel edges are reversed");
    Check(e_pos < 1.0e-14, tag + "the nodes on both sides of every face are the same points of the sphere");
    Check(e_g < 1.0e-13, tag + "Gsqrt is the same on both sides");
    Check(ok_halo, tag + "Gsqrt on the halo");
}

void TestMetrics2D()
{
    const Real R = 3.0;
    const QuadrilateralElement elem(7, false);
    const MeshCubedSphereDom2D mesh(4, 4, R, elem, 6, 1, 0);
    Check(std::abs(mesh.DomVol() - 4.0 * PI * R * R) < 1e-12, "2D: DomVol");
    const auto w = elem.IntWeightLgl();
    const auto Dx = elem.Dx1(), Dy = elem.Dx2();
    const size_t np = elem.Np();
    Real area = 0.0, e_G = 0.0, e_inv = 0.0, e_det = 0.0;
    for (int n = 0; n < 6; ++n) {
        const auto& lc = mesh.LocalMesh(n);
        const auto lon = lc.lon(), lat = lc.lat(), g = lc.Gsqrt(), J = lc.J();
        const auto G = lc.G_ij(), GI = lc.GIJ(), E = lc.Escale();
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            for (size_t p = 0; p < np; ++p) {
                area += w(p) * J(p, ke) * g(p, ke);
                // tangent vectors by the derivative matrices of the element
                Real t[2][3] = {};
                for (size_t q = 0; q < np; ++q) {
                    const Point x = OnSphere(lon(q, ke), lat(q, ke));
                    const Real c[3] = {x.x, x.y, x.z};
                    for (int d = 0; d < 3; ++d) {
                        t[0][d] += R * E(p, ke, 0, 0) * Dx(p, q) * c[d];
                        t[1][d] += R * E(p, ke, 1, 1) * Dy(p, q) * c[d];
                    }
                }
                for (size_t i = 0; i < 2; ++i) {
                    for (size_t j = 0; j < 2; ++j) {
                        const Real ref = t[i][0] * t[j][0] + t[i][1] * t[j][1] + t[i][2] * t[j][2];
                        e_G = std::max(e_G, std::abs(G(p, ke, i, j) - ref));
                        const Real id = G(p, ke, i, 0) * GI(p, ke, 0, j) + G(p, ke, i, 1) * GI(p, ke, 1, j);
                        e_inv = std::max(e_inv, std::abs(id - (i == j)));
                    }
                }
                const Real det = G(p, ke, 0, 0) * G(p, ke, 1, 1) - G(p, ke, 0, 1) * G(p, ke, 1, 0);
                e_det = std::max(e_det, std::abs(g(p, ke) - std::sqrt(det)));
            }
        }
    }
    Check(std::abs(area / mesh.DomVol() - 1.0) < 1e-12, "2D: the integral of Gsqrt is the area of the sphere");
    Check(e_G < 1e-6, "2D: G_ij from the derivatives of the positions");
    Check(e_inv < 1e-13, "2D: G_ij GIJ = I");
    Check(e_det < 1e-12, "2D: Gsqrt = sqrt(det G_ij)");
    Check(mesh.DimInfo(MeshCubedSphereDom2D::kDimTypeID_X).unit == "1" && mesh.NprcX() == 1 && mesh.NeGY() == 4 &&
              mesh.RPlanet() == R && mesh.xmax_gl() == 0.25 * PI && mesh.ymin_gl() == -0.25 * PI,
          "2D: units and parameters");
}

void Test3D()
{
    const Real R = 3.0;
    const HexahedralElement elem(3, 2, false);
    const std::vector<Real> FZ = {0.0, 0.2, 0.5, 1.0};
    const MeshCubedSphereDom3D cmesh(4, 4, 3, R, 0.0, 1.0, elem, 4, 6, 2, FZ);  // 2 x 2 tiles on each panel; panel 2
    auto& mesh = const_cast<MeshCubedSphereDom3D&>(cmesh);
    Check(std::abs(mesh.DomVol() - 4.0 * PI * R * R) < 1e-12 && mesh.NeGZ() == 3 && mesh.NprcX() == 2 && mesh.FZ() == FZ,
          "3D: DomVol and parameters");
    bool ok_map = true;
    for (int t = 0; t < 24; ++t) {
        for (int f = 0; f < 4; ++f) {
            const auto& m2 = mesh.Mesh2D();
            ok_map = ok_map && mesh.TileID_globalMap()(f, t) == m2.TileID_globalMap()(f, t) &&
                     mesh.TileFaceID_globalMap()(f, t) == m2.TileFaceID_globalMap()(f, t) &&
                     mesh.TilePanelID_globalMap()(f, t) == m2.TilePanelID_globalMap()(f, t) &&
                     mesh.TileFaceReversed_globalMap()(f, t) == m2.TileFaceReversed_globalMap()(f, t);
        }
        for (int f = 4; f < 6; ++f) {
            ok_map = ok_map && mesh.TileID_globalMap()(f, t) == t && mesh.TileFaceID_globalMap()(f, t) == f &&
                     mesh.TileFaceReversed_globalMap()(f, t) == 0;
        }
    }
    Check(ok_map, "3D: the tile maps are those of the 2D mesh, and the bottom and top face themselves");

    const size_t np = elem.Np();
    bool ok_id = true, ok_2d = true, ok_g = true, ok_halo = true, ok_v = true, ok_dev = true;
    for (int n = 0; n < 4; ++n) {
        const auto& lc = mesh.LocalMesh(n);
        const auto& lc2 = *lc.LcMesh2D();
        ok_id = ok_id && &lc2 == &mesh.Mesh2D().LocalMesh(n) && lc.PanelID() == 2 && lc.TileID() == 8 + n && lc.NeZ() == 3;
        const size_t ne = lc.Ne(), neA = lc.NeA();
        const auto h2d = elem.IndexH2Dto3D();
        const auto emap = lc.EMap3Dto2D();
        for (size_t ke2 = 0; ke2 < static_cast<size_t>(lc2.Ne()); ++ke2) {
            for (size_t p = 0; p < static_cast<size_t>(elem.Nfp_v()); ++p) {
                ok_2d = ok_2d && lc.GsqrtH()(p, ke2) == lc2.Gsqrt()(p, ke2) && lc.lon2D()(p, ke2) == lc2.lon()(p, ke2) &&
                        lc.lat2D()(p, ke2) == lc2.lat()(p, ke2);
                for (size_t i = 0; i < 2; ++i) {
                    for (size_t j = 0; j < 2; ++j) {
                        ok_2d = ok_2d && lc.G_ij()(p, ke2, i, j) == lc2.G_ij()(p, ke2, i, j) &&
                                lc.GIJ()(p, ke2, i, j) == lc2.GIJ()(p, ke2, i, j);
                    }
                }
            }
        }
        std::vector<Real> gsqrt0(np * neA), gv(np * neA), z(np * neA), g13(np * neA), g23(np * neA);
        const auto G = lc.Gsqrt();
        for (size_t ke = 0; ke < neA; ++ke) {
            for (size_t p = 0; p < np; ++p) {
                const size_t k = p + np * ke;
                gsqrt0[k] = G(p, ke);
                if (ke < ne) ok_g = ok_g && G(p, ke) == lc2.Gsqrt()(h2d(p), emap(ke));
                ok_g = ok_g && lc.gam()(p, ke) == 1.0;
                gv[k] = 1.0 + 0.01 * k, z[k] = 0.5 * k, g13[k] = 2.0 * k, g23[k] = -3.0 * k;
            }
        }
        const auto VMapB = lc.VMapB();
        for (size_t b = 0; b < VMapB.extent(0); ++b) ok_halo = ok_halo && gsqrt0[np * ne + b] == gsqrt0[VMapB(b)];

        // twice: the second call replaces the metrics of the first one
        for (int k = 0; k < 2; ++k) {
            const auto v = [&](std::vector<Real>& a) { return FElib::utility::HostView<const Real, 2>(a.data(), np, neA); };
            mesh.SetGeometricWithVCoord(n, v(gv), v(z), v(g13), v(g23));
            for (size_t i = 0; i < np * neA; ++i) {
                ok_v = ok_v && std::abs(G.data()[i] - gv[i] * gsqrt0[i]) <= 1e-15 * std::abs(gv[i] * gsqrt0[i]) &&
                       lc.GI3()(i % np, i / np, 0) == g13[i] && lc.GI3()(i % np, i / np, 1) == g23[i];
                if (i < np * ne) ok_v = ok_v && lc.zlev().data()[i] == z[i];
            }
        }
        // the device copies
        const auto d = lc.DeviceData();
        FElib::utility::DualArray<Real> sum(3);
        const auto s = sum.DeviceView<1>(size_t(3));
        const size_t nfp_v = elem.Nfp_v(), ne2 = lc2.Ne();
        FElib::utility::ParallelFor(size_t(1), [=](size_t) {
            Real a = 0.0, b = 0.0, c = 0.0;
            for (size_t i = 0; i < np * neA; ++i) a += d.Gsqrt.data()[i];
            for (size_t i = 0; i < nfp_v * ne2; ++i) b += d.GsqrtH.data()[i] + d.lon2D.data()[i] + d.lat2D.data()[i];
            for (size_t i = 0; i < nfp_v * ne2 * 4; ++i) c += d.G_ij.data()[i] + d.GIJ.data()[i];
            s(0) = a, s(1) = b, s(2) = c;
        });
        sum.UpdateHost();
        Real a = 0.0, b = 0.0, c = 0.0;
        for (size_t i = 0; i < np * neA; ++i) a += G.data()[i];
        for (size_t i = 0; i < nfp_v * ne2; ++i) b += lc.GsqrtH().data()[i] + lc.lon2D().data()[i] + lc.lat2D().data()[i];
        for (size_t i = 0; i < nfp_v * ne2 * 4; ++i) c += lc.G_ij().data()[i] + lc.GIJ().data()[i];
        const Real* h = sum.HostData();
        ok_dev = ok_dev && std::abs(h[0] - a) < 1e-10 * std::abs(a) && std::abs(h[1] - b) < 1e-10 * std::abs(b) &&
                 std::abs(h[2] - c) < 1e-10 * std::abs(c);
    }
    Check(ok_id, "3D: tiles, panels and the 2D local meshes");
    Check(ok_2d, "3D: GsqrtH, G_ij, GIJ, lon2D, lat2D are those of the 2D mesh");
    Check(ok_g, "3D: Gsqrt = GsqrtH, gam = 1");
    Check(ok_halo, "3D: Gsqrt on the halo is that of the own side");
    Check(ok_v, "3D: SetGeometricWithVCoord, also when called again");
    Check(ok_dev, "3D: the metrics on the device");
}

void TestErrors()
{
    const QuadrilateralElement elem(2, false);
    const HexahedralElement elem3(2, 2, false);
    CheckThrows([&] { MeshCubedSphereDom2D(4, 4, 1.0, elem, 1, 5, 0); }, "5 tiles");
    CheckThrows([&] { MeshCubedSphereDom2D(4, 4, 1.0, elem, 1, 12, 0); }, "12 tiles");
    CheckThrows([&] { MeshCubedSphereDom2D(4, 2, 1.0, elem, 6, 1, 0); }, "NeGX /= NeGY");
    CheckThrows([&] { MeshCubedSphereDom2D(3, 3, 1.0, elem, 1, 24, 0); }, "NeGX not divisible");
    CheckThrows([&] { MeshCubedSphereDom2D(4, 4, 0.0, elem, 6, 1, 0); }, "RPlanet = 0");
    CheckThrows([&] { MeshCubedSphereDom3D(4, 4, 0, 1.0, 0.0, 1.0, elem3, 6, 1, 0); }, "NeGZ = 0");
    CheckThrows([&] { MeshCubedSphereDom3D(4, 4, 2, 1.0, 0.0, 1.0, elem3, 6, 1, 0, {0.0, 1.0}); }, "size of FZ");
    CheckThrows([&] { mcs::GetPanelEdge(6, 0); }, "GetPanelEdge: panelID = 6");

    const FElib::mesh::MeshRectDom2D rect(4, 4, 0.0, 1.0, 0.0, 1.0, true, true, elem, 1, 1, 1, 1, 0);
    bool zero = true;
    for (int f = 0; f < 4; ++f) zero = zero && rect.TileFaceReversed_globalMap()(f, 0) == 0;
    Check(zero, "rectangular mesh: no reversed faces");

    // SetHorizontalMetrics: the arrays without the halo
    using FElib::utility::HostView;
    LocalMesh2D lc(0, elem, 0, {0, 0, 2, 2, 0.0, 1.0, 0.0, 1.0});
    const size_t np = elem.Np(), ne = lc.Ne();
    const std::vector<Real> a(np * ne * 4, 1.0);
    const HostView<const Real, 2> s(a.data(), np, ne), bad_s(a.data(), np, ne - 1);
    const HostView<const Real, 4> t(a.data(), np, ne, size_t(2), size_t(2)), bad_t(a.data(), np, ne, size_t(2), size_t(1));
    CheckThrows([&] { lc.SetHorizontalMetrics(s, t, t, s, bad_s); }, "SetHorizontalMetrics: size of lat");
    CheckThrows([&] { lc.SetHorizontalMetrics(s, t, bad_t, s, s); }, "SetHorizontalMetrics: size of GIJ");
}

}  // namespace

int main()
{
    return RunTestMain("test_mesh_cubedsphere_cpp", [] {
        TestConnectivity(1, 1);
        TestConnectivity(1, 6);
        TestConnectivity(2, 4);  // 6 local meshes in each process, over the panels
        TestConnectivity(2, 24);
        TestConnectivity(3, 6);
        TestMetrics2D();
        Test3D();
        TestErrors();
    });
}
