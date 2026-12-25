/*
 * @par Description
 * Unit test of the C++ 2D rectangular mesh (MeshRectDom2D, LocalMesh2D, meshutil2d).
 *
 * TestFortranCase uses the configuration and the expected connectivity of the
 * Fortran test FElib/test/FE/mesh_rectdom2d_quadrilateral (NeGX = NeGY = 4,
 * p = 2, periodic, one process), converted to 0-based indices. The other
 * expected values are derived independently (closed forms of a uniform
 * rectangular mesh).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"
#include "mesh/scale_meshutil_2d.hpp"
#include "utility/device.hpp"

using namespace FElib::test;
using FElib::element::QuadrilateralElement;
using FElib::mesh::LocalMesh2D;
using FElib::mesh::MeshRectDom2D;
using FElib::utility::HostView;
using Real = double;

namespace {

bool Near(Real a, Real b, Real tol = 1e-13) { return std::abs(a - b) <= tol * (1.0 + std::abs(b)); }

//! Interior face nodes match a neighbor node at the same position with
//! consistent MapP; halo face nodes map back through VMapB, and there are
//! 2*(NeX+NeY)*Nfp of them, numbered consecutively from Np*Ne.
void CheckMapConsistency(const LocalMesh2D& lc, const std::string& tag)
{
    const int np = lc.RefElem().Np(), nfpTot = lc.RefElem().NfpTot(), nfp = lc.RefElem2D().Nfp();
    const auto VMapM = lc.VMapM(), VMapP = lc.VMapP(), MapP = lc.MapP();
    const auto VMapB = lc.VMapB();
    const auto x = lc.pos_en();
    bool ok_int = true, ok_halo = true;
    std::vector<int> seen(VMapB.extent(0), 0);
    for (int ke = 0; ke < lc.Ne(); ++ke) {
        for (int fp = 0; fp < nfpTot; ++fp) {
            const int m = VMapM(fp, ke), p = VMapP(fp, ke);
            if (p >= np * lc.Ne()) {
                const int b = p - np * lc.Ne();
                ok_halo = ok_halo && b < static_cast<int>(seen.size()) && VMapB(b) == m;
                if (b < static_cast<int>(seen.size())) ++seen[b];
            } else {
                const int q = MapP(fp, ke);
                ok_int = ok_int && p >= 0 && Near(x(m % np, m / np, 0), x(p % np, p / np, 0))
                         && Near(x(m % np, m / np, 1), x(p % np, p / np, 1)) && VMapM(q % nfpTot, q / nfpTot) == p;
            }
        }
    }
    bool once = true;
    for (int s : seen) once = once && s == 1;
    Check(ok_int, tag + ": interior face nodes match their neighbors");
    Check(ok_halo && once, tag + ": every halo node is used once and maps back through VMapB");
    Check(static_cast<int>(VMapB.extent(0)) == 2 * (lc.NeX() + lc.NeY()) * nfp
              && lc.NeA() == lc.Ne() + 2 * (lc.NeX() + lc.NeY()),
          tag + ": number of halo nodes, NeA");
}

void TestFortranCase()
{
    std::cout << "TestFortranCase\n";
    const QuadrilateralElement elem(2, true);
    const MeshRectDom2D mesh(4, 4, -1.0, 1.0, -1.0, 1.0, true, true, elem, 1, 1, 1, 1, 0);
    const LocalMesh2D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), nfp = elem.Nfp(), nex = lc.NeX(), ney = lc.NeY(), ne = lc.Ne();
    const auto fm = elem.Fmask();

    Check(nex == 4 && ney == 4 && ne == 16 && lc.Nv() == 25 && lc.NeA() == 32, "NeX, NeY, Ne, Nv, NeA");

    const auto EToE = lc.EToE(), EToF = lc.EToF(), VMapM = lc.VMapM(), VMapP = lc.VMapP();
    bool ok_e = true, ok_f = true, ok_m = true, ok_p = true;
    const int opposite[4] = {2, 3, 0, 1};
    for (int j = 0; j < ney; ++j) {
        for (int i = 0; i < nex; ++i) {
            const int k = i + j * nex;
            int e_ans[4] = {k - nex, k + 1, k + nex, k - 1};
            int f_ans[4] = {2, 3, 0, 1};
            const bool bnd[4] = {j == 0, i == nex - 1, j == ney - 1, i == 0};
            // Offset of each side's halo nodes (south, east, north, west) and the
            // position of this element along the side.
            const int halo_off[4] = {0, nfp * nex, nfp * (nex + ney), nfp * (2 * nex + ney)};
            const int along[4] = {i, j, i, j};
            for (int f = 0; f < 4; ++f) {
                if (bnd[f]) {
                    e_ans[f] = k;
                    f_ans[f] = f;
                }
                ok_e = ok_e && EToE(k, f) == e_ans[f];
                ok_f = ok_f && EToF(k, f) == f_ans[f];
                for (int p = 0; p < nfp; ++p) {
                    const int fp = p + f * nfp;
                    const int vp = bnd[f] ? ne * np + halo_off[f] + p + along[f] * nfp
                                          : e_ans[f] * np + fm(p, opposite[f]);
                    ok_m = ok_m && VMapM(fp, k) == k * np + fm(p, f);
                    ok_p = ok_p && VMapP(fp, k) == vp;
                }
            }
        }
    }
    Check(ok_e, "EToE (Fortran test, 0-based)");
    Check(ok_f, "EToF (Fortran test, 0-based)");
    Check(ok_m, "VMapM (Fortran test, 0-based)");
    Check(ok_p, "VMapP (Fortran test, 0-based)");

    // One periodic tile faces itself across the opposite faces.
    const auto tmap = mesh.TileID_globalMap(), fmap = mesh.TileFaceID_globalMap();
    bool ok_t = true;
    for (int f = 0; f < 4; ++f) ok_t = ok_t && tmap(f, 0) == 0 && fmap(f, 0) == opposite[f];
    Check(ok_t, "global tile map of a single periodic tile");

    CheckMapConsistency(lc, "Fortran case");
}

void TestGeometry()
{
    std::cout << "TestGeometry\n";
    for (int p : {1, 3, 6}) {
        const QuadrilateralElement elem(p, false);
        const MeshRectDom2D mesh(3, 4, 0.0, 3.0, 1.0, 3.0, false, false, elem, 1, 1, 1, 1, 0);
        const LocalMesh2D& lc = mesh.LocalMesh(0);
        const int np = elem.Np(), nfp = elem.Nfp();
        const Real hx = 1.0, hy = 0.5;
        const auto x1 = elem.x1(), x2 = elem.x2();
        const auto pos_en = lc.pos_en();
        const auto J = lc.J();
        const auto Escale = lc.Escale();
        const auto normal = lc.normal_fn();
        const auto sJ = lc.sJ(), Fscale = lc.Fscale(), Gsqrt = lc.Gsqrt(), lon = lc.lon(), lat = lc.lat();
        const auto G_ij = lc.G_ij(), GIJ = lc.GIJ();
        const Real nx[4] = {0.0, 1.0, 0.0, -1.0}, ny[4] = {-1.0, 0.0, 1.0, 0.0};
        const Real sJ_ans[4] = {0.5 * hx, 0.5 * hy, 0.5 * hx, 0.5 * hy};
        bool ok_x = true, ok_j = true, ok_n = true, ok_g = true, ok_m = true;
        for (int k = 0; k < lc.Ne(); ++k) {
            const int i = k % 3, j = k / 3;
            for (int n = 0; n < np; ++n) {
                ok_x = ok_x && Near(pos_en(n, k, 0), i * hx + 0.5 * (x1(n) + 1.0) * hx)
                       && Near(pos_en(n, k, 1), 1.0 + j * hy + 0.5 * (x2(n) + 1.0) * hy);
                ok_j = ok_j && Near(J(n, k), 0.25 * hx * hy) && Near(Escale(n, k, 0, 0), 2.0 / hx)
                       && Near(Escale(n, k, 1, 1), 2.0 / hy) && Escale(n, k, 0, 1) == 0.0 && Escale(n, k, 1, 0) == 0.0;
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        ok_m = ok_m && G_ij(n, k, a, b) == (a == b ? 1.0 : 0.0) && GIJ(n, k, a, b) == (a == b ? 1.0 : 0.0);
                    }
                }
                ok_m = ok_m && lon(n, k) == 0.0 && lat(n, k) == 0.0;
            }
            for (int f = 0; f < 4; ++f) {
                for (int q = 0; q < nfp; ++q) {
                    const int fp = q + f * nfp;
                    ok_n = ok_n && Near(normal(fp, k, 0), nx[f]) && Near(normal(fp, k, 1), ny[f])
                           && Near(sJ(fp, k), sJ_ans[f]) && Near(Fscale(fp, k), sJ_ans[f] / (0.25 * hx * hy));
                }
            }
        }
        for (int k = 0; k < lc.NeA(); ++k) {
            for (int n = 0; n < np; ++n) ok_g = ok_g && Gsqrt(n, k) == 1.0;
        }
        const std::string tag = "p=" + std::to_string(p) + ": ";
        Check(ok_x, tag + "pos_en");
        Check(ok_j, tag + "J, Escale");
        Check(ok_n, tag + "normal_fn, sJ, Fscale");
        Check(ok_g, tag + "Gsqrt = 1 including the halo");
        Check(ok_m, tag + "G_ij = GIJ = identity, lon = lat = 0");
        Check(Near(mesh.DomVol(), 6.0), tag + "DomVol");
        CheckMapConsistency(lc, tag);
    }
}

void TestVMapBOrder()
{
    std::cout << "TestVMapBOrder\n";
    // The halo nodes follow the sides south, east, north, west; check where they are.
    const QuadrilateralElement elem(3, true);
    const MeshRectDom2D mesh(2, 3, 0.0, 2.0, 0.0, 3.0, false, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh2D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), nfp = elem.Nfp();
    const auto VMapB = lc.VMapB();
    const auto x = lc.pos_en();
    const int nside[4] = {2, 3, 2, 3};
    bool ok = true;
    int b = 0;
    for (int s = 0; s < 4; ++s) {
        for (int n = 0; n < nside[s] * nfp; ++n, ++b) {
            const int v = VMapB(b);
            const Real xv = x(v % np, v / np, 0), yv = x(v % np, v / np, 1);
            const bool on = (s == 0) ? Near(yv, 0.0) : (s == 1) ? Near(xv, 2.0) : (s == 2) ? Near(yv, 3.0) : Near(xv, 0.0);
            ok = ok && on;
        }
    }
    Check(ok && b == static_cast<int>(VMapB.extent(0)), "VMapB: south, east, north, west");

    // Widened halo: row ph of a south boundary node is ph nodes north of it, in the same element.
    namespace mu = FElib::mesh::meshutil2d;
    const auto w = mu::GenPatchBoundaryMapWide(VMapB, nfp, lc.NeX(), lc.NeY(), nfp);
    bool ok_w = w.size() == VMapB.extent(0) * static_cast<std::size_t>(nfp);
    const Real dy_node[4] = {1.0, 0.0, -1.0, 0.0}, dx_node[4] = {0.0, -1.0, 0.0, 1.0};
    std::size_t iso = 0, isso = 0;
    for (int s = 0; s < 4 && ok_w; ++s) {
        for (int ke = 0; ke < nside[s]; ++ke) {
            for (int ph = 0; ph < nfp; ++ph) {
                for (int q = 0; q < nfp; ++q) {
                    const int v0 = VMapB(iso + q + ke * nfp);
                    const int v = w[isso + q + ph * nfp + ke * nfp * nfp];
                    const int i0 = (v0 % np) % nfp, j0 = (v0 % np) / nfp, i1 = (v % np) % nfp, j1 = (v % np) / nfp;
                    ok_w = ok_w && v / np == v0 / np && i1 - i0 == static_cast<int>(dx_node[s]) * ph
                           && j1 - j0 == static_cast<int>(dy_node[s]) * ph;
                }
            }
        }
        iso += nside[s] * nfp;
        isso += nside[s] * nfp * nfp;
    }
    Check(ok_w, "GenPatchBoundaryMapWide: rows move inward within the element");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(VMapB, nfp + 1, lc.NeX(), lc.NeY(), nfp); },
                "GenPatchBoundaryMapWide: halo_size > Nfp");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(VMapB, 1, lc.NeX() + 1, lc.NeY(), nfp); },
                "GenPatchBoundaryMapWide: VMapB of a wrong size");
}

//! The matching of the face nodes when those of the neighboring faces are in another order.
void TestNodeOrder()
{
    std::cout << "TestNodeOrder\n";
    const QuadrilateralElement elem(5, true);
    const MeshRectDom2D mesh(3, 2, 0.0, 1.0e-3, 0.0, 1.0e3, false, false, elem, 1, 1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    const size_t np = elem.Np(), ne = lc.Ne(), nf = elem.NfpTot(), nfp = elem.Nfp();
    std::vector<int> fm(nf), M(nf * ne), P(nf * ne), mM(nf * ne), mP(nf * ne);
    for (size_t f = 0; f < 4; ++f) {  // reversed on the north and west faces
        for (size_t i = 0; i < nfp; ++i) fm[i + f * nfp] = elem.Fmask()(f < 2 ? i : nfp - 1 - i, f);
    }
    const auto v = [&](std::vector<int>& a) { return FElib::utility::HostView<int, 2>(a.data(), nf, ne); };
    FElib::mesh::meshutil2d::BuildInteriorMap(v(M), v(P), v(mM), v(mP), lc.pos_en(), lc.EToE(), lc.EToF(),
                                              FElib::utility::HostView<const int, 2>(fm.data(), nfp, size_t(4)));
    bool ok = true;
    size_t ninterior = 0;
    const auto pos = lc.pos_en();
    for (size_t i = 0; i < nf * ne; ++i) {
        const size_t m = M[i], q = P[i], ke = i / nf, f = i % nf / nfp;
        ok = ok && M[mP[i]] == P[i] && q / np == static_cast<size_t>(lc.EToE()(ke, f)) &&
             std::abs(pos(m % np, m / np, 0) - pos(q % np, q / np, 0)) < 1e-15 &&
             std::abs(pos(m % np, m / np, 1) - pos(q % np, q / np, 1)) < 1e-9;
        ninterior += (q / np != ke);
    }
    Check(ok, "BuildInteriorMap: neighboring faces with another order of the nodes");
    Check(ninterior == 2 * (2 * 2 + 3) * nfp, "BuildInteriorMap: number of the interior face nodes");
}

void TestMultiRank()
{
    std::cout << "TestMultiRank\n";
    // 3 x 2 tiles over 6 processes; periodic in y only.
    const QuadrilateralElement elem(2, true);
    const int nx = 3, ny = 2;
    for (int r = 0; r < nx * ny; ++r) {
        const MeshRectDom2D mesh(6, 4, 0.0, 3.0, 0.0, 2.0, false, true, elem, 1, nx, ny, nx * ny, r);
        const LocalMesh2D& lc = mesh.LocalMesh(0);
        const int i = r % nx, j = r / nx;
        const std::string tag = "rank " + std::to_string(r) + ": ";
        Check(lc.NeX() == 2 && lc.NeY() == 2 && lc.TileID() == r && lc.PRC_myrank() == r, tag + "sizes, IDs");
        Check(Near(lc.xmin(), i) && Near(lc.xmax(), i + 1.0) && Near(lc.ymin(), j) && Near(lc.ymax(), j + 1.0),
              tag + "extent");
        CheckMapConsistency(lc, tag);
        if (r != 0) continue;
        const auto tmap = mesh.TileID_globalMap(), fmap = mesh.TileFaceID_globalMap();
        bool ok = true;
        for (int t = 0; t < nx * ny; ++t) {
            const int ti = t % nx, tj = t / nx;
            const int e_ans[4] = {ti + ((tj + ny - 1) % ny) * nx, ti < nx - 1 ? t + 1 : t, ti + ((tj + 1) % ny) * nx,
                                  ti > 0 ? t - 1 : t};
            const int f_ans[4] = {2, ti < nx - 1 ? 3 : 1, 0, ti > 0 ? 1 : 3};
            for (int f = 0; f < 4; ++f) ok = ok && tmap(f, t) == e_ans[f] && fmap(f, t) == f_ans[f];
            ok = ok && mesh.PRCrank_globalMap()(t) == t && mesh.TileID_global2localMap()(t) == 0;
        }
        Check(ok, "global tile maps (non-periodic x, periodic y)");
    }
}

void TestMultiLocalMesh()
{
    std::cout << "TestMultiLocalMesh\n";
    // 2 x 2 tiles, two local meshes in each of two processes.
    const QuadrilateralElement elem(2, true);
    for (int r = 0; r < 2; ++r) {
        const MeshRectDom2D mesh(4, 4, 0.0, 4.0, 0.0, 4.0, true, true, elem, 2, 2, 2, 2, r);
        for (int n = 0; n < 2; ++n) {
            const LocalMesh2D& lc = mesh.LocalMesh(n);
            const int t = n + 2 * r;
            const std::string tag = "tile " + std::to_string(t) + ": ";
            Check(lc.LcdomID() == n && lc.TileID() == t && Near(lc.xmin(), 2.0 * (t % 2))
                      && Near(lc.ymin(), 2.0 * (t / 2)) && lc.Ne() == 4,
                  tag + "IDs, extent");
            Check(mesh.TileID_global2localMap()(t) == n && mesh.PRCrank_globalMap()(t) == r, tag + "local / rank maps");
        }
    }
}

void TestDeviceData()
{
    std::cout << "TestDeviceData\n";
    const QuadrilateralElement elem(2, true);
    const MeshRectDom2D mesh(3, 2, 0.0, 3.0, 0.0, 2.0, false, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh2D& lc = mesh.LocalMesh(0);
    const auto d = lc.DeviceData();
    Check(d.Ne == 6 && d.NeA == 16 && d.Nv == 12 && d.Ndim == 2 && d.NeX == 3 && d.NeY == 2, "sizes");
    Check(d.xmin == 0.0 && d.xmax == 3.0 && d.ymin == 0.0 && d.ymax == 2.0, "extent");
    Check(d.VMapP.extent(0) == 12 && d.Escale.extent(2) == 2 && d.G_ij.extent(1) == 6 && d.VMapB.extent(0) == 30,
          "shapes");
    if constexpr (!FElib::utility::kHasDevice) {
        Check(d.VMapP.data() == lc.VMapP().data() && d.GIJ.data() == lc.GIJ().data(),
              "without a device, the device views are the host arrays");
    }
}

void TestMeshInfo()
{
    std::cout << "TestMeshInfo\n";
    const QuadrilateralElement elem(2, true);
    const MeshRectDom2D mesh(4, 2, -1.0, 1.0, 0.0, 1.0, true, false, elem, 1, 2, 1, 2, 1);
    Check(mesh.DimTypeNum() == 4 && mesh.DimInfo(MeshRectDom2D::kDimTypeID_X).name == "x"
              && mesh.DimInfo(MeshRectDom2D::kDimTypeID_Y).name == "y"
              && mesh.DimInfo(MeshRectDom2D::kDimTypeID_XY).name == "xy"
              && mesh.DimInfo(MeshRectDom2D::kDimTypeID_XYT).name == "xyt",
          "DimInfo");
    Check(mesh.NeGX() == 4 && mesh.NeGY() == 2 && mesh.NprcX() == 2 && mesh.NprcY() == 1 && mesh.IsPeriodicX()
              && !mesh.IsPeriodicY() && mesh.NsideTile() == 4 && mesh.xmin_gl() == -1.0 && mesh.ymax_gl() == 1.0,
          "global sizes and flags");
    Check(&mesh.RefElem2D() == &elem && &mesh.LocalMesh(0).RefElem2D() == &elem, "reference element");
}

void TestErrors()
{
    std::cout << "TestErrors\n";
    const QuadrilateralElement elem(2, true);
    CheckThrows([&] { MeshRectDom2D(4, 4, 0.0, 1.0, 0.0, 1.0, false, false, elem, 1, 2, 1, 1, 0); },
                "NprcX * NprcY != number of tiles");
    CheckThrows([&] { MeshRectDom2D(5, 4, 0.0, 1.0, 0.0, 1.0, false, false, elem, 1, 2, 1, 2, 0); },
                "NeGX not divisible by NprcX");
    CheckThrows([&] { MeshRectDom2D(4, 3, 0.0, 1.0, 0.0, 1.0, false, false, elem, 1, 1, 2, 2, 0); },
                "NeGY not divisible by NprcY");
    CheckThrows([&] { MeshRectDom2D(4, 4, 1.0, 0.0, 0.0, 1.0, false, false, elem, 1, 1, 1, 1, 0); },
                "reversed x extent");
    CheckThrows([&] { MeshRectDom2D(4, 4, 0.0, 1.0, 0.0, 1.0, false, false, elem, 1, 1, 1, 1, 1); },
                "myrank >= nprocs");
    const MeshRectDom2D mesh(4, 4, 0.0, 1.0, 0.0, 1.0, false, false, elem, 1, 1, 1, 1, 0);
    CheckThrows([&] { (void)mesh.LocalMesh(1); }, "LocalMesh out of range");
}

}  // namespace

int main()
{
    return RunTestMain("test_mesh_rectdom2d_cpp", [] {
        TestFortranCase();
        TestGeometry();
        TestVMapBOrder();
        TestNodeOrder();
        TestMultiRank();
        TestMultiLocalMesh();
        TestDeviceData();
        TestMeshInfo();
        TestErrors();
    });
}
