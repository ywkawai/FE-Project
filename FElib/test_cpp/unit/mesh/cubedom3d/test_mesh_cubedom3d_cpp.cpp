/*
 * @par Description
 * Unit test of the C++ 3D box mesh (MeshCubeDom3D, LocalMesh3D, meshutil3d)
 * and of the boundary information (MeshBndInfo).
 *
 * TestFortranCase uses the configuration and the expected connectivity of the
 * Fortran test FElib/test/FE/mesh_cubedom3d_hexahedral (NeGX = NeGY = NeGZ = 3,
 * p_h = p_v = 2, periodic, one process), converted to 0-based indices. The
 * other expected values are derived independently (closed forms of a box mesh).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_bndinfo.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_3d.hpp"
#include "utility/device.hpp"

using namespace FElib::test;
using FElib::element::HexahedralElement;
using FElib::mesh::LocalMesh3D;
using FElib::mesh::MeshBndInfo;
using FElib::mesh::MeshCubeDom3D;
using FElib::utility::HostView;
using Real = double;

namespace {

bool Near(Real a, Real b, Real tol = 1e-13) { return std::abs(a - b) <= tol * (1.0 + std::abs(b)); }

int NodeID(const HexahedralElement& e, int i, int j, int k)
{
    const int nh = e.Nnode_h1D();
    return i + j * nh + k * nh * nh;
}

//! Interior face nodes match a neighbor node at the same position with
//! consistent MapP; halo face nodes map back through VMapB, and there are
//! 2*(NeX+NeY)*NeZ*Nfp_h + 2*NeX*NeY*Nfp_v of them, numbered consecutively from Np*Ne.
void CheckMapConsistency(const LocalMesh3D& lc, const std::string& tag)
{
    const auto& elem = lc.RefElem3D();
    const int np = elem.Np(), nfpTot = elem.NfpTot();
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
                bool same = p >= 0;
                for (int d = 0; d < 3 && same; ++d) same = Near(x(m % np, m / np, d), x(p % np, p / np, d));
                ok_int = ok_int && same && VMapM(q % nfpTot, q / nfpTot) == p;
            }
        }
    }
    bool once = true;
    for (int s : seen) once = once && s == 1;
    const int nx = lc.NeX(), ny = lc.NeY(), nz = lc.NeZ();
    Check(ok_int, tag + ": interior face nodes match their neighbors");
    Check(ok_halo && once, tag + ": every halo node is used once and maps back through VMapB");
    Check(static_cast<int>(VMapB.extent(0)) == 2 * (nx + ny) * nz * elem.Nfp_h() + 2 * nx * ny * elem.Nfp_v()
              && lc.NeA() == lc.Ne() + 2 * (nx + ny) * nz + 2 * nx * ny,
          tag + ": number of halo nodes, NeA");
}

void TestFortranCase()
{
    std::cout << "TestFortranCase\n";
    const HexahedralElement elem(2, 2, true);
    const MeshCubeDom3D mesh(3, 3, 3, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, true, true, true, elem, 1, 1, 1, 1, 0);
    const LocalMesh3D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), nh = elem.Nnode_h1D(), nv = elem.Nnode_v();
    const int nfp_h = elem.Nfp_h(), nfp_v = elem.Nfp_v();
    const int nx = lc.NeX(), ny = lc.NeY(), nz = lc.NeZ(), ne = lc.Ne();

    Check(nx == 3 && ny == 3 && nz == 3 && ne == 27 && lc.Nv() == 64 && lc.NeA() == 27 + 36 + 18
              && lc.Ne2D() == 9 && lc.Ne2DA() == 21,
          "NeX, NeY, NeZ, Ne, Nv, NeA, Ne2D, Ne2DA");

    const auto EToE = lc.EToE(), EToF = lc.EToF(), VMapM = lc.VMapM(), VMapP = lc.VMapP();
    const auto elemID = [&](int i, int j, int k) { return i + j * nx + k * nx * ny; };
    bool ok_e = true, ok_f = true, ok_m = true, ok_p = true;
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int ke = elemID(i, j, k);
                int e_ans[6] = {elemID(i, j - 1, k), elemID(i + 1, j, k), elemID(i, j + 1, k),
                                elemID(i - 1, j, k), elemID(i, j, k - 1), elemID(i, j, k + 1)};
                int f_ans[6] = {2, 3, 0, 1, 5, 4};
                const bool bnd[6] = {j == 0, i == nx - 1, j == ny - 1, i == 0, k == 0, k == nz - 1};
                // Offset of each side's halo nodes and the position of this element along the side.
                const int lat = 2 * nfp_h * (nx + ny) * nz;
                const int halo_off[6] = {0, nfp_h * nx * nz, nfp_h * (nx + ny) * nz, nfp_h * (2 * nx + ny) * nz, lat,
                                         lat + nx * ny * nfp_v};
                const int along[6] = {i + k * nx, j + k * ny, i + k * nx, j + k * ny, i + j * nx, i + j * nx};
                for (int f = 0; f < 6; ++f) {
                    if (bnd[f]) {
                        e_ans[f] = ke;
                        f_ans[f] = f;
                    }
                    ok_e = ok_e && EToE(ke, f) == e_ans[f];
                    ok_f = ok_f && EToF(ke, f) == f_ans[f];
                }
                for (int q = 0; q < nv; ++q) {
                    for (int p = 0; p < nh; ++p) {
                        const int n = p + q * nh;
                        const int m_ans[4] = {NodeID(elem, p, 0, q), NodeID(elem, nh - 1, p, q),
                                              NodeID(elem, p, nh - 1, q), NodeID(elem, 0, p, q)};
                        const int p_ans[4] = {NodeID(elem, p, nh - 1, q), NodeID(elem, 0, p, q),
                                              NodeID(elem, p, 0, q), NodeID(elem, nh - 1, p, q)};
                        for (int f = 0; f < 4; ++f) {
                            const int fp = n + f * nfp_h;
                            const int vp = bnd[f] ? ne * np + halo_off[f] + n + along[f] * nfp_h
                                                  : e_ans[f] * np + p_ans[f];
                            ok_m = ok_m && VMapM(fp, ke) == ke * np + m_ans[f];
                            ok_p = ok_p && VMapP(fp, ke) == vp;
                        }
                    }
                }
                for (int q = 0; q < nh; ++q) {
                    for (int p = 0; p < nh; ++p) {
                        const int n = p + q * nh;
                        const int m_ans[2] = {NodeID(elem, p, q, 0), NodeID(elem, p, q, nv - 1)};
                        const int p_ans[2] = {NodeID(elem, p, q, nv - 1), NodeID(elem, p, q, 0)};
                        for (int f = 0; f < 2; ++f) {
                            const int fp = 4 * nfp_h + n + f * nfp_v;
                            const int vp = bnd[4 + f] ? ne * np + halo_off[4 + f] + n + along[4 + f] * nfp_v
                                                      : e_ans[4 + f] * np + p_ans[f];
                            ok_m = ok_m && VMapM(fp, ke) == ke * np + m_ans[f];
                            ok_p = ok_p && VMapP(fp, ke) == vp;
                        }
                    }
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
    const int opposite[6] = {2, 3, 0, 1, 5, 4};
    bool ok_t = true;
    for (int f = 0; f < 6; ++f) ok_t = ok_t && tmap(f, 0) == 0 && fmap(f, 0) == opposite[f];
    Check(ok_t, "global tile map of a single periodic tile");

    CheckMapConsistency(lc, "Fortran case");
}

void TestGeometry()
{
    std::cout << "TestGeometry\n";
    const std::vector<Real> FZ = {0.0, 0.5, 1.5, 3.0};
    const std::pair<int, int> orders[] = {{1, 1}, {3, 2}, {2, 5}};  // (PolyOrder_h, PolyOrder_v)
    for (const auto& pq : orders) {
        const HexahedralElement elem(pq.first, pq.second, false);
        const MeshCubeDom3D mesh(3, 4, 3, 0.0, 3.0, 1.0, 3.0, 0.0, 3.0, false, false, false, elem, 1, 1, 1, 1, 0, FZ);
        const LocalMesh3D& lc = mesh.LocalMesh(0);
        const int np = elem.Np(), nfp_h = elem.Nfp_h(), nfp_v = elem.Nfp_v();
        const Real hx = 1.0, hy = 0.5;
        const auto x1 = elem.x1(), x2 = elem.x2(), x3 = elem.x3();
        const auto pos_en = lc.pos_en();
        const auto J = lc.J();
        const auto Escale = lc.Escale();
        const auto normal = lc.normal_fn();
        const auto sJ = lc.sJ(), Fscale = lc.Fscale(), Gsqrt = lc.Gsqrt(), zlev = lc.zlev(), gam = lc.gam();
        const auto GsqrtH = lc.GsqrtH(), lon2D = lc.lon2D(), lat2D = lc.lat2D();
        const auto GI3 = lc.GI3();
        const auto G_ij = lc.G_ij(), GIJ = lc.GIJ();
        const auto emap = lc.EMap3Dto2D();
        const Real nvec[6][3] = {{0, -1, 0}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, 0, -1}, {0, 0, 1}};
        bool ok_x = true, ok_j = true, ok_n = true, ok_g = true, ok_m = true, ok_e = true;
        for (int ke = 0; ke < lc.Ne(); ++ke) {
            const int i = ke % 3, j = (ke / 3) % 4, k = ke / 12;
            const Real hz = FZ[k + 1] - FZ[k], jac = 0.125 * hx * hy * hz;
            for (int n = 0; n < np; ++n) {
                const Real z = FZ[k] + 0.5 * (x3(n) + 1.0) * hz;
                ok_x = ok_x && Near(pos_en(n, ke, 0), i * hx + 0.5 * (x1(n) + 1.0) * hx)
                       && Near(pos_en(n, ke, 1), 1.0 + j * hy + 0.5 * (x2(n) + 1.0) * hy) && Near(pos_en(n, ke, 2), z)
                       && zlev(n, ke) == pos_en(n, ke, 2);
                ok_j = ok_j && Near(J(n, ke), jac) && Near(Escale(n, ke, 0, 0), 2.0 / hx)
                       && Near(Escale(n, ke, 1, 1), 2.0 / hy) && Near(Escale(n, ke, 2, 2), 2.0 / hz);
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) ok_j = ok_j && (a == b || Escale(n, ke, a, b) == 0.0);
                }
            }
            const Real sJ_ans[6] = {0.25 * hx * hz, 0.25 * hy * hz, 0.25 * hx * hz,
                                    0.25 * hy * hz, 0.25 * hx * hy, 0.25 * hx * hy};
            for (int f = 0; f < 6; ++f) {
                const int nfp = f < 4 ? nfp_h : nfp_v, s = f < 4 ? f * nfp_h : 4 * nfp_h + (f - 4) * nfp_v;
                for (int q = 0; q < nfp; ++q) {
                    for (int d = 0; d < 3; ++d) ok_n = ok_n && Near(normal(s + q, ke, d), nvec[f][d]);
                    ok_n = ok_n && Near(sJ(s + q, ke), sJ_ans[f]) && Near(Fscale(s + q, ke), sJ_ans[f] / jac);
                }
            }
            ok_e = ok_e && emap(ke) == i + j * 3;
        }
        for (int ke = 0; ke < lc.NeA(); ++ke) {
            for (int n = 0; n < np; ++n) {
                ok_g = ok_g && Gsqrt(n, ke) == 1.0 && gam(n, ke) == 1.0 && GI3(n, ke, 0) == 0.0 && GI3(n, ke, 1) == 0.0;
            }
        }
        for (int ke = 0; ke < lc.Ne2D(); ++ke) {
            for (int n = 0; n < nfp_v; ++n) {
                ok_m = ok_m && GsqrtH(n, ke) == 1.0 && lon2D(n, ke) == 0.0 && lat2D(n, ke) == 0.0;
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        ok_m = ok_m && G_ij(n, ke, a, b) == (a == b ? 1.0 : 0.0)
                               && GIJ(n, ke, a, b) == (a == b ? 1.0 : 0.0);
                    }
                }
            }
        }
        const std::string tag = "p=(" + std::to_string(pq.first) + "," + std::to_string(pq.second) + "): ";
        Check(ok_x, tag + "pos_en (non-uniform FZ), zlev");
        Check(ok_j, tag + "J, Escale");
        Check(ok_n, tag + "normal_fn, sJ, Fscale");
        Check(ok_g, tag + "Gsqrt = gam = 1, GI3 = 0 including the halo");
        Check(ok_m, tag + "GsqrtH = 1, G_ij = GIJ = identity, lon2D = lat2D = 0");
        Check(ok_e, tag + "EMap3Dto2D");
        Check(Near(lc.zmin(), 0.0) && Near(lc.zmax(), 3.0) && Near(mesh.DomVol(), 18.0), tag + "z extent, DomVol");
        CheckMapConsistency(lc, tag);
    }
}

void TestVMapBOrder()
{
    std::cout << "TestVMapBOrder\n";
    // The halo nodes follow the sides south, east, north, west, bottom, top; check where they are.
    const HexahedralElement elem(3, 2, true);
    const MeshCubeDom3D mesh(2, 3, 2, 0.0, 2.0, 0.0, 3.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh3D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), nh = elem.Nnode_h1D(), nfp_h = elem.Nfp_h(), nfp_v = elem.Nfp_v();
    const int nx = lc.NeX(), ny = lc.NeY(), nz = lc.NeZ();
    const auto VMapB = lc.VMapB();
    const auto x = lc.pos_en();
    const int nside[6] = {nx * nz, ny * nz, nx * nz, ny * nz, nx * ny, nx * ny};
    bool ok = true;
    int b = 0;
    for (int s = 0; s < 6; ++s) {
        const int nfp = s < 4 ? nfp_h : nfp_v;
        for (int n = 0; n < nside[s] * nfp; ++n, ++b) {
            const int v = VMapB(b);
            const Real xv = x(v % np, v / np, 0), yv = x(v % np, v / np, 1), zv = x(v % np, v / np, 2);
            const bool on = (s == 0)   ? Near(yv, 0.0)
                            : (s == 1) ? Near(xv, 2.0)
                            : (s == 2) ? Near(yv, 3.0)
                            : (s == 3) ? Near(xv, 0.0)
                            : (s == 4) ? Near(zv, 0.0)
                                       : Near(zv, 1.0);
            ok = ok && on;
        }
    }
    Check(ok && b == static_cast<int>(VMapB.extent(0)), "VMapB: south, east, north, west, bottom, top");

    // Widened halo: row ph of a lateral boundary node is ph nodes inward of it, in the same element.
    namespace mu = FElib::mesh::meshutil3d;
    const auto w = mu::GenPatchBoundaryMapWide(VMapB, nh, 1, nx, ny, nz, nfp_h, nfp_v, nh);
    const std::size_t nlat = static_cast<std::size_t>(2 * (nx + ny) * nz * nfp_h);
    bool ok_w = w.size() == nlat * static_cast<std::size_t>(nh) + (VMapB.extent(0) - nlat);
    const int dj[4] = {1, 0, -1, 0}, di[4] = {0, -1, 0, 1};
    std::size_t iso = 0, isso = 0;
    for (int s = 0; s < 4 && ok_w; ++s) {
        for (int ke = 0; ke < nside[s]; ++ke) {
            for (int ph = 0; ph < nh; ++ph) {
                for (int q = 0; q < nfp_h; ++q) {
                    const int v0 = VMapB(iso + q + ke * nfp_h);
                    const int v = w[isso + q + ph * nfp_h + ke * nfp_h * nh];
                    const int n0 = v0 % np, n1 = v % np;
                    ok_w = ok_w && v / np == v0 / np && n1 % nh - n0 % nh == di[s] * ph
                           && (n1 / nh) % nh - (n0 / nh) % nh == dj[s] * ph && n1 / (nh * nh) == n0 / (nh * nh);
                }
            }
        }
        iso += static_cast<std::size_t>(nside[s] * nfp_h);
        isso += static_cast<std::size_t>(nside[s] * nfp_h * nh);
    }
    for (std::size_t i = nlat; i < VMapB.extent(0) && ok_w; ++i) ok_w = w[nlat * nh + (i - nlat)] == VMapB(i);
    Check(ok_w, "GenPatchBoundaryMapWide: lateral rows move inward, bottom/top copied");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(VMapB, nh + 1, 1, nx, ny, nz, nfp_h, nfp_v, nh); },
                "GenPatchBoundaryMapWide: halo_size_h > Nnode_h1D");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(VMapB, 1, 2, nx, ny, nz, nfp_h, nfp_v, nh); },
                "GenPatchBoundaryMapWide: halo_size_v != 1");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(VMapB, 1, 1, nx, ny, nz + 1, nfp_h, nfp_v, nh); },
                "GenPatchBoundaryMapWide: VMapB of a wrong size");
}

//! The matching of the face nodes when those of the neighboring faces are in another order.
void TestNodeOrder()
{
    std::cout << "TestNodeOrder\n";
    const HexahedralElement elem(4, 3, true);
    // very different extents in x, y and z
    const MeshCubeDom3D mesh(3, 2, 2, 0.0, 1.0e-3, 0.0, 1.0, 0.0, 3.0e4, false, false, false, elem, 1, 1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    const size_t np = elem.Np(), ne = lc.Ne(), nf = elem.NfpTot(), nh = elem.Nfp_h(), nv = elem.Nfp_v();
    // reversed on the north, west and top faces
    std::vector<int> fh(nh * 4), fv(nv * 2);
    for (size_t f = 0; f < 4; ++f) {
        for (size_t i = 0; i < nh; ++i) fh[i + f * nh] = elem.Fmask_h()(f < 2 ? i : nh - 1 - i, f);
    }
    for (size_t f = 0; f < 2; ++f) {
        for (size_t i = 0; i < nv; ++i) fv[i + f * nv] = elem.Fmask_v()(f < 1 ? i : nv - 1 - i, f);
    }
    std::vector<int> M(nf * ne), P(nf * ne), mM(nf * ne), mP(nf * ne);
    const auto v = [&](std::vector<int>& a) { return FElib::utility::HostView<int, 2>(a.data(), nf, ne); };
    FElib::mesh::meshutil3d::BuildInteriorMap(v(M), v(P), v(mM), v(mP), lc.pos_en(), lc.EToE(), lc.EToF(),
                                              FElib::utility::HostView<const int, 2>(fh.data(), nh, size_t(4)),
                                              FElib::utility::HostView<const int, 2>(fv.data(), nv, size_t(2)));
    bool ok = true;
    size_t ninterior = 0;
    const auto pos = lc.pos_en();
    for (size_t ke = 0; ke < ne; ++ke) {
        for (size_t fp = 0; fp < nf; ++fp) {
            const size_t f = fp < 4 * nh ? fp / nh : 4 + (fp - 4 * nh) / nv, i = fp + nf * ke;
            const size_t m = M[i], q = P[i];
            ok = ok && M[mP[i]] == P[i] && q / np == static_cast<size_t>(lc.EToE()(ke, f));
            ninterior += (q / np != ke);
            const Real eps[3] = {1e-15, 1e-12, 1e-8};
            for (size_t d = 0; d < 3; ++d) ok = ok && std::abs(pos(m % np, m / np, d) - pos(q % np, q / np, d)) < eps[d];
        }
    }
    Check(ok, "BuildInteriorMap: neighboring faces with another order of the nodes");
    Check(ninterior == 2 * ((2 * 2 * 2 + 3 * 2) * nh + 3 * 2 * nv), "BuildInteriorMap: number of the interior face nodes");
}

void TestVmapZ()
{
    std::cout << "TestVmapZ\n";
    const HexahedralElement elem(2, 3, true);
    const MeshCubeDom3D mesh(2, 2, 3, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh3D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), nfpTot = elem.NfpTot(), nfp_h = elem.Nfp_h(), nfp_v = elem.Nfp_v();
    const int ne = lc.Ne(), nz = lc.NeZ(), ne2D = lc.Ne2D();
    std::vector<int> m3(nfpTot * ne), p3(nfpTot * ne), m1(nfpTot * nz), p1(nfpTot * nz);
    const HostView<int, 2> VM3(m3.data(), nfpTot, ne), VP3(p3.data(), nfpTot, ne);
    const HostView<int, 2> VM1(m1.data(), nfpTot, nz), VP1(p1.data(), nfpTot, nz);
    lc.GetVmapZ3D(VM3, VP3);
    lc.GetVmapZ1D(VM1, VP1);
    const auto VMapM = lc.VMapM(), VMapP = lc.VMapP();

    // GetVmapZ3D: VMapM is the mesh's; VMapP is the mesh's on the interior
    // bottom/top faces and VMapM elsewhere.
    bool ok3 = true;
    for (int ke = 0; ke < ne; ++ke) {
        const int kz = ke / ne2D;
        for (int fp = 0; fp < nfpTot; ++fp) {
            const bool interior_v = (fp >= 4 * nfp_h && fp < 4 * nfp_h + nfp_v && kz > 0)
                                    || (fp >= 4 * nfp_h + nfp_v && kz < nz - 1);
            ok3 = ok3 && VM3(fp, ke) == VMapM(fp, ke) && VP3(fp, ke) == (interior_v ? VMapP(fp, ke) : VMapM(fp, ke));
        }
    }
    Check(ok3, "GetVmapZ3D");
    // GetVmapZ1D: the same for one column (elements ke_z = 0, ..., NeZ-1):
    // the same nodes, and the neighbor one level below/above.
    bool ok1b = true;
    for (int kz = 0; kz < nz; ++kz) {
        const int ke = kz * ne2D;
        for (int fp = 0; fp < nfpTot; ++fp) {
            const int e1 = VP1(fp, kz) / np, e3 = VP3(fp, ke) / np;
            ok1b = ok1b && VM1(fp, kz) % np == VM3(fp, ke) % np && VM1(fp, kz) / np == kz
                   && VP1(fp, kz) % np == VP3(fp, ke) % np && e1 - kz == (e3 - ke) / ne2D;
        }
    }
    Check(ok1b, "GetVmapZ1D");
    std::vector<int> bad(nfpTot * (nz + 1));
    CheckThrows([&] { lc.GetVmapZ1D(HostView<int, 2>(bad.data(), nfpTot, nz + 1), VP1); }, "GetVmapZ1D: wrong shape");
    CheckThrows([&] { lc.GetVmapZ3D(VM1, VP1); }, "GetVmapZ3D: wrong shape");
}

void TestMultiRank()
{
    std::cout << "TestMultiRank\n";
    // 2 x 2 tiles over 4 processes; periodic in x and z.
    const HexahedralElement elem(2, 1, true);
    const int nx = 2, ny = 2;
    for (int r = 0; r < nx * ny; ++r) {
        const MeshCubeDom3D mesh(4, 2, 2, 0.0, 2.0, 0.0, 1.0, 0.0, 1.0, true, false, true, elem, 1, nx, ny, nx * ny, r);
        const LocalMesh3D& lc = mesh.LocalMesh(0);
        const int i = r % nx, j = r / nx;
        const std::string tag = "rank " + std::to_string(r) + ": ";
        Check(lc.NeX() == 2 && lc.NeY() == 1 && lc.NeZ() == 2 && lc.TileID() == r && lc.PRC_myrank() == r,
              tag + "sizes, IDs");
        Check(Near(lc.xmin(), i) && Near(lc.xmax(), i + 1.0) && Near(lc.ymin(), 0.5 * j)
                  && Near(lc.ymax(), 0.5 * (j + 1)) && lc.zmin() == 0.0 && lc.zmax() == 1.0,
              tag + "extent");
        const auto& lc2 = mesh.Mesh2D().LocalMesh(0);
        Check(lc.LcMesh2D() == &lc2 && lc2.TileID() == lc.TileID() && lc2.xmin() == lc.xmin()
                  && lc2.ymax() == lc.ymax() && lc2.NeX() == lc.NeX(),
              tag + "2D local mesh of the same tile");
        CheckMapConsistency(lc, tag);
        if (r != 0) continue;
        const auto tmap = mesh.TileID_globalMap(), fmap = mesh.TileFaceID_globalMap();
        bool ok = true;
        for (int t = 0; t < nx * ny; ++t) {
            const int ti = t % nx, tj = t / nx;
            const int e_ans[6] = {tj > 0 ? t - nx : t, ti + 1 < nx ? t + 1 : tj * nx, tj + 1 < ny ? t + nx : t,
                                  ti > 0 ? t - 1 : nx - 1 + tj * nx, t, t};
            const int f_ans[6] = {tj > 0 ? 2 : 0, 3, tj + 1 < ny ? 0 : 2, 1, 5, 4};
            for (int f = 0; f < 6; ++f) ok = ok && tmap(f, t) == e_ans[f] && fmap(f, t) == f_ans[f];
            ok = ok && mesh.PRCrank_globalMap()(t) == t && mesh.TileID_global2localMap()(t) == 0;
        }
        Check(ok, "global tile maps (periodic x and z, non-periodic y)");
        const auto tmap2 = mesh.Mesh2D().TileID_globalMap();
        bool ok2 = true;
        for (int t = 0; t < nx * ny; ++t) {
            for (int f = 0; f < 4; ++f) ok2 = ok2 && tmap2(f, t) == tmap(f, t);
        }
        Check(ok2, "the 2D mesh has the same lateral tile maps");
    }
}

void TestMultiLocalMesh()
{
    std::cout << "TestMultiLocalMesh\n";
    // 2 x 2 tiles, two local meshes in each of two processes.
    const HexahedralElement elem(2, 2, true);
    for (int r = 0; r < 2; ++r) {
        const MeshCubeDom3D mesh(4, 4, 2, 0.0, 4.0, 0.0, 4.0, 0.0, 1.0, true, true, false, elem, 2, 2, 2, 2, r);
        for (int n = 0; n < 2; ++n) {
            const LocalMesh3D& lc = mesh.LocalMesh(n);
            const int t = n + 2 * r;
            const std::string tag = "tile " + std::to_string(t) + ": ";
            Check(lc.LcdomID() == n && lc.TileID() == t && Near(lc.xmin(), 2.0 * (t % 2))
                      && Near(lc.ymin(), 2.0 * (t / 2)) && lc.Ne() == 8 && lc.LcMesh2D() == &mesh.Mesh2D().LocalMesh(n),
                  tag + "IDs, extent, 2D local mesh");
            Check(mesh.TileID_global2localMap()(t) == n && mesh.PRCrank_globalMap()(t) == r, tag + "local / rank maps");
        }
    }
}

void TestVCoord()
{
    std::cout << "TestVCoord\n";
    const HexahedralElement elem(1, 1, true);
    MeshCubeDom3D mesh(2, 1, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh3D& lc = mesh.LocalMesh(0);
    const std::size_t np = static_cast<std::size_t>(elem.Np()), neA = static_cast<std::size_t>(lc.NeA());
    std::vector<Real> gs(np * neA), zl(np * neA), g13(np * neA), g23(np * neA);
    for (std::size_t i = 0; i < np * neA; ++i) {
        gs[i] = 1.0 + 0.01 * i;
        zl[i] = 2.0 * i;
        g13[i] = 0.1 * i;
        g23[i] = -0.2 * i;
    }
    using CV = HostView<const Real, 2>;
    mesh.SetGeometricWithVCoord(0, CV(gs.data(), np, neA), CV(zl.data(), np, neA), CV(g13.data(), np, neA),
                                CV(g23.data(), np, neA));
    const auto Gsqrt = lc.Gsqrt(), zlev = lc.zlev();
    const auto GI3 = lc.GI3();
    bool ok = true;
    for (std::size_t ke = 0; ke < neA; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            const std::size_t i = p + ke * np;
            ok = ok && Gsqrt(p, ke) == gs[i] && GI3(p, ke, 0) == g13[i] && GI3(p, ke, 1) == g23[i];
            if (ke < static_cast<std::size_t>(lc.Ne())) ok = ok && zlev(p, ke) == zl[i];
        }
    }
    Check(ok, "SetGeometricWithVCoord: zlev (interior), Gsqrt and GI3 (with the halo)");
    CheckThrows([&] { mesh.SetGeometricWithVCoord(0, CV(gs.data(), np, neA - 1), CV(zl.data(), np, neA),
                                                  CV(g13.data(), np, neA), CV(g23.data(), np, neA)); },
                "SetGeometricWithVCoord: wrong shape");
    CheckThrows([&] { mesh.SetGeometricWithVCoord(1, CV(gs.data(), np, neA), CV(zl.data(), np, neA),
                                                  CV(g13.data(), np, neA), CV(g23.data(), np, neA)); },
                "SetGeometricWithVCoord: lcdomID out of range");
}

void TestDeviceData()
{
    std::cout << "TestDeviceData\n";
    const HexahedralElement elem(2, 1, true);
    const MeshCubeDom3D mesh(3, 2, 2, 0.0, 3.0, 0.0, 2.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh3D& lc = mesh.LocalMesh(0);
    const auto d = lc.DeviceData();
    Check(d.Ne == 12 && d.NeA == 12 + 20 + 12 && d.Nv == 36 && d.Ndim == 3 && d.NeX == 3 && d.NeY == 2 && d.NeZ == 2
              && d.Ne2D == 6 && d.Ne2DA == 16,
          "sizes");
    Check(d.xmin == 0.0 && d.xmax == 3.0 && d.ymin == 0.0 && d.ymax == 2.0 && d.zmin == 0.0 && d.zmax == 1.0,
          "extent");
    Check(d.VMapP.extent(0) == static_cast<std::size_t>(elem.NfpTot()) && d.Escale.extent(3) == 3
              && d.G_ij.extent(0) == static_cast<std::size_t>(elem.Nfp_v()) && d.G_ij.extent(1) == 6
              && d.GI3.extent(1) == 44 && d.EMap3Dto2D.extent(0) == 12,
          "shapes");
    if constexpr (!FElib::utility::kHasDevice) {
        Check(d.VMapP.data() == lc.VMapP().data() && d.zlev.data() == lc.zlev().data(),
              "without a device, the device views are the host arrays");
    }
}

void TestMeshInfo()
{
    std::cout << "TestMeshInfo\n";
    const HexahedralElement elem(3, 2, false);
    const MeshCubeDom3D mesh(4, 2, 3, -1.0, 1.0, 0.0, 1.0, 0.0, 0.3, true, false, false, elem, 1, 2, 1, 2, 1);
    const char* names[8] = {"x", "y", "z", "z", "xy", "xyt", "xyz", "xyzt"};
    bool ok = mesh.DimTypeNum() == 8;
    for (int i = 0; i < 8; ++i) ok = ok && mesh.DimInfo(i).name == names[i];
    Check(ok && MeshCubeDom3D::kDimTypeID_XYZT == 7, "DimInfo");
    Check(mesh.NeGX() == 4 && mesh.NeGY() == 2 && mesh.NeGZ() == 3 && mesh.NprcX() == 2 && mesh.NprcY() == 1
              && mesh.NprcZ() == 1 && mesh.IsPeriodicX() && !mesh.IsPeriodicY() && !mesh.IsPeriodicZ()
              && mesh.NsideTile() == 6 && mesh.zmax_gl() == 0.3,
          "global sizes and flags");
    const auto& FZ = mesh.FZ();
    Check(FZ.size() == 4 && FZ[0] == 0.0 && Near(FZ[1], 0.1) && Near(FZ[2], 0.2) && FZ[3] == 0.3,
          "FZ: uniform when not given");
    Check(&mesh.RefElem3D() == &elem && &mesh.LocalMesh(0).RefElem3D() == &elem
              && mesh.RefElem2D().PolyOrder() == 3 && mesh.RefElem2D().IsLumpedMatrix() == false
              && &mesh.Mesh2D().RefElem2D() == &mesh.RefElem2D(),
          "reference elements (3D given, 2D owned)");
    Check(mesh.MeshRect2D().NeGX() == 4 && mesh.MeshRect2D().NprcX() == 2 && mesh.Mesh2D().PrcMyrank() == 1,
          "2D mesh of the horizontal plane");
}

void TestBndInfo()
{
    std::cout << "TestBndInfo\n";
    namespace m = FElib::mesh;
    Check(m::BndTypeNameToID("NONSPEC") == m::kBndTypeNospecID && m::BndTypeNameToID("PERIODIC") == 1
              && m::BndTypeNameToID("SLIP") == 2 && m::BndTypeNameToID("NOSLIP  ") == 3
              && m::BndTypeNameToID("ADIABATIC") == 4 && m::BndTypeNameToID("FIXVAL") == m::kBndTypeFixvalID,
          "BndTypeNameToID (trailing blanks ignored)");
    CheckThrows([] { (void)m::BndTypeNameToID("slip"); }, "BndTypeNameToID: unknown name");

    MeshBndInfo bnd(6, "VelBC");
    const Real undef = FElib::common::Const().UNDEF8;
    bool ok0 = bnd.ListSize() == 6 && bnd.Tag() == "VelBC" && bnd.FnodeNum() == 0;
    for (int i = 0; i < 6; ++i) ok0 = ok0 && bnd.list()(i) == m::kBndTypeNospecID && bnd.val()(i) == undef;
    Check(ok0, "initial values: NONSPEC, UNDEF8");
    bnd.Set(1, 3, "SLIP");
    bnd.Set(3, 6, m::kBndTypeFixvalID, 2.5);
    bnd.Set(0, 0, "NOSLIP");  // empty range
    const int list_ans[6] = {0, 2, 2, 5, 5, 5};
    bool ok1 = true;
    for (int i = 0; i < 6; ++i) ok1 = ok1 && bnd.list()(i) == list_ans[i] && bnd.val()(i) == (i >= 3 ? 2.5 : undef);
    Check(ok1, "Set by name / ID, with a value, on half-open ranges");
    CheckThrows([&] { bnd.Set(4, 7, 1); }, "Set: ie > ListSize()");
    CheckThrows([&] { bnd.Set(3, 2, 1); }, "Set: is > ie");
    CheckThrows([] { MeshBndInfo(-1); }, "negative list_size");

    // Face node list of a box mesh: the bottom halo nodes are SLIP, the top ones FIXVAL.
    const HexahedralElement elem(2, 1, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, false, elem, 1, 1, 1, 1, 0);
    const LocalMesh3D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), nfp_h = elem.Nfp_h(), nfp_v = elem.Nfp_v();
    const int nlat = 2 * (lc.NeX() + lc.NeY()) * lc.NeZ() * nfp_h, nb = lc.NeX() * lc.NeY() * nfp_v;
    MeshBndInfo vbc(static_cast<int>(lc.VMapB().extent(0)));
    vbc.Set(0, nlat, "PERIODIC");
    vbc.Set(nlat, nlat + nb, "SLIP");
    vbc.Set(nlat + nb, nlat + 2 * nb, "FIXVAL", 1.0);
    vbc.SetFacenodeList({m::kBndTypeSlipID, m::kBndTypeNoslipID}, lc.VMapP(), np * lc.Ne());
    bool ok2 = vbc.FnodeNum() == nb;
    for (int i = 0; i < vbc.FnodeNum() && ok2; ++i) {
        const int fp = vbc.fnode_p()(i), ke = vbc.fnode_ke()(i);
        ok2 = vbc.fnode_type()(i) == m::kBndTypeSlipID && fp >= 4 * nfp_h && fp < 4 * nfp_h + nfp_v
              && ke / lc.Ne2D() == 0;
        if (i > 0) ok2 = ok2 && (ke > vbc.fnode_ke()(i - 1) || (ke == vbc.fnode_ke()(i - 1) && fp > vbc.fnode_p()(i - 1)));
    }
    Check(ok2, "SetFacenodeList: the bottom face nodes, in (ke, fp) order");
    vbc.SetFacenodeList({m::kBndTypeFixvalID, m::kBndTypePeriodicID}, lc.VMapP(), np * lc.Ne());
    Check(vbc.FnodeNum() == nlat + nb, "SetFacenodeList: replaced by a new selection");
    const auto d = vbc.DeviceData();
    Check(d.list_size == lc.VMapB().extent(0) && d.fnode_num == static_cast<std::size_t>(nlat + nb)
              && d.fnode_ke.extent(0) == d.fnode_num,
          "DeviceData");
    MeshBndInfo small(2);
    CheckThrows([&] { small.SetFacenodeList({0}, lc.VMapP(), np * lc.Ne()); },
                "SetFacenodeList: VMapP beyond the list");
}

void TestErrors()
{
    std::cout << "TestErrors\n";
    const HexahedralElement elem(2, 2, true);
    CheckThrows([&] { MeshCubeDom3D(4, 4, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 2, 1, 1, 0); },
                "NprcX * NprcY != number of tiles");
    CheckThrows([&] { MeshCubeDom3D(5, 4, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 2, 1, 2, 0); },
                "NeGX not divisible by NprcX");
    CheckThrows([&] { MeshCubeDom3D(4, 4, 0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0); },
                "NeGZ < 1");
    CheckThrows([&] { MeshCubeDom3D(4, 4, 2, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, false, false, false, elem, 1, 1, 1, 1, 0); },
                "reversed z extent");
    CheckThrows([&] { MeshCubeDom3D(4, 4, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0,
                                    {0.0, 1.0}); },
                "FZ of a wrong size");
    CheckThrows([&] { MeshCubeDom3D(4, 4, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0,
                                    {0.0, 0.7, 0.5}); },
                "FZ not increasing");
    CheckThrows([&] { MeshCubeDom3D(4, 4, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 1); },
                "myrank >= nprocs");
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    CheckThrows([&] { (void)mesh.LocalMesh(1); }, "LocalMesh out of range");
    // A 2D local mesh of another size is rejected.
    FElib::mesh::CubeLocalDomain3D dom;
    dom.NeX = 3;
    dom.NeY = 2;
    dom.xmax = dom.ymax = 1.0;
    dom.FZ = {0.0, 1.0};
    CheckThrows([&] { LocalMesh3D(0, elem, 0, dom, &mesh.Mesh2D().LocalMesh(0)); }, "LocalMesh3D: mismatched lcmesh2D");
}

}  // namespace

int main()
{
    return RunTestMain("test_mesh_cubedom3d_cpp", [] {
        TestFortranCase();
        TestGeometry();
        TestVMapBOrder();
        TestNodeOrder();
        TestVmapZ();
        TestMultiRank();
        TestMultiLocalMesh();
        TestVCoord();
        TestDeviceData();
        TestMeshInfo();
        TestBndInfo();
        TestErrors();
    });
}
