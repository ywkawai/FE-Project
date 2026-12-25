/*
 * @par Description
 * Comparison with the Fortran version of the cubed-sphere meshes
 * (mesh::MeshCubedSphereDom3D and its 2D mesh; Fortran MeshCubedSphereDom3D with
 * shallow_approx = .true.), with a C++ main program: the maps of the tiles and all
 * the arrays of the local meshes, before and after setting the metrics of the
 * vertical coordinate. The program runs in one process and builds the meshes of
 * several ranks of several numbers of processes (building needs no communication).
 *
 * The bit identity is not required: the tolerance is relative to the largest
 * |value| of the array.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

extern "C" {
void felib_cmp_csmesh_f_init(int porder_h, int porder_v, int NeG, int NeGZ, double RPlanet, double zmin, double zmax,
                             const double* FZ, int nlocal, int nprocs, int myrank, double* dom_vol, int* ok);
void felib_cmp_csmesh_f_final();
void felib_cmp_csmesh_f_maps(int Ntile, int* t3, int* f3, int* p3, int* t2, int* f2, int* p2, int* lc, int* rank);
void felib_cmp_csmesh_f_vcoord(int n, int Np, int NeA, const double* GsqrtV, const double* zlev, const double* G13,
                               const double* G23);
void felib_cmp_csmesh_f_lc2d(int n, int Np, int Ne, int NeA, int NfpTot, int NB, int* ids, double* ext, double* pos_en,
                             double* normal_fn, double* sJ, double* J, double* Escale, double* Fscale, double* Gsqrt,
                             double* G_ij, double* GIJ, double* lon, double* lat, int* VMapM, int* VMapP, int* VMapB);
void felib_cmp_csmesh_f_lc3d(int n, int Np, int Ne, int NeA, int NfpTot, int NB, int Np2, int Ne2, int* ids,
                             double* ext, double* pos_en, double* normal_fn, double* sJ, double* J, double* Escale,
                             double* Fscale, double* Gsqrt, double* G_ij, double* GIJ, double* lon, double* lat,
                             int* VMapM, int* VMapP, int* VMapB, double* GsqrtH, double* zlev, double* gam, double* GI3,
                             int* EMap);
}

using namespace FElib::test;
using FElib::mesh::MeshCubedSphereDom3D;
using FElib::utility::HostView;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-14;

//! Results over the local meshes and cases: the largest relative difference of each array.
struct Diffs {
    std::vector<std::pair<std::string, double>> d;
    void Add(const std::string& name, const double* c, const std::vector<double>& f)
    {
        double amax = 0.0, diff = 0.0;
        for (size_t i = 0; i < f.size(); ++i) {
            amax = std::max(amax, std::abs(f[i]));
            const double e = std::abs(f[i] - c[i]);
            diff = (e <= diff) ? diff : e;  // NaN is kept
        }
        const double r = (diff == 0.0) ? 0.0 : diff / amax;
        for (auto& x : d) {
            if (x.first == name) {
                x.second = (r <= x.second) ? x.second : r;
                return;
            }
        }
        d.emplace_back(name, r);
    }
    void Report(const std::string& tag) const
    {
        for (const auto& x : d) {
            std::cout << "    " << x.first << ": " << x.second << "\n";
            Check(x.second <= kTol, tag + x.first);
        }
    }
};

//! f (1-based) = c (0-based) + 1
bool SameIDs(const int* c, const std::vector<int>& f)
{
    for (size_t i = 0; i < f.size(); ++i) {
        if (c[i] + 1 != f[i]) return false;
    }
    return true;
}

template <typename MeshT>
bool SameMaps(const MeshT& m, const std::vector<int>& t, const std::vector<int>& f, const std::vector<int>& p)
{
    bool ok = SameIDs(m.TileID_globalMap().data(), t) && SameIDs(m.TilePanelID_globalMap().data(), p);
    for (size_t i = 0; i < f.size(); ++i) {
        const int face = m.TileFaceID_globalMap().data()[i] + 1;
        ok = ok && f[i] == (m.TileFaceReversed_globalMap().data()[i] ? -face : face);
    }
    return ok;
}

struct Arrays {
    std::vector<int> ids, VMapM, VMapP, VMapB, EMap;
    std::vector<double> ext, pos, nrm, sJ, J, Esc, Fsc, G, Gd, Gu, lon, lat, GH, zlev, gam, GI3;
};

template <typename LM>
Arrays Alloc(const LM& lc, size_t np2, size_t ne2, size_t nd)
{
    const size_t np = lc.RefElem().Np(), nf = lc.RefElem().NfpTot(), ne = lc.Ne(), neA = lc.NeA();
    Arrays a;
    a.ids.assign(7, -1);
    a.ext.assign(2 * nd, NAN);
    a.pos.assign(np * ne * nd, NAN), a.nrm.assign(nf * ne * nd, NAN), a.sJ.assign(nf * ne, NAN), a.J.assign(np * ne, NAN);
    a.Esc.assign(np * ne * nd * nd, NAN), a.Fsc.assign(nf * ne, NAN), a.G.assign(np * neA, NAN);
    a.Gd.assign(np2 * ne2 * 4, NAN), a.Gu = a.Gd, a.lon.assign(np2 * ne2, NAN), a.lat = a.lon, a.GH = a.lon;
    a.VMapM.assign(nf * ne, -1), a.VMapP = a.VMapM, a.VMapB.assign(lc.VMapB().extent(0), -1), a.EMap.assign(ne, -1);
    a.zlev.assign(np * ne, NAN), a.gam.assign(np * neA, NAN), a.GI3.assign(np * neA * 2, NAN);
    return a;
}

//! The arrays common to the 2D and 3D local meshes; returns the comparison of the integers.
template <typename LM>
bool CompareCommon(const LM& lc, const Arrays& a, Diffs& d, const std::string& s)
{
    d.Add(s + "pos_en", lc.pos_en().data(), a.pos);
    d.Add(s + "normal_fn", lc.normal_fn().data(), a.nrm);
    d.Add(s + "sJ", lc.sJ().data(), a.sJ);
    d.Add(s + "J", lc.J().data(), a.J);
    d.Add(s + "Escale", lc.Escale().data(), a.Esc);
    d.Add(s + "Fscale", lc.Fscale().data(), a.Fsc);
    d.Add(s + "Gsqrt", lc.Gsqrt().data(), a.G);
    d.Add(s + "G_ij", lc.G_ij().data(), a.Gd);
    d.Add(s + "GIJ", lc.GIJ().data(), a.Gu);
    return a.ids[0] == lc.TileID() + 1 && a.ids[1] == lc.PanelID() + 1 && a.ids[2] == lc.Ne() && a.ids[3] == lc.NeA() &&
           a.ids[4] == lc.NeX() && a.ids[6] == static_cast<int>(lc.VMapB().extent(0)) &&
           SameIDs(lc.VMapM().data(), a.VMapM) && SameIDs(lc.VMapP().data(), a.VMapP) && SameIDs(lc.VMapB().data(), a.VMapB);
}

void Compare(int porder_h, int porder_v, int NeG, int nlocal, int nprocs, const std::vector<int>& ranks)
{
    const std::string tag = std::to_string(nprocs) + " processes, " + std::to_string(nlocal) + " local meshes, p_h = " +
                            std::to_string(porder_h) + ": ";
    std::cout << tag << "\n";
    const double R = FElib::common::Const().RADIUS, ztop = 30.0e3;
    const std::vector<double> FZ = {0.0, 5.0e3, 14.0e3, ztop};
    const FElib::element::HexahedralElement elem(porder_h, porder_v, false);
    Diffs d;
    bool ok_maps = true, ok_int = true, ok_vol = true;
    for (const int r : ranks) {
        MeshCubedSphereDom3D mesh(NeG, NeG, 3, R, 0.0, ztop, elem, nlocal, nprocs, r, FZ);
        int ok = 0;
        double vol[2];
        felib_cmp_csmesh_f_init(porder_h, porder_v, NeG, 3, R, 0.0, ztop, FZ.data(), nlocal, nprocs, r, vol, &ok);
        if (ok != 1) {
            Check(false, tag + "RP of FElib (Fortran) is double");
            return;
        }
        ok_vol = ok_vol && std::abs(vol[0] - mesh.Mesh2D().DomVol()) <= kTol * vol[0] &&
                 std::abs(vol[1] - mesh.DomVol()) <= kTol * vol[1];

        const size_t nt = static_cast<size_t>(nlocal * nprocs);
        std::vector<int> t3(6 * nt), f3(6 * nt), p3(6 * nt), t2(4 * nt), f2(4 * nt), p2(4 * nt), l(nt), rk(nt);
        felib_cmp_csmesh_f_maps(static_cast<int>(nt), t3.data(), f3.data(), p3.data(), t2.data(), f2.data(), p2.data(),
                                l.data(), rk.data());
        ok_maps = ok_maps && SameMaps(mesh, t3, f3, p3) && SameMaps(mesh.Mesh2D(), t2, f2, p2) &&
                  SameIDs(mesh.TileID_global2localMap().data(), l) &&
                  std::equal(rk.begin(), rk.end(), mesh.PRCrank_globalMap().data());

        for (int n = 0; n < nlocal; ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto& lc2 = *lc.LcMesh2D();
            const int np = elem.Np(), nf = elem.NfpTot(), np2 = elem.Nfp_v(), nf2 = lc2.RefElem2D().NfpTot();
            Arrays a = Alloc(lc2, np2, lc2.Ne(), 2);
            felib_cmp_csmesh_f_lc2d(n + 1, np2, lc2.Ne(), lc2.NeA(), nf2, static_cast<int>(a.VMapB.size()), a.ids.data(),
                                    a.ext.data(), a.pos.data(), a.nrm.data(), a.sJ.data(), a.J.data(), a.Esc.data(),
                                    a.Fsc.data(), a.G.data(), a.Gd.data(), a.Gu.data(), a.lon.data(), a.lat.data(),
                                    a.VMapM.data(), a.VMapP.data(), a.VMapB.data());
            ok_int = ok_int && CompareCommon(lc2, a, d, "2D ") && a.ids[5] == lc2.NeY();
            const double ext2[4] = {lc2.xmin(), lc2.xmax(), lc2.ymin(), lc2.ymax()};
            d.Add("2D extent", ext2, a.ext);
            d.Add("2D lon", lc2.lon().data(), a.lon);
            d.Add("2D lat", lc2.lat().data(), a.lat);

            for (int vcoord = 0; vcoord < 2; ++vcoord) {
                const size_t len = static_cast<size_t>(np) * lc.NeA();
                if (vcoord == 1) {
                    std::vector<double> gv(len), z(len), g13(len), g23(len);
                    for (size_t i = 0; i < len; ++i) {
                        gv[i] = 1.0 + 0.1 * std::sin(1.0 * i), z[i] = 1.0e3 * std::sin(2.0 * i);
                        g13[i] = 0.1 * std::sin(3.0 * i), g23[i] = 0.1 * std::sin(4.0 * i);
                    }
                    const auto v = [&](const std::vector<double>& x) { return HostView<const double, 2>(x.data(), np, lc.NeA()); };
                    mesh.SetGeometricWithVCoord(n, v(gv), v(z), v(g13), v(g23));
                    felib_cmp_csmesh_f_vcoord(n + 1, np, lc.NeA(), gv.data(), z.data(), g13.data(), g23.data());
                }
                Arrays b = Alloc(lc, np2, lc.Ne2D(), 3);
                felib_cmp_csmesh_f_lc3d(n + 1, np, lc.Ne(), lc.NeA(), nf, static_cast<int>(b.VMapB.size()), np2, lc.Ne2D(),
                                        b.ids.data(), b.ext.data(), b.pos.data(), b.nrm.data(), b.sJ.data(), b.J.data(),
                                        b.Esc.data(), b.Fsc.data(), b.G.data(), b.Gd.data(), b.Gu.data(), b.lon.data(),
                                        b.lat.data(), b.VMapM.data(), b.VMapP.data(), b.VMapB.data(), b.GH.data(),
                                        b.zlev.data(), b.gam.data(), b.GI3.data(), b.EMap.data());
                const std::string s = vcoord ? "3D (vertical coordinate) " : "3D ";
                ok_int = ok_int && CompareCommon(lc, b, d, s) && b.ids[5] == lc.NeZ() && SameIDs(lc.EMap3Dto2D().data(), b.EMap);
                const double ext3[6] = {lc.xmin(), lc.xmax(), lc.ymin(), lc.ymax(), lc.zmin(), lc.zmax()};
                d.Add(s + "extent", ext3, b.ext);
                d.Add(s + "lon2D", lc.lon2D().data(), b.lon);
                d.Add(s + "lat2D", lc.lat2D().data(), b.lat);
                d.Add(s + "GsqrtH", lc.GsqrtH().data(), b.GH);
                d.Add(s + "zlev", lc.zlev().data(), b.zlev);
                d.Add(s + "gam", lc.gam().data(), b.gam);
                d.Add(s + "GI3", lc.GI3().data(), b.GI3);
            }
        }
        felib_cmp_csmesh_f_final();
    }
    Check(ok_vol, tag + "DomVol");
    Check(ok_maps, tag + "maps of the tiles");
    Check(ok_int, tag + "IDs, sizes, VMapM, VMapP, VMapB, EMap3Dto2D");
    d.Report(tag);
}

}  // namespace

int main()
{
    FElib::common::ScaleSetup("compare_mesh_cubedsphere");
    FElib::common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_mesh_cubedsphere", [] {
        Compare(3, 3, 4, 6, 1, {0});
        Compare(7, 4, 2, 1, 6, {0, 1, 2, 3, 4, 5});
        Compare(3, 2, 4, 4, 6, {0, 1, 2, 3, 4, 5});  // several tiles per panel with 6 or fewer processes
        Compare(3, 2, 4, 12, 2, {0, 1});
        Compare(3, 2, 6, 54, 1, {0});
        Compare(3, 2, 6, 1, 24, {0, 3, 6, 9, 14, 19, 23});
        Compare(2, 2, 6, 1, 54, {0, 4, 13, 22, 31, 40, 45, 53});
    });
    FElib::common::ScaleFinalize();
    return ret;
}
