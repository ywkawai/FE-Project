/*
 * @par Description
 * Unit test of the C++ 1D mesh (MeshLineDom1D, LocalMesh1D, meshutil1d).
 *
 * TestFortranCase uses the configuration and the expected connectivity of the
 * Fortran test FElib/test/FE/mesh_linedom1d (NeG = 4, p = 2, one process),
 * converted to 0-based indices. The other expected values are derived
 * independently (closed forms of the uniform/non-uniform line meshes).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_line.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"
#include "mesh/scale_meshutil_1d.hpp"
#include "utility/device.hpp"

using namespace FElib::test;
using FElib::element::LineElement;
using FElib::mesh::LocalMesh1D;
using FElib::mesh::MeshLineDom1D;
using FElib::utility::HostView;
using Real = double;

namespace {

bool Near(Real a, Real b, Real tol = 1e-14) { return std::abs(a - b) <= tol * (1.0 + std::abs(b)); }

//! Interior faces: the neighbor node is at the same position, and MapP/VMapP
//! are consistent. Boundary faces: VMapP points to the halo, and VMapB gives
//! back the own node.
void CheckMapConsistency(const LocalMesh1D& lc, const std::string& tag)
{
    const int np = lc.RefElem().Np();
    const int nfpTot = lc.RefElem().NfpTot();
    const auto VMapM = lc.VMapM(), VMapP = lc.VMapP(), MapP = lc.MapP();
    const auto VMapB = lc.VMapB();
    const auto x = lc.pos_en();
    bool ok_int = true, ok_halo = true;
    int nhalo = 0;
    for (int ke = 0; ke < lc.Ne(); ++ke) {
        for (int fp = 0; fp < nfpTot; ++fp) {
            const int m = VMapM(fp, ke), p = VMapP(fp, ke);
            if (p >= np * lc.Ne()) {
                ++nhalo;
                ok_halo = ok_halo && (VMapB(p - np * lc.Ne()) == m);
            } else {
                const int q = MapP(fp, ke);
                ok_int = ok_int && p >= 0 && Near(x(m % np, m / np, 0), x(p % np, p / np, 0))
                         && VMapM(q % nfpTot, q / nfpTot) == p;
            }
        }
    }
    Check(ok_int, tag + ": interior face nodes match their neighbors");
    Check(ok_halo, tag + ": halo face nodes map back through VMapB");
    Check(nhalo == static_cast<int>(VMapB.extent(0)) && nhalo == 2, tag + ": two halo face nodes");
}

void TestFortranCase()
{
    std::cout << "TestFortranCase\n";
    const int NeG = 4, p = 2;
    const LineElement elem(p, true);
    const MeshLineDom1D mesh(NeG, -1.0, 1.0, elem, 1, 1, 0);
    const LocalMesh1D& lc = mesh.LocalMesh(0);
    const int np = elem.Np(), ne = lc.Ne();

    Check(mesh.LocalMeshNum() == 1 && mesh.PrcNum() == 1 && mesh.LocalMeshNumGlobal() == 1, "mesh sizes");
    Check(ne == 4 && lc.NeS() == 0 && lc.NeE() == 4 && lc.NeA() == 6 && lc.Nv() == 5, "Ne, NeS, NeE, NeA, Nv");
    Check(lc.LcdomID() == 0 && lc.TileID() == 0 && lc.PanelID() == 0 && lc.PRC_myrank() == 0, "IDs");

    const auto EToE = lc.EToE(), EToF = lc.EToF(), VMapM = lc.VMapM(), VMapP = lc.VMapP();
    const auto MapM = lc.MapM(), MapP = lc.MapP();
    bool ok_e = true, ok_f = true, ok_m = true, ok_p = true, ok_mm = true, ok_mp = true;
    for (int k = 0; k < ne; ++k) {
        int e_ans[2] = {k - 1, k + 1}, f_ans[2] = {1, 0};
        int vm_ans[2] = {k * np, (k + 1) * np - 1}, vp_ans[2] = {k * np - 1, (k + 1) * np};
        int mp_ans[2] = {1 + (k - 1) * 2, (k + 1) * 2};
        if (k == 0) {
            e_ans[0] = 0; f_ans[0] = 0; vp_ans[0] = ne * np + 0; mp_ans[0] = 0;
        }
        if (k == ne - 1) {
            e_ans[1] = ne - 1; f_ans[1] = 1; vp_ans[1] = ne * np + 1; mp_ans[1] = 1 + k * 2;
        }
        for (int f = 0; f < 2; ++f) {
            ok_e = ok_e && EToE(k, f) == e_ans[f];
            ok_f = ok_f && EToF(k, f) == f_ans[f];
            ok_m = ok_m && VMapM(f, k) == vm_ans[f];
            ok_p = ok_p && VMapP(f, k) == vp_ans[f];
            ok_mm = ok_mm && MapM(f, k) == f + 2 * k;
            ok_mp = ok_mp && MapP(f, k) == mp_ans[f];
        }
    }
    Check(ok_e, "EToE (Fortran test, 0-based)");
    Check(ok_f, "EToF (Fortran test, 0-based)");
    Check(ok_m, "VMapM (Fortran test, 0-based)");
    Check(ok_p, "VMapP (Fortran test, 0-based)");
    Check(ok_mm, "MapM");
    Check(ok_mp, "MapP (the boundary faces keep MapP = MapM)");

    const auto VMapB = lc.VMapB();
    Check(VMapB.extent(0) == 2 && VMapB(0) == 0 && VMapB(1) == ne * np - 1, "VMapB = {0, Ne*Np-1}");

    const auto pos_ev = lc.pos_ev();
    const auto EToV = lc.EToV();
    bool ok_v = true, ok_etov = true;
    for (int i = 0; i <= ne; ++i) ok_v = ok_v && Near(pos_ev(i, 0), -1.0 + 0.5 * i);
    for (int k = 0; k < ne; ++k) ok_etov = ok_etov && EToV(k, 0) == k && EToV(k, 1) == k + 1;
    Check(ok_v, "pos_ev");
    Check(ok_etov, "EToV");
    Check(lc.xmin() == -1.0 && lc.xmax() == 1.0, "xmin, xmax");

    // One tile: both of its faces face itself (the 1D global map is periodic).
    const auto tmap = mesh.TileID_globalMap(), fmap = mesh.TileFaceID_globalMap(), pmap = mesh.TilePanelID_globalMap();
    Check(tmap(0, 0) == 0 && tmap(1, 0) == 0 && fmap(0, 0) == 1 && fmap(1, 0) == 0 && pmap(0, 0) == 0
              && pmap(1, 0) == 0,
          "global tile maps of a single tile");
    Check(mesh.PRCrank_globalMap()(0) == 0 && mesh.TileID_global2localMap()(0) == 0, "rank / local maps");

    CheckMapConsistency(lc, "Fortran case");
}

void TestGeometry()
{
    std::cout << "TestGeometry\n";
    for (int p : {1, 3, 7}) {
        const LineElement elem(p, false);
        const MeshLineDom1D mesh(5, 2.0, 7.0, elem, 1, 1, 0);
        const LocalMesh1D& lc = mesh.LocalMesh(0);
        const int np = elem.Np(), ne = lc.Ne();
        const Real h = 1.0;
        const auto x1 = elem.x1();
        const auto pos_en = lc.pos_en();
        const auto J = lc.J();
        const auto Escale = lc.Escale();
        const auto normal = lc.normal_fn();
        const auto sJ = lc.sJ(), Fscale = lc.Fscale(), Gsqrt = lc.Gsqrt();
        bool ok_x = true, ok_j = true, ok_n = true, ok_g = true;
        for (int k = 0; k < ne; ++k) {
            for (int i = 0; i < np; ++i) {
                ok_x = ok_x && Near(pos_en(i, k, 0), 2.0 + k * h + 0.5 * (x1(i) + 1.0) * h);
                ok_j = ok_j && Near(J(i, k), 0.5 * h) && Near(Escale(i, k, 0, 0), 2.0 / h);
            }
            ok_n = ok_n && normal(0, k, 0) == -1.0 && normal(1, k, 0) == 1.0 && sJ(0, k) == 1.0 && sJ(1, k) == 1.0
                   && Near(Fscale(0, k), 2.0 / h) && Near(Fscale(1, k), 2.0 / h);
        }
        for (int k = 0; k < lc.NeA(); ++k) {
            for (int i = 0; i < np; ++i) ok_g = ok_g && Gsqrt(i, k) == 1.0;
        }
        const std::string tag = "p=" + std::to_string(p) + ": ";
        Check(ok_x, tag + "pos_en");
        Check(ok_j, tag + "J, Escale");
        Check(ok_n, tag + "normal_fn, sJ, Fscale");
        Check(ok_g, tag + "Gsqrt = 1 including the halo");
        Check(Near(mesh.DomVol(), 5.0), tag + "DomVol");
        CheckMapConsistency(lc, tag);
    }
}

void TestNonUniform()
{
    std::cout << "TestNonUniform\n";
    const std::vector<Real> FX = {0.0, 0.1, 0.3, 0.6, 1.0};
    const LineElement elem(2, true);
    const MeshLineDom1D mesh(4, 0.0, 1.0, elem, 1, 1, 0, FX);
    const LocalMesh1D& lc = mesh.LocalMesh(0);
    const auto pos_ev = lc.pos_ev(), J = lc.J(), Fscale = lc.Fscale();
    bool ok = true;
    for (int k = 0; k < 4; ++k) {
        const Real h = FX[k + 1] - FX[k];
        ok = ok && pos_ev(k, 0) == FX[k] && Near(J(0, k), 0.5 * h) && Near(Fscale(1, k), 2.0 / h);
    }
    Check(ok && pos_ev(4, 0) == 1.0, "pos_ev, J and Fscale follow FX");
    Check(mesh.FX() == FX, "FX is kept");
    CheckMapConsistency(lc, "non-uniform");
}

void TestMultiRank()
{
    std::cout << "TestMultiRank\n";
    const LineElement elem(3, true);
    const int nprocs = 3, NeG = 12;
    for (int r = 0; r < nprocs; ++r) {
        const MeshLineDom1D mesh(NeG, -1.0, 2.0, elem, 1, nprocs, r);
        const LocalMesh1D& lc = mesh.LocalMesh(0);
        const std::string tag = "rank " + std::to_string(r) + ": ";
        Check(lc.Ne() == 4 && lc.TileID() == r && lc.PRC_myrank() == r && mesh.PrcMyrank() == r, tag + "Ne, IDs");
        Check(lc.xmin() == mesh.FX()[4 * r] && lc.xmax() == mesh.FX()[4 * r + 4], tag + "extent");
        const auto tmap = mesh.TileID_globalMap(), fmap = mesh.TileFaceID_globalMap();
        bool ok = true;
        for (int t = 0; t < nprocs; ++t) {
            ok = ok && tmap(0, t) == (t + nprocs - 1) % nprocs && tmap(1, t) == (t + 1) % nprocs && fmap(0, t) == 1
                 && fmap(1, t) == 0 && mesh.PRCrank_globalMap()(t) == t && mesh.TileID_global2localMap()(t) == 0;
        }
        Check(ok, tag + "periodic global tile maps");
        CheckMapConsistency(lc, tag);
    }
}

void TestMultiLocalMesh()
{
    std::cout << "TestMultiLocalMesh\n";
    // Two local meshes in each of two processes: 4 tiles of 2 elements. (The
    // Fortran version would give each local mesh NeG / PRC_NUM = 4 elements
    // and overrun FX.)
    const LineElement elem(2, true);
    std::vector<Real> xmins;
    for (int r = 0; r < 2; ++r) {
        const MeshLineDom1D mesh(8, 0.0, 8.0, elem, 2, 2, r);
        for (int n = 0; n < 2; ++n) {
            const LocalMesh1D& lc = mesh.LocalMesh(n);
            const int t = n + 2 * r;
            Check(lc.Ne() == 2 && lc.LcdomID() == n && lc.TileID() == t, "rank " + std::to_string(r) + " local mesh "
                                                                           + std::to_string(n) + ": Ne, IDs");
            Check(lc.xmin() == 2.0 * t && lc.xmax() == 2.0 * t + 2.0, "tile " + std::to_string(t) + ": extent");
            Check(mesh.TileID_global2localMap()(t) == n && mesh.PRCrank_globalMap()(t) == r,
                  "tile " + std::to_string(t) + ": local / rank maps");
        }
    }
}

void TestDeviceData()
{
    std::cout << "TestDeviceData\n";
    const LineElement elem(2, true);
    const MeshLineDom1D mesh(4, -1.0, 1.0, elem, 1, 1, 0);
    const LocalMesh1D& lc = mesh.LocalMesh(0);
    const auto d = lc.DeviceData();
    Check(d.Ne == 4 && d.NeS == 0 && d.NeE == 4 && d.NeA == 6 && d.Nv == 5 && d.Ndim == 1, "sizes");
    Check(d.xmin == -1.0 && d.xmax == 1.0, "extent");
    Check(d.VMapP.extent(0) == 2 && d.VMapP.extent(1) == 4 && d.Gsqrt.extent(1) == 6 && d.VMapB.extent(0) == 2,
          "shapes");
    if constexpr (!FElib::utility::kHasDevice) {
        Check(d.VMapP.data() == lc.VMapP().data() && d.pos_en.data() == lc.pos_en().data(),
              "without a device, the device views are the host arrays");
    }
}

void TestMeshInfo()
{
    std::cout << "TestMeshInfo\n";
    const LineElement elem(2, true);
    const MeshLineDom1D mesh(4, -1.0, 1.0, elem, 1, 1, 0);
    Check(mesh.DimTypeNum() == 2 && mesh.DimInfo(MeshLineDom1D::kDimTypeID_X).name == "x"
              && mesh.DimInfo(MeshLineDom1D::kDimTypeID_XT).name == "xt" && mesh.DimInfo(0).unit == "m"
              && !mesh.DimInfo(0).positive_down,
          "DimInfo");
    Check(&mesh.RefElem() == &elem && &mesh.RefElem1D() == &elem && &mesh.LocalMesh(0).RefElem1D() == &elem,
          "reference element");
    Check(mesh.NeG() == 4 && mesh.Nprc() == 1 && mesh.xmin_gl() == -1.0 && mesh.xmax_gl() == 1.0
              && mesh.NsideTile() == 2,
          "global sizes");
}

void TestMeshUtil()
{
    std::cout << "TestMeshUtil\n";
    namespace mu = FElib::mesh::meshutil1d;
    std::vector<int> vmapB = {0, 11};
    const auto w = mu::GenPatchBoundaryMapWide(HostView<const int, 1>(vmapB.data(), 2), 3, 3);
    Check(w == std::vector<int>({0, 1, 2, 11, 10, 9}), "GenPatchBoundaryMapWide");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(HostView<const int, 1>(vmapB.data(), 2), 4, 3); },
                "GenPatchBoundaryMapWide: halo_size > Np");
    CheckThrows([&] { mu::GenPatchBoundaryMapWide(HostView<const int, 1>(vmapB.data(), 2), 0, 3); },
                "GenPatchBoundaryMapWide: halo_size = 0");

    // Two tiles: each is the neighbor of the other on both sides.
    std::vector<int> panel(2), pi(2), tm(4), fm(4), pm(4);
    mu::BuildGlobalMap(HostView<int, 1>(panel.data(), 2), HostView<int, 1>(pi.data(), 2), HostView<int, 2>(tm.data(), 2, 2),
                       HostView<int, 2>(fm.data(), 2, 2), HostView<int, 2>(pm.data(), 2, 2));
    Check(tm == std::vector<int>({1, 1, 0, 0}) && fm == std::vector<int>({1, 0, 1, 0}) && pi == std::vector<int>({0, 1})
              && panel == std::vector<int>({0, 0}),
          "BuildGlobalMap with two tiles");
}

void TestErrors()
{
    std::cout << "TestErrors\n";
    const LineElement elem(2, true);
    CheckThrows([&] { MeshLineDom1D(5, 0.0, 1.0, elem, 1, 2, 0); }, "NeG not divisible by the number of tiles");
    CheckThrows([&] { MeshLineDom1D(0, 0.0, 1.0, elem, 1, 1, 0); }, "NeG = 0");
    CheckThrows([&] { MeshLineDom1D(4, 0.0, 1.0, elem, 1, 2, 2); }, "myrank >= nprocs");
    CheckThrows([&] { MeshLineDom1D(4, 0.0, 1.0, elem, 1, 0, 0); }, "nprocs = 0");
    CheckThrows([&] { MeshLineDom1D(4, 0.0, 1.0, elem, 0, 1, 0); }, "NLocalMeshPerPrc = 0");
    CheckThrows([&] { MeshLineDom1D(4, 0.0, 1.0, elem, 1, 1, 0, {0.0, 0.5, 1.0}); }, "FX of a wrong size");
    CheckThrows([&] { MeshLineDom1D(4, 0.0, 1.0, elem, 1, 1, 0, {0.0, 0.5, 0.4, 0.8, 1.0}); },
                "FX not increasing");
    CheckThrows([&] { MeshLineDom1D(2, 1.0, 1.0, elem, 1, 1, 0); }, "empty domain");
    const MeshLineDom1D mesh(4, 0.0, 1.0, elem, 1, 1, 0);
    CheckThrows([&] { (void)mesh.LocalMesh(1); }, "LocalMesh out of range");
    CheckThrows([&] { (void)mesh.DimInfo(2); }, "DimInfo out of range");
}

}  // namespace

int main()
{
    return RunTestMain("test_mesh_linedom1d_cpp", [] {
        TestFortranCase();
        TestGeometry();
        TestNonUniform();
        TestMultiRank();
        TestMultiLocalMesh();
        TestDeviceData();
        TestMeshInfo();
        TestMeshUtil();
        TestErrors();
    });
}
