/*
 * @par Description
 * Unit test of the boundary conditions of the atmospheric dynamical cores
 * (fluid_dyn_solver::AtmDynBnd, FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_bnd.*),
 * without the Fortran version (the comparison with it is
 * FElib/test_cpp/compare/bnd_modalfilter):
 *  - the boundary lists: the number of face nodes with a velocity condition and
 *    of boundary flags for closed and partly periodic boxes split into local
 *    meshes (the boundaries between local meshes and the periodic ones get no
 *    condition), the thermal types and values;
 *  - SLIP: the momentum normal to the boundary (contravariant, with the metrics of
 *    the terrain-following coordinate) is reversed in the halo, so that its mean
 *    vanishes, and on a flat box the tangential components are kept;
 *  - NOSLIP: the momentum is reversed;
 *  - the conditions of the turbulence on a flat box: the fixed temperature, the stress on a SLIP wall
 *    without the tangential components, and the heat flux through an ADIABATIC wall zero;
 *  - the argument checks.
 * The fields are filled on the host, copied to the device, processed there and
 * copied back.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_bndinfo.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace ms = FElib::mesh;
using Real = double;
using std::size_t;

namespace {

fd::AtmDynBndParams AllBC(const std::string& vel)
{
    fd::AtmDynBndParams p;
    for (int b = 0; b < fd::kDomBndNum; ++b) p.vel_bc[static_cast<size_t>(b)] = vel;
    return p;
}

//! Number of face nodes with a velocity condition over the local meshes.
int CountFnodes(const fd::AtmDynBnd& bnd, const MeshCubeDom3D& mesh)
{
    int n = 0;
    for (int i = 0; i < mesh.LocalMeshNum(); ++i) n += bnd.VelBC(i).FnodeNum();
    return n;
}

void TestLists()
{
    std::cout << "TestLists\n";
    const HexahedralElement elem(2, 3, true);
    const int nfp_h = elem.Nfp_h(), nfp_v = elem.Nfp_v();
    const int NeX = 4, NeY = 3, NeZ = 2;
    {
        // closed box in two local meshes along x
        const MeshCubeDom3D mesh(NeX, NeY, NeZ, 0.0, 4.0, 0.0, 3.0, 0.0, 2.0, false, false, false, elem, 2, 2, 1, 1, 0);
        const fd::AtmDynBnd bnd(AllBC("SLIP"), mesh);
        const int want = nfp_h * NeZ * (2 * NeX + 2 * NeY) + 2 * nfp_v * NeX * NeY;
        Check(CountFnodes(bnd, mesh) == want, "closed box, 2 local meshes: face nodes on the domain boundary only (" +
                                                  std::to_string(want) + ")");
        int nflag = 0;
        for (int i = 0; i < 2; ++i) {
            const auto f = bnd.InquireBoundFlag(i);
            nflag += static_cast<int>(std::count(f.begin(), f.end(), true));
        }
        Check(nflag == want, "closed box: InquireBoundFlag agrees with the face node lists");
    }
    {
        // periodic in x and y: only the bottom and the top
        const MeshCubeDom3D mesh(NeX, NeY, NeZ, 0.0, 4.0, 0.0, 3.0, 0.0, 2.0, true, true, false, elem, 1, 1, 1, 1, 0);
        fd::AtmDynBndParams p = AllBC("NOSLIP");
        p.thermal_bc[fd::kDomBndBtm] = "FIXVAL";
        p.thermal_fixval[fd::kDomBndBtm] = 300.0;
        p.thermal_bc[fd::kDomBndEast] = "FIXVAL";  // periodic: not used
        p.thermal_fixval[fd::kDomBndEast] = 250.0;
        const fd::AtmDynBnd bnd(p, mesh);
        Check(CountFnodes(bnd, mesh) == 2 * nfp_v * NeX * NeY, "periodic in x and y: bottom and top only");
        const auto tl = bnd.ThermalBC(0).list();
        const auto tv = bnd.ThermalBC(0).val();
        int nfix = 0;
        bool val_ok = true;
        for (size_t i = 0; i < tl.extent(0); ++i) {
            if (tl(i) == ms::kBndTypeFixvalID) {
                ++nfix;
                val_ok = val_ok && tv(i) == 300.0;
            }
        }
        Check(nfix == nfp_v * NeX * NeY && val_ok, "thermal FIXVAL on the bottom with its value, not on the east");
        Check(bnd.VelBCID(fd::kDomBndTop) == ms::kBndTypeNoslipID, "VelBCID");
    }
    {
        fd::AtmDynBndParams p;
        p.vel_bc[fd::kDomBndTop] = "FREE";
        const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
        CheckThrows([&] { fd::AtmDynBnd bnd(p, mesh); }, "an unknown boundary type name throws");
    }
}

//! A closed box over a linear topography (terrain-following coordinate).
struct TerrainBox {
    HexahedralElement elem{3, 3, true};
    MeshCubeDom3D mesh{3, 2, 2, 0.0, 3000.0, 0.0, 2000.0, 0.0, 2000.0, false, false, false, elem, 1, 1, 1, 1, 0};

    explicit TerrainBox(Real sx, Real sy)
    {
        MeshField2D topo("topo", "m", mesh.MeshRect2D());
        const auto& lc2 = mesh.MeshRect2D().LocalMesh(0);
        const auto pos = lc2.pos_en();
        auto v = topo.Local(0).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) v(p, ke) = 100.0 + sx * pos(p, ke, 0) + sy * pos(p, ke, 1);
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
        comm.Put({&topo}, 0);
        comm.Exchange();
        comm.Get({&topo}, 0);
        topo.UpdateHost();
        MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
        const auto& lc = mesh.LocalMesh(0);
        ms::meshutil_vcoord::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(),
                                       GsqrtV.Local(0).val(), topo.Local(0).val(), 2000.0,
                                       ms::meshutil_vcoord::kTerrainFollowingID, lc, lc2);
        mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(),
                                    G23.Local(0).val());
    }
};

//! Random momentum in the interior (the halo is overwritten at the boundary nodes).
void FillMomentum(std::vector<MeshField3D>& mom)
{
    unsigned s = 12345u;
    for (auto& f : mom) {
        auto v = f.Local(0).val();
        for (size_t i = 0; i < v.extent(0) * v.extent(1); ++i) {
            s = s * 1664525u + 1013904223u;
            v.data()[i] = -10.0 + 20.0 * static_cast<Real>(s >> 8) / static_cast<Real>(1u << 24);
        }
        f.UpdateDevice();
    }
}

void CheckSlip(const std::string& name, Real sx, Real sy)
{
    TerrainBox box(sx, sy);
    const auto& lc = box.mesh.LocalMesh(0);
    const fd::AtmDynBnd bnd(AllBC("SLIP"), box.mesh);
    std::vector<MeshField3D> mom;
    for (const char* n : {"MOMX", "MOMY", "MOMZ"}) mom.emplace_back(n, "kg/m2/s", box.mesh);
    FillMomentum(mom);
    bnd.ApplyBCPrgVars(0, mom[0].Local(0), mom[1].Local(0), mom[2].Local(0));
    for (auto& f : mom) f.UpdateHost();

    const auto mx = mom[0].Local(0).val(), my = mom[1].Local(0).val(), mz = mom[2].Local(0).val();
    const auto vm = lc.VMapM(), vp = lc.VMapP();
    const auto nrm = lc.normal_fn();
    const auto g = lc.Gsqrt();
    const auto gi3 = lc.GI3();
    const auto& vbc = bnd.VelBC(0);
    Real err_n = 0.0, err_t = 0.0, scale = 0.0;
    const Real* const pmx = mx.data();
    const Real* const pmy = my.data();
    const Real* const pmz = mz.data();
    for (int ib = 0; ib < vbc.FnodeNum(); ++ib) {
        const size_t p = static_cast<size_t>(vbc.fnode_p()(static_cast<size_t>(ib)));
        const size_t ke = static_cast<size_t>(vbc.fnode_ke()(static_cast<size_t>(ib)));
        const size_t iM = static_cast<size_t>(vm(p, ke)), iP = static_cast<size_t>(vp(p, ke));
        const Real nx = nrm(p, ke, 0), ny = nrm(p, ke, 1), nz = nrm(p, ke, 2);
        // the normal momentum with the metrics of the M side (GsqrtH = 1 on a box)
        const Real gv = g.data()[iM], g13 = gi3.data()[iM], g23 = gi3.data()[iM + g.size()];
        const auto mn = [&](size_t i) {
            return pmx[i] * nx + pmy[i] * ny + (pmz[i] / gv + g13 * pmx[i] + g23 * pmy[i]) * nz;
        };
        err_n = std::max(err_n, std::abs(mn(iM) + mn(iP)));
        scale = std::max(scale, std::abs(mn(iM)));
        if (sx == 0.0 && sy == 0.0) {
            // flat: the tangential components are kept
            const Real tM[3] = {pmx[iM] * (1 - nx * nx), pmy[iM] * (1 - ny * ny), pmz[iM] * (1 - nz * nz)};
            const Real tP[3] = {pmx[iP] * (1 - nx * nx), pmy[iP] * (1 - ny * ny), pmz[iP] * (1 - nz * nz)};
            for (int d = 0; d < 3; ++d) err_t = std::max(err_t, std::abs(tM[d] - tP[d]));
        }
    }
    std::ostringstream m;
    m << name << ": SLIP reverses the normal momentum, max |mn(M) + mn(P)| = " << err_n << " (max |mn| " << scale
      << ", " << vbc.FnodeNum() << " face nodes)";
    Check(vbc.FnodeNum() > 0 && err_n <= 1e-12 * scale, m.str());
    if (sx == 0.0 && sy == 0.0) {
        // G13 and G23 of a constant topography are zero up to rounding (DG gradient)
        std::ostringstream mt;
        mt << name << ": SLIP keeps the tangential momentum on a flat box (max diff " << err_t << ")";
        Check(err_t <= 1e-12 * scale, mt.str());
    }
}

void TestSlip()
{
    std::cout << "TestSlip\n";
    CheckSlip("flat box", 0.0, 0.0);
    CheckSlip("linear topography", 0.05, -0.03);
}

void TestNoslip()
{
    std::cout << "TestNoslip\n";
    TerrainBox box(0.05, 0.02);
    const auto& lc = box.mesh.LocalMesh(0);
    const fd::AtmDynBnd bnd(AllBC("NOSLIP"), box.mesh);
    std::vector<MeshField3D> mom;
    for (const char* n : {"MOMX", "MOMY", "MOMZ"}) mom.emplace_back(n, "kg/m2/s", box.mesh);
    FillMomentum(mom);
    bnd.ApplyBCPrgVars(0, mom[0].Local(0), mom[1].Local(0), mom[2].Local(0));
    for (auto& f : mom) f.UpdateHost();
    const auto vm = lc.VMapM(), vp = lc.VMapP();
    const auto& vbc = bnd.VelBC(0);
    bool ok = vbc.FnodeNum() > 0;
    for (int ib = 0; ib < vbc.FnodeNum(); ++ib) {
        const size_t p = static_cast<size_t>(vbc.fnode_p()(static_cast<size_t>(ib)));
        const size_t ke = static_cast<size_t>(vbc.fnode_ke()(static_cast<size_t>(ib)));
        const size_t iM = static_cast<size_t>(vm(p, ke)), iP = static_cast<size_t>(vp(p, ke));
        for (const auto& f : mom) ok = ok && f.Local(0).val().data()[iP] == -f.Local(0).val().data()[iM];
    }
    Check(ok, "NOSLIP reverses the momentum in the halo");
}

//! The conditions of the numerical diffusion: SLIP at the bottom, NOSLIP at the top, ADIABATIC at the
//! north, no condition elsewhere.
void TestNumdiff()
{
    std::cout << "TestNumdiff\n";
    namespace nh = fd::nonhydro3d;
    const HexahedralElement elem(3, 2, true);
    const MeshCubeDom3D mesh(3, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    fd::AtmDynBndParams prm;
    prm.vel_bc[fd::kDomBndBtm] = "SLIP";
    prm.vel_bc[fd::kDomBndTop] = "NOSLIP";
    prm.thermal_bc[fd::kDomBndNorth] = "ADIABATIC";
    const fd::AtmDynBnd bnd(prm, mesh);
    const auto& lc = mesh.LocalMesh(0);
    const auto vm = lc.VMapM(), vp = lc.VMapP();
    const auto nrm = lc.normal_fn();
    const size_t nfptot = vm.extent(0), ne = vm.extent(1), nin = static_cast<size_t>(elem.Np()) * ne;

    enum Wall { kNone, kBtm, kTop, kNorth };
    const auto wall = [&](size_t p, size_t ke) {
        if (static_cast<size_t>(vp(p, ke)) < nin) return kNone;  // not a halo node
        const Real z = nrm(p, ke, 2), y = nrm(p, ke, 1);
        return z < -0.5 ? kBtm : (z > 0.5 ? kTop : (y > 0.5 ? kNorth : kNone));
    };
    const auto even_flag = bnd.InquireBoundFlag(0), odd_flag = bnd.InquireNumdiffOddFlag(0);
    bool ok = true;
    for (size_t ke = 0; ke < ne; ++ke) {
        for (size_t p = 0; p < nfptot; ++p) {
            const Wall w = wall(p, ke);
            ok = ok && even_flag[p + nfptot * ke] == (w == kBtm || w == kTop) &&
                 odd_flag[p + nfptot * ke] == (w == kBtm || w == kNorth);
        }
    }
    Check(ok, "InquireBoundFlag (SLIP, NOSLIP) and InquireNumdiffOddFlag (SLIP, ADIABATIC)");

    // For each wall, the factor of the halo value to the interior value; without a condition the halo
    // keeps the random value (kKeep).
    constexpr Real kKeep = 0.0;
    std::vector<MeshField3D> f, org;
    for (auto* l : {&f, &org}) {
        for (const char* n : {"a", "b", "c"}) l->emplace_back(n, "1", mesh);
        FillMomentum(*l);
    }
    const auto check = [&](const MeshField3D& a, const MeshField3D& a0, Real btm, Real top, Real north) {
        const Real *v = a.Local(0).val().data(), *v0 = a0.Local(0).val().data();
        bool good = true;
        for (size_t i = 0; i < nin; ++i) good = good && v[i] == v0[i];
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t p = 0; p < nfptot; ++p) {
                const size_t iP = static_cast<size_t>(vp(p, ke)), iM = static_cast<size_t>(vm(p, ke));
                if (iP < nin) continue;
                const Wall w = wall(p, ke);
                const Real c = w == kBtm ? btm : (w == kTop ? top : (w == kNorth ? north : kKeep));
                good = good && std::abs(v[iP] - (c == kKeep ? v0[iP] : c * v0[iM])) <= 1e-13;
            }
        }
        return good;
    };
    const struct {
        const char* name;
        int id;
        Real btm, top;       // even: the factors at the SLIP bottom and the NOSLIP top
        Real odd_btm[3];     // odd: the factors of (Gx, Gy, Gz) at the SLIP bottom
        Real odd_north[3];   // ... and at the ADIABATIC north
    } cases[] = {{"THERM", nh::kPrgVarTHERM, kKeep, kKeep, {kKeep, kKeep, kKeep}, {1, -1, 1}},
                 {"DDENS", nh::kPrgVarDDENS, kKeep, kKeep, {kKeep, kKeep, kKeep}, {1, -1, 1}},
                 {"MOMX", nh::kPrgVarMOMX, 1, -1, {kKeep, 1, -1}, {kKeep, kKeep, kKeep}},
                 {"MOMY", nh::kPrgVarMOMY, 1, -1, {1, kKeep, -1}, {kKeep, kKeep, kKeep}},
                 {"MOMZ", nh::kPrgVarMOMZ, -1, -1, {1, 1, kKeep}, {kKeep, kKeep, kKeep}}};
    for (const auto& c : cases) {
        FillMomentum(f);
        bnd.ApplyBCNumdiffEven(0, f[0].Local(0), c.id);
        f[0].UpdateHost();
        Check(check(f[0], org[0], c.btm, c.top, kKeep), std::string("ApplyBCNumdiffEven: ") + c.name);
        FillMomentum(f);
        bnd.ApplyBCNumdiffOdd(0, f[0].Local(0), f[1].Local(0), f[2].Local(0), c.id);
        bool good = true;
        for (size_t d = 0; d < 3; ++d) {
            f[d].UpdateHost();
            good = good && check(f[d], org[d], c.odd_btm[d], kKeep, c.odd_north[d]);
        }
        Check(good, std::string("ApplyBCNumdiffOdd: ") + c.name);
    }
    FillMomentum(f);
    bnd.CopyToWallHalo(0, f[0].Local(0));
    f[0].UpdateHost();
    Check(check(f[0], org[0], 1, 1, kKeep), "CopyToWallHalo");

    const MeshCubeDom3D other(3, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    MeshField3D g("g", "1", other);
    CheckThrows([&] { bnd.ApplyBCNumdiffEven(0, g.Local(0), nh::kPrgVarMOMX); }, "a field on another mesh throws");
}

//! The conditions of the turbulence: SLIP and FIXVAL at the bottom, NOSLIP and ADIABATIC at the top,
//! SLIP and ADIABATIC at the north, no condition elsewhere.
void TestTurbulence()
{
    std::cout << "TestTurbulence\n";
    const HexahedralElement elem(3, 2, true);
    const MeshCubeDom3D mesh(3, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const Real kT0 = 290.0, kR = 287.0, kCp = 1004.0;
    fd::AtmDynBndParams prm;
    prm.vel_bc[fd::kDomBndBtm] = "SLIP";
    prm.vel_bc[fd::kDomBndTop] = "NOSLIP";
    prm.vel_bc[fd::kDomBndNorth] = "SLIP";
    prm.thermal_bc[fd::kDomBndBtm] = "FIXVAL";
    prm.thermal_fixval[fd::kDomBndBtm] = kT0;
    prm.thermal_bc[fd::kDomBndTop] = "ADIABATIC";
    prm.thermal_bc[fd::kDomBndNorth] = "ADIABATIC";
    const fd::AtmDynBnd bnd(prm, mesh);
    const auto& lc = mesh.LocalMesh(0);
    const auto vm = lc.VMapM(), vp = lc.VMapP();
    const auto nrm = lc.normal_fn();
    const size_t nin = static_cast<size_t>(elem.Np() * lc.Ne());

    // f(iM, iP, normal) at the wall nodes of a boundary
    const auto each = [&](Real ny, Real nz, auto&& f) {
        for (size_t ke = 0; ke < vm.extent(1); ++ke) {
            for (size_t p = 0; p < vm.extent(0); ++p) {
                if (static_cast<size_t>(vp(p, ke)) < nin) continue;
                if (nrm(p, ke, 1) * ny + nrm(p, ke, 2) * nz < 0.5) continue;
                f(static_cast<size_t>(vm(p, ke)), static_cast<size_t>(vp(p, ke)));
            }
        }
    };

    std::vector<MeshField3D> v, w;
    for (const char* n : {"DDENS", "MOMX", "MOMY", "MOMZ", "PT", "PRES", "DENS_hyd", "Rtot", "CPtot"}) {
        v.emplace_back(n, "1", mesh);
    }
    for (int i = 0; i < 12; ++i) w.emplace_back("flux" + std::to_string(i), "1", mesh);
    FillMomentum(v);
    FillMomentum(w);
    const Real base[9] = {0.0, 0.0, 0.0, 0.0, 300.0, 1e5, 1.2, kR, kCp}, amp[9] = {1e-3, 1, 1, 1, 1, 50.0, 0, 0, 0};
    for (size_t i = 0; i < 9; ++i) {
        auto a = v[i].Local(0).val();
        for (size_t j = 0; j < a.size(); ++j) a.data()[j] = base[i] + amp[i] * a.data()[j];
        v[i].UpdateDevice();
    }
    const auto d = [](std::vector<MeshField3D>& f, size_t i) { return f[i].Local(0).val().data(); };
    const std::vector<Real> pt0(d(v, 4), d(v, 4) + v[4].Local(0).val().size());
    bnd.ApplyBCGradTbVars(0, {v[0].Local(0), v[1].Local(0), v[2].Local(0), v[3].Local(0), v[4].Local(0),
                              v[5].Local(0), v[6].Local(0), v[7].Local(0), v[8].Local(0)});
    for (auto& f : v) f.UpdateHost();
    Real err_t = 0.0, err_p = 0.0;
    bool mom = true, keep = true;
    each(0, -1, [&](size_t iM, size_t iP) {
        const Real p = d(v, 5)[iM], exner = std::pow(p / FElib::common::Const().PRE00, kR / kCp);
        const Real tM = p / (kR * (1.2 + d(v, 0)[iM])), rhoP = 1.2 + d(v, 0)[iP];
        err_t = std::max(err_t, std::abs(0.5 * (tM + d(v, 4)[iP] * exner) - kT0));
        err_p = std::max(err_p, std::abs(rhoP * kR * d(v, 4)[iP] * exner / p - 1.0));
        mom = mom && d(v, 1)[iP] == d(v, 1)[iM] && std::abs(d(v, 3)[iP] + d(v, 3)[iM]) <= 1e-13;
    });
    each(0, 1, [&](size_t iM, size_t iP) {
        for (size_t i = 1; i < 4; ++i) mom = mom && d(v, i)[iP] == -d(v, i)[iM];
        keep = keep && d(v, 4)[iP] == pt0[iP];
    });
    Check(err_t <= 1e-10 && err_p <= 1e-13, "ApplyBCGradTbVars: FIXVAL, the mean temperature at the wall, with PRES");
    Check(mom && keep, "ApplyBCGradTbVars: the momentum (SLIP, NOSLIP), and PT without FIXVAL is not changed");

    std::vector<std::vector<Real>> w0;
    for (size_t i = 0; i < 12; ++i) w0.emplace_back(d(w, i), d(w, i) + w[i].Local(0).val().size());
    std::array<FElib::data::LocalMeshField3D*, 9> T;
    for (size_t i = 0; i < 9; ++i) T[i] = &w[i].Local(0);
    bnd.ApplyBCGradTbStress(0, T, {&w[9].Local(0), &w[10].Local(0), &w[11].Local(0)});
    for (auto& f : w) f.UpdateHost();
    // the mean over both sides of component j (normal) of row i of the stress, or of the heat flux (i = 3)
    Real err_s = 0.0, err_h = 0.0;
    bool keep_s = true;
    const auto slip = [&](size_t j) {
        return [&, j](size_t iM, size_t iP) {
            for (size_t i = 0; i < 3; ++i) {
                const Real mean = 0.5 * (d(w, 3 * i + j)[iM] + d(w, 3 * i + j)[iP]);
                err_s = std::max(err_s, std::abs(mean - (i == j ? d(w, 3 * i + j)[iM] : 0.0)));
            }
        };
    };
    const auto heat = [&](size_t j) {
        return [&, j](size_t iM, size_t iP) { err_h = std::max(err_h, std::abs(d(w, 9 + j)[iM] + d(w, 9 + j)[iP])); };
    };
    each(0, -1, slip(2));
    each(1, 0, slip(1));
    each(0, 1, heat(2));
    each(1, 0, heat(1));
    each(0, 1, [&](size_t, size_t iP) {
        for (size_t i = 0; i < 9; ++i) keep_s = keep_s && d(w, i)[iP] == w0[i][iP];
    });
    each(0, -1, [&](size_t, size_t iP) {
        for (size_t i = 9; i < 12; ++i) keep_s = keep_s && d(w, i)[iP] == w0[i][iP];
    });
    Check(err_s <= 1e-13, "ApplyBCGradTbStress: SLIP, only the normal stress remains on the wall");
    Check(err_h <= 1e-13, "ApplyBCGradTbStress: ADIABATIC, no heat flux through the wall");
    Check(keep_s, "ApplyBCGradTbStress: the stress (NOSLIP) and the heat flux (FIXVAL) are not changed");
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    const HexahedralElement elem(2, 2, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 2, 2, 1, 1, 0);
    const fd::AtmDynBnd bnd(AllBC("SLIP"), mesh);
    MeshField3D a("a", "1", mesh), b("b", "1", mesh), c("c", "1", mesh);
    CheckThrows([&] { bnd.ApplyBCPrgVars(1, a.Local(0), b.Local(0), c.Local(0)); },
                "ApplyBCPrgVars: fields on another local mesh throw");
    CheckThrows([&] { bnd.ApplyBCPrgVars(0, a.Local(0), b.Local(1), c.Local(0)); },
                "ApplyBCPrgVars: a field on another local mesh throws");
    CheckThrows([&] { (void)bnd.VelBC(2); }, "VelBC: lcdomID out of range throws");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_dgm_bnd_cpp", argc, argv, [] {
        TestLists();
        TestSlip();
        TestNoslip();
        TestNumdiff();
        TestTurbulence();
        TestArgumentChecks();
    });
}
