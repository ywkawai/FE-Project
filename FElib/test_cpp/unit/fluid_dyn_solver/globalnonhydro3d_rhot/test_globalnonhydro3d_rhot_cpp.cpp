/*
 * @par Description
 * Unit test of the global nonhydrostatic 3D dynamical core with the RHOT schemes on the
 * cubed sphere (nonhydro3d::GlobalRhotHeve, GlobalRhotHevi and
 * AtmDynDGMDriverNonhydro3D on MeshCubedSphereDom3D), without the Fortran version (see
 * FElib/test_cpp/compare/global_nonhydro3d for the comparison with it):
 *  - an isothermal atmosphere in solid-body rotation, in balance with the pressure gradient, the
 *    Coriolis force and the metric terms, is an exact steady solution of the shallow-atmosphere
 *    equations: the tendencies converge to zero on each of the panels;
 *  - HEVI: the explicit tendencies plus the implicit ones with impl_fac = 0 are those of HEVE
 *    (with G13 and G23, and with GsqrtV /= 1 that jumps between the elements; except for the
 *    penalty terms of the momentum at the walls);
 *  - the driver: the steady state is kept, Gsqrt DDENS and Gsqrt DRHOT are conserved,
 *    and the division into tiles and processes does not change the results;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::common::ProcContext;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubedSphereDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr Real kZTop = 6000.0;
constexpr Real kT0 = 300.0;
constexpr Real kU0 = 40.0;

enum Prg { DDENS, MOMX, MOMY, MOMZ, THERM, kNumPrg };
enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd_ref, PRES, Rtot, CVtot, CPtot, kNumAux };
const char* const kPrgName[kNumPrg] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT"};

std::string Str(Real x)
{
    std::ostringstream s;
    s << x;
    return s.str();
}

struct Setup {
    int p = 3, NeG = 2, NeGZ = 2;
    int nlocal = 6;
    bool topo = false;
    bool perturb = false;  //< a warm bubble and a vertical motion
    //! > 0: G13 and G23 are multiplied by it, and GsqrtV = 1 + gsqrtv_amp * (variation in the
    //! elements and jumps between them) (artificial metrics)
    Real slope_fac = 0.0;
    Real gsqrtv_amp = 0.0;
};

//! The mesh and the fields, with the solid-body rotation.
struct Case {
    HexahedralElement elem;
    MeshCubedSphereDom3D mesh;
    ElementOperationTensorProd3D op;
    std::vector<MeshField3D> prg, aux, tp;
    MeshField2D coriolis;
    MPI_Comm comm;

    Case(const Setup& s, const ProcContext& proc)
        : elem(s.p, s.p, true),
          mesh(s.NeG, s.NeG, s.NeGZ, Const().RADIUS, 0.0, kZTop, elem, s.nlocal, proc.nprocs, proc.myrank),
          op(elem),
          coriolis("CORIOLIS", "1/s", mesh.Mesh2D()),
          comm(proc.comm)
    {
        const char* an[kNumAux] = {"PRES_hyd", "DENS_hyd", "THERM_hyd", "PRES_hyd_ref",
                                   "PRES",     "Rtot",     "CVtot",     "CPtot"};
        for (int i = 0; i < kNumPrg; ++i) prg.emplace_back(kPrgName[i], "1", mesh);
        for (int i = 0; i < kNumAux; ++i) aux.emplace_back(an[i], "1", mesh);
        for (int i = 0; i < 6; ++i) tp.emplace_back("tp" + std::to_string(i), "1", mesh);
        if (s.topo) SetTopography(s.slope_fac, s.gsqrtv_amp);
        Init(s.perturb);
    }

    fd::PrgVars Prg() { return {prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[THERM]}; }
    fd::AuxVars AuxV()
    {
        return {aux[PRES_hyd], aux[DENS_hyd], aux[THERM_hyd], aux[PRES_hyd_ref], aux[PRES], aux[Rtot], aux[CVtot],
                aux[CPtot]};
    }
    fd::PhyTends Tp() const { return {tp[0], tp[1], tp[2], tp[3], tp[4], tp[5]}; }

    void SetTopography(Real slope_fac, Real gsqrtv_amp)
    {
        const auto& mesh2 = mesh.MeshCubedSphere2D();
        MeshField2D topo("topo", "m", mesh2);
        for (int n = 0; n < mesh2.LocalMeshNum(); ++n) {
            const auto lon = mesh2.LocalMesh(n).lon(), lat = mesh2.LocalMesh(n).lat();
            const auto v = topo.Local(n).val();
            for (size_t ke = 0; ke < lon.extent(1); ++ke) {
                for (size_t q = 0; q < lon.extent(0); ++q) {
                    v(q, ke) = 400.0 * (1.0 + std::cos(lat(q, ke)) * std::sin(lon(q, ke)) * std::sin(lat(q, ke)));
                }
            }
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommCubedSphereDom2D comm2(comm, 1, 0, 0, mesh2);
        comm2.Put({&topo}, 0);
        comm2.Exchange();
        comm2.Get({&topo}, 0);
        topo.UpdateHost();
        MeshField3D gv("GsqrtV", "1", mesh), zlev("zlev", "m", mesh), g13("G13", "1", mesh), g23("G23", "1", mesh);
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            vc::GetMetric(g13.Local(n).val(), g23.Local(n).val(), zlev.Local(n).val(), gv.Local(n).val(),
                          topo.Local(n).val(), kZTop, vc::kTerrainFollowingID, mesh.LocalMesh(n), mesh2.LocalMesh(n));
            const auto v13 = g13.Local(n).val(), v23 = g23.Local(n).val(), v = gv.Local(n).val();
            for (size_t i = 0; slope_fac > 0.0 && i < v.size(); ++i) {
                v13.data()[i] *= slope_fac;
                v23.data()[i] *= slope_fac;
                const Real q = static_cast<Real>(i % v.extent(0)), ke = static_cast<Real>(i / v.extent(0));
                v.data()[i] = 1.0 + gsqrtv_amp * (std::sin(2.3 * ke + n) + 0.3 * std::sin(0.7 * q));
            }
        }
        // G13 and G23 in the lateral halo are not used by the dynamical core (nz = 0)
        FElib::data::MeshFieldCommCubedSphereDom3D comm3(comm, 4, 0, 0, mesh);
        for (auto* x : {&gv, &zlev, &g13, &g23}) x->UpdateDevice();
        comm3.Put({&gv, &zlev, &g13, &g23}, 0);
        comm3.Exchange();
        comm3.Get({&gv, &zlev, &g13, &g23}, 0);
        for (auto* x : {&gv, &zlev, &g13, &g23}) x->UpdateHost();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            mesh.SetGeometricWithVCoord(n, gv.Local(n).val(), zlev.Local(n).val(), g13.Local(n).val(),
                                        g23.Local(n).val());
        }
    }

    void Init(bool perturb)
    {
        const auto& c = Const();
        const Real rt = c.Rdry * kT0;
        // u^2 tan(lat) / a + 2 OHM sin(lat) u = - RT d(ln p) / (a d(lat)), u = kU0 cos(lat)
        const Real k = (kU0 * kU0 + 2.0 * c.OHM * c.RADIUS * kU0) / (2.0 * rt);
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const auto h2d = elem.IndexH2Dto3D();
            const auto lon = lc.lon2D(), lat = lc.lat2D();
            const auto z = lc.zlev();
            const FElib::common::CubedSphereCoordCnv cnv(lc.PanelID());
            const auto A = [&](int i) { return aux[static_cast<size_t>(i)].Local(n).val(); };
            const auto P = [&](int i) { return prg[static_cast<size_t>(i)].Local(n).val(); };
            const auto rhot = [&](Real pres) { return c.PRE00 / c.Rdry * std::pow(pres / c.PRE00, c.CVdry / c.CPdry); };
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                const size_t ke2 = static_cast<size_t>(lc.EMap3Dto2D()(ke));
                for (size_t q = 0; q < pos.extent(0); ++q) {
                    const size_t h = static_cast<size_t>(h2d(q));
                    const Real phi = lat(h, ke2), lam = lon(h, ke2);
                    const Real phyd = c.PRE00 * std::exp(-c.GRAV * z(q, ke) / rt);
                    const Real pres = phyd * std::exp(-k * std::sin(phi) * std::sin(phi));
                    const Real dens = pres / rt;
                    A(PRES_hyd)(q, ke) = phyd;
                    A(PRES_hyd_ref)(q, ke) = phyd;
                    A(DENS_hyd)(q, ke) = phyd / rt;
                    A(THERM_hyd)(q, ke) = rhot(phyd);
                    A(Rtot)(q, ke) = c.Rdry;
                    A(CVtot)(q, ke) = c.CVdry;
                    A(CPtot)(q, ke) = c.CPdry;
                    P(DDENS)(q, ke) = dens - phyd / rt;
                    P(THERM)(q, ke) = rhot(pres) - rhot(phyd);
                    const auto uv =
                        cnv.LonLat2CSVec(pos(q, ke, 0), pos(q, ke, 1), 1.0, {kU0 * std::cos(phi), 0.0}, phi);
                    P(MOMX)(q, ke) = dens * uv.v1;
                    P(MOMY)(q, ke) = dens * uv.v2;
                    if (perturb) {
                        const Real b = std::exp(3.0 * (std::cos(phi - 0.7) * std::cos(0.5 * (lam - 0.8)) - 1.0)) *
                                       std::sin(3.14159 * pos(q, ke, 2) / kZTop);
                        P(THERM)(q, ke) += 3.0 * dens * b;
                        P(MOMZ)(q, ke) = 2.0 * dens * b;
                    }
                }
            }
        }
        for (auto& f : prg) f.UpdateDevice();
        for (auto& f : aux) f.UpdateDevice();
    }

    //! sum of w J Gsqrt f over the domain.
    Real Integral(MeshField3D& f) const
    {
        f.UpdateHost();
        const auto w = elem.IntWeightLgl();
        Real s = 0.0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto J = lc.J();
            const auto g = lc.Gsqrt();
            const auto v = f.Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t q = 0; q < v.extent(0); ++q) s += w(q) * J(q, ke) * g(q, ke) * v(q, ke);
            }
        }
        MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_SUM, comm);
        return s;
    }
};

fd::DriverNonhydro3DParams Params(bool hevi, Real dt, bool filter = false)
{
    fd::DriverNonhydro3DParams p;
    p.eqs_type = hevi ? "GLOBALNONHYDRO3D_RHOT_HEVI" : "GLOBALNONHYDRO3D_RHOT_HEVE";
    p.tint_type = hevi ? "IMEX_ARK324" : "ERK_SSP_4s3o";
    p.dt = dt;
    p.modal_filter_flag = filter;
    p.mf_h = {2.0 / 3.0, 1.0, 16};
    p.mf_v = {2.0 / 3.0, 1.0, 16};
    for (const int b : {4, 5}) {  // bottom, top
        p.bnd.vel_bc[static_cast<size_t>(b)] = "SLIP";
        p.bnd.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
    }
    return p;
}

//! The tendencies of HEVE, or of HEVI (explicit + implicit with impl_fac = 0), of the state of c.
std::vector<MeshField3D> Tendencies(Case& c, bool hevi)
{
    FElib::data::MeshFieldCommCubedSphereDom3D comm_prg(c.comm, 3, 1, 0, c.mesh), comm_s(c.comm, 5, 0, 0, c.mesh);
    MeshField3D DPRES("DPRES", "Pa", c.mesh), gx("DPhydDx", "Pa/m", c.mesh), gy("DPhydDy", "Pa/m", c.mesh);
    comm_prg.Put({&c.prg[DDENS], &c.prg[THERM], &c.prg[MOMZ], &c.prg[MOMX], &c.prg[MOMY]}, 0);
    comm_prg.Exchange();
    comm_prg.Get({&c.prg[DDENS], &c.prg[THERM], &c.prg[MOMZ], &c.prg[MOMX], &c.prg[MOMY]}, 0);
    nh::CalcPressure(c.aux[PRES], DPRES, c.prg[DDENS], c.prg[MOMX], c.prg[MOMY], c.prg[MOMZ], c.prg[THERM],
                     c.aux[PRES_hyd], c.aux[DENS_hyd], c.aux[THERM_hyd], c.aux[Rtot], c.aux[CVtot], c.aux[CPtot],
                     false);
    comm_s.Put({&DPRES, &c.aux[PRES_hyd], &c.aux[DENS_hyd], &c.aux[THERM_hyd], &c.aux[PRES_hyd_ref]}, 0);
    comm_s.Exchange();
    comm_s.Get({&DPRES, &c.aux[PRES_hyd], &c.aux[DENS_hyd], &c.aux[THERM_hyd], &c.aux[PRES_hyd_ref]}, 0);
    const fd::AtmDynBnd bnd(Params(hevi, 1.0).bnd, c.mesh);
    nh::GlobalRhotHeve heve(c.mesh);
    nh::GlobalRhotHevi vi(c.mesh);

    std::vector<MeshField3D> dt, im;
    for (int i = 0; i < kNumPrg; ++i) {
        dt.emplace_back(std::string(kPrgName[i]) + "_dt", "1", c.mesh);
        im.emplace_back("im", "1", c.mesh);
    }
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto P = [&](int i) -> nh::LocalMeshField3D& { return c.prg[static_cast<size_t>(i)].Local(n); };
        const auto A = [&](int i) -> nh::LocalMeshField3D& { return c.aux[static_cast<size_t>(i)].Local(n); };
        const auto T = [&](int i) -> nh::LocalMeshField3D& { return c.tp[static_cast<size_t>(i)].Local(n); };
        const auto views = [&](std::vector<MeshField3D>& x) {
            const auto v = [&](int i) { return x[static_cast<size_t>(i)].Local(n).DeviceData().val; };
            return nh::TendViews{v(DDENS), v(MOMX), v(MOMY), v(MOMZ), v(THERM)};
        };
        bnd.ApplyBCPrgVars(n, P(MOMX), P(MOMY), P(MOMZ));
        nh::CalcPhydHGrad(gx.Local(n), gy.Local(n), A(PRES_hyd), A(PRES_hyd_ref));
        const auto call = [&](auto& s) {
            s.CalTend(views(dt),
                      {{P(DDENS), P(MOMX), P(MOMY), P(MOMZ), P(THERM)},
                       {A(DENS_hyd), A(PRES_hyd), A(THERM_hyd)},
                       DPRES.Local(n), gx.Local(n), gy.Local(n), A(Rtot), A(CPtot), c.coriolis.Local(n),
                       {T(0), T(1), T(2), T(3), T(4), T(5)}},
                      c.op);
        };
        if (!hevi) {
            call(heve);
            continue;
        }
        call(vi);
        const auto v = [&](int i) { return P(i).DeviceData().val; };
        vi.Implicit().Release();
        vi.Implicit().CalVi(views(im),
                            {{P(DDENS), P(MOMX), P(MOMY), P(MOMZ), P(THERM)},
                             {A(DENS_hyd), A(PRES_hyd), A(THERM_hyd)},
                             {v(DDENS), v(MOMX), v(MOMY), v(MOMZ), v(THERM)}, A(Rtot), A(CVtot), A(CPtot)},
                            0.0);
    }
    for (size_t i = 0; i < dt.size(); ++i) {
        dt[i].UpdateHost();
        im[i].UpdateHost();
        for (int n = 0; hevi && n < c.mesh.LocalMeshNum(); ++n) {
            const auto a = dt[i].Local(n).val(), b = im[i].Local(n).val();
            const size_t len = a.extent(0) * static_cast<size_t>(c.mesh.LocalMesh(n).Ne());
            for (size_t j = 0; j < len; ++j) a.data()[j] += b.data()[j];
        }
    }
    return dt;
}

//! max |f| over the interior of the local meshes on a panel (-1: all), this process.
Real MaxAbs(const MeshField3D& f, int panel = -1)
{
    Real m = 0.0;
    for (int n = 0; n < f.Mesh().LocalMeshNum(); ++n) {
        const auto& lc = f.Mesh().LocalMesh(n);
        if (panel >= 0 && lc.PanelID() != panel) continue;
        const auto v = f.Local(n).val();
        for (size_t i = 0; i < v.extent(0) * static_cast<size_t>(lc.Ne()); ++i) m = std::max(m, std::abs(v.data()[i]));
    }
    return m;
}

// ---------------------------------------------------------------------------

void TestSteadyState()
{
    std::cout << "TestSteadyState\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    const auto& c = Const();
    // the size of the terms in balance: the Coriolis force, and the others similarly
    const Real cor = 2.0 * c.OHM * kU0 * c.PRE00 / (c.Rdry * kT0) / c.RADIUS;
    const Real scale[kNumPrg] = {kU0 / c.RADIUS, cor, cor, c.GRAV, kT0 * kU0 / c.RADIUS};
    Case coarse(Setup{4, 6, 2}, self), fine(Setup{4, 12, 4}, self);
    const auto a = Tendencies(coarse, false), b = Tendencies(fine, false);
    for (int panel = 0; panel < 6; ++panel) {
        for (size_t v = 0; v < kNumPrg; ++v) {
            const Real ea = MaxAbs(a[v], panel) / scale[v], eb = MaxAbs(b[v], panel) / scale[v];
            const Real order = std::log2(ea / eb);
            // the order approaches p = 4 (3.4-3.6 from 3 to 6 elements)
            Check(eb < 1.0e-4 && order > 3.6,
                  "solid-body rotation, panel " + std::to_string(panel) + ": |d(" + kPrgName[v] + ")/dt| / scale = " +
                      Str(ea) + ", " + Str(eb) + " (order " + Str(order) + ")");
        }
    }
}

void TestHeviSplit(Real gsqrtv_amp)
{
    std::cout << "TestHeviSplit, amplitude of GsqrtV - 1: " << gsqrtv_amp << "\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    // The equality is algebraic: it holds for any G13, G23 and GsqrtV. The slopes of the order of
    // 1.0e-4 over the globe are enlarged.
    Case c(Setup{3, 2, 4, 6, true, true, 3000.0, gsqrtv_amp}, self);
    // jumps at the element boundaries, so that the penalty terms are not zero
    const Real amp[kNumPrg] = {1.0e-2, 5.0 / Const().RADIUS, 5.0 / Const().RADIUS, 1.0, 1.0};
    for (size_t v = 0; v < kNumPrg; ++v) {
        for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
            const auto x = c.prg[v].Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(c.mesh.LocalMesh(n).Ne()); ++ke) {
                const Real jump = amp[v] * std::sin(1.7 * static_cast<Real>(ke) + static_cast<Real>(v) + n);
                for (size_t q = 0; q < x.extent(0); ++q) x(q, ke) += jump;
            }
        }
        c.prg[v].UpdateDevice();
    }
    const auto a = Tendencies(c, false), b = Tendencies(c, true);
    for (size_t v = 0; v < kNumPrg; ++v) {
        // At the bottom and top boundaries, the penalty terms of the momentum differ: HEVE has the
        // jump to the reflected halo, and HEVI only that of the mass flux in MOMZ (as in Fortran).
        const bool skip_wall = v != DDENS && v != THERM;
        Real d = 0.0;
        for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
            const auto& lc = c.mesh.LocalMesh(n);
            const auto x = a[v].Local(n).val(), y = b[v].Local(n).val();
            const size_t ne2 = static_cast<size_t>(lc.Ne2D()), nez = static_cast<size_t>(lc.NeZ());
            for (size_t ke = skip_wall ? ne2 : 0; ke < ne2 * (skip_wall ? nez - 1 : nez); ++ke) {
                for (size_t q = 0; q < x.extent(0); ++q) d = std::max(d, std::abs(x(q, ke) - y(q, ke)));
            }
        }
        const Real r = d / MaxAbs(a[v]);
        Check(r < 1.0e-12, std::string("HEVI (explicit + implicit) = HEVE with G13 and G23: ") + kPrgName[v] +
                               (skip_wall ? " (inner layers)" : "") + ", rel. diff " + Str(r));
    }
}

void Run(Case& c, const ProcContext& proc, const fd::DriverNonhydro3DParams& p, int nstep)
{
    fd::AtmDynDGMDriverNonhydro3D drv(proc, c.mesh, &c.op, p);
    auto prg = c.Prg();
    auto aux = c.AuxV();
    drv.SetHydrostaticState(aux);
    for (int i = 0; i < nstep; ++i) drv.Update(prg, aux, c.Tp(), c.coriolis);
    for (auto& f : c.prg) f.UpdateHost();
}

void TestDriver()
{
    std::cout << "TestDriver\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    for (const bool hevi : {false, true}) {
        const std::string s = hevi ? "HEVI" : "HEVE";
        const Real dt = hevi ? 60.0 : 1.0;
        {
            Case c(Setup{4, 3, 2}, self), ref(Setup{4, 3, 2}, self);
            Run(c, self, Params(hevi, dt), 10);
            for (const int v : {DDENS, MOMX, MOMY}) {
                Real d = 0.0;
                const auto i = static_cast<size_t>(v);
                for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
                    const auto x = c.prg[i].Local(n).val(), y = ref.prg[i].Local(n).val();
                    for (size_t j = 0; j < x.extent(0) * static_cast<size_t>(c.mesh.LocalMesh(n).Ne()); ++j) {
                        d = std::max(d, std::abs(x.data()[j] - y.data()[j]));
                    }
                }
                const Real r = d / MaxAbs(ref.prg[i]);
                Check(r < 1.0e-2, s + ": the steady state is kept, " + kPrgName[v] + ": rel. change " + Str(r));
            }
        }
        Case c(Setup{3, 2, 3, 6, true, true}, self);
        const Real mass = c.Integral(c.aux[DENS_hyd]), heat = c.Integral(c.aux[THERM_hyd]);
        const Real d0 = c.Integral(c.prg[DDENS]), t0 = c.Integral(c.prg[THERM]);
        Run(c, self, Params(hevi, dt, true), 10);
        const Real dd = std::abs(c.Integral(c.prg[DDENS]) - d0) / mass,
                   dh = std::abs(c.Integral(c.prg[THERM]) - t0) / heat;
        Check(dd < 1.0e-13, s + ": Gsqrt DDENS is conserved over a topography, relative change " + Str(dd));
        Check(dh < 1.0e-13, s + ": Gsqrt DRHOT is conserved over a topography, relative change " + Str(dh));
    }
}

//! 24 tiles over the processes against 6 tiles on one process.
void TestDecomposition()
{
    std::cout << "TestDecomposition\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF), world = ProcContext::FromComm(MPI_COMM_WORLD);
    if (24 % world.nprocs != 0) return;
    using Key = std::array<long long, 4>;
    const auto key = [](const FElib::mesh::LocalMesh3D& lc, size_t ke) {
        const auto pos = lc.pos_en();
        return Key{lc.PanelID(), std::llround(pos(0, ke, 0) * 1e6), std::llround(pos(0, ke, 1) * 1e6),
                   std::llround(pos(0, ke, 2) * 1e3)};
    };
    for (const bool hevi : {false, true}) {
        Setup s{3, 4, 2, 6, true, true};
        Case a(s, self);
        s.nlocal = 24 / world.nprocs;
        Case b(s, world);
        const auto p = Params(hevi, hevi ? 60.0 : 1.0, true);
        Run(a, self, p, 3);
        Run(b, world, p, 3);
        std::map<Key, std::pair<int, size_t>> amap;
        for (int n = 0; n < a.mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(a.mesh.LocalMesh(n).Ne()); ++ke) {
                amap[key(a.mesh.LocalMesh(n), ke)] = {n, ke};
            }
        }
        Real worst = 0.0;
        bool found = amap.size() == 6 * 4 * 4 * 2;
        for (size_t v = 0; v < kNumPrg; ++v) {
            const Real scale = MaxAbs(a.prg[v]);
            for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
                const auto& lc = b.mesh.LocalMesh(n);
                const auto y = b.prg[v].Local(n).val();
                for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                    const auto it = amap.find(key(lc, ke));
                    if (it == amap.end()) {
                        found = false;
                        continue;
                    }
                    const auto x = a.prg[v].Local(it->second.first).val();
                    for (size_t q = 0; q < y.extent(0); ++q) {
                        worst = std::max(worst, std::abs(x(q, it->second.second) - y(q, ke)) / scale);
                    }
                }
            }
        }
        Check(found && worst < 1.0e-11, std::string(hevi ? "HEVI" : "HEVE") + ": 24 tiles on " +
                                            std::to_string(world.nprocs) + " process(es) vs 6 tiles, rel. diff " +
                                            Str(worst));
    }
}

void TestArgs()
{
    std::cout << "TestArgs\n";
    const ProcContext self = ProcContext::FromComm(MPI_COMM_SELF);
    Case c(Setup{2, 1, 1}, self);
    const auto make = [&](const std::string& eqs, const std::string& tint) {
        auto p = Params(false, 1.0);
        p.eqs_type = eqs;
        p.tint_type = tint;
        fd::AtmDynDGMDriverNonhydro3D d(self, c.mesh, &c.op, p);
    };
    make("GLOBALNONHYDRO3D_HEVE", "ERK_SSP_4s3o");
    make("GLOBALNONHYDRO3D_HEVI", "IMEX_ARK324");
    CheckThrows([&] { make("NONHYDRO3D_HEVE", "ERK_SSP_4s3o"); }, "a regional EQS_TYPE on the cubed sphere");
    CheckThrows([&] { make("GLOBALNONHYDRO3D_ETOT_HEVI", "IMEX_ARK324"); }, "EQS_TYPE GLOBALNONHYDRO3D_ETOT_HEVI");
    CheckThrows([&] { make("GLOBALNONHYDRO3D_HEVI", "ERK_SSP_4s3o"); }, "HEVI with an explicit scheme");
    CheckThrows(
        [&] {
            const FElib::mesh::MeshCubeDom3D box(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, false, c.elem, 1, 1,
                                                 1, 1, 0);
            fd::AtmDynDGMDriverNonhydro3D d(self, box, &c.op, Params(false, 1.0));
        },
        "a global EQS_TYPE on a regional mesh");

    // CalTend with the fields on a mesh other than that of the constructor
    Case other(Setup{2, 1, 1}, self);
    nh::GlobalRhotHeve heve(other.mesh);
    const auto f = [&](int i) -> nh::LocalMeshField3D& { return c.aux[static_cast<size_t>(i)].Local(0); };
    const auto v = c.prg[0].Local(0).DeviceData().val;
    CheckThrows([&] {
        heve.CalTend({v, v, v, v, v},
                     {{f(0), f(0), f(0), f(0), f(0)}, {f(0), f(0), f(0)}, f(0), f(0), f(0), f(0), f(0),
                      c.coriolis.Local(0), {f(0), f(0), f(0), f(0), f(0), f(0)}},
                     c.op);
    }, "CalTend with the fields on another mesh");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_globalnonhydro3d_rhot_cpp", argc, argv, [] {
        int nprocs = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
        if (nprocs == 1) {
            TestSteadyState();
            TestHeviSplit(0.0);
            TestHeviSplit(0.2);
            TestDriver();
            TestArgs();
        }
        TestDecomposition();
    });
}
