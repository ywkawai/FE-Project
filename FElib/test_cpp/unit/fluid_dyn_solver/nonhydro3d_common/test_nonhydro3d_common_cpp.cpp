/*
 * @par Description
 * Unit test of the common part of the nonhydrostatic 3D dynamical cores
 * (fluid_dyn_solver::nonhydro3d, FElib/src_cpp/fluid_dyn_solver/
 * scale_atm_dyn_dgm_nonhydro3d_common.*):
 *  - the information of the variables;
 *  - the thermodynamic conversions: the hydrostatic state is recovered
 *    (RHOT_hyd -> PRES), DRHOT -> EnTot -> PRES gives the PRES of DRHOT, and
 *    the values agree with the closed forms;
 *  - the tendencies of physical processes against the closed forms;
 *  - the horizontal gradient of the hydrostatic pressure for fields that the
 *    DG operators differentiate exactly: a quadratic on a flat box, and a
 *    linear function of (x, z) over a linear topography (terrain-following
 *    coordinate, mesh::meshutil_vcoord), and the face terms through an
 *    identity of the integral for a field that jumps across the elements.
 * The fields are filled on the host, copied to the device, processed there and
 * copied back; the halos are filled by the halo exchange (MPI_COMM_SELF).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
using Real = double;

namespace {

using Fn = std::function<Real(Real, Real, Real)>;  // f(x, y, z)

//! Fields named by the arguments, on mesh.
std::vector<MeshField3D> MakeFields(const MeshCubeDom3D& mesh, int n)
{
    std::vector<MeshField3D> f;
    f.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) f.emplace_back("f" + std::to_string(i), "1", mesh);
    return f;
}

//! Fills the interior of f with fn at the node positions (z: zlev of the mesh), then copies it to the device.
void Fill(MeshField3D& f, const Fn& fn)
{
    for (int n = 0; n < f.LocalMeshNum(); ++n) {
        const auto& lc = f.Local(n).Mesh();
        const auto pos = lc.pos_en();
        const auto zlev = lc.zlev();
        auto val = f.Local(n).val();
        for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (std::size_t p = 0; p < pos.extent(0); ++p) val(p, ke) = fn(pos(p, ke, 0), pos(p, ke, 1), zlev(p, ke));
        }
    }
    f.UpdateDevice();
}

//! Fills the halos of the fields (on the device) by the halo exchange.
void Exchange(const MeshCubeDom3D& mesh, const std::vector<MeshField3D*>& f)
{
    FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, static_cast<int>(f.size()), 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
}

//! Max over the interior nodes of |f - expected(x, y, z)| (f is copied to the host first).
Real MaxErr(MeshField3D& f, const Fn& expected)
{
    f.UpdateHost();
    Real err = 0.0;
    for (int n = 0; n < f.LocalMeshNum(); ++n) {
        const auto& lc = f.Local(n).Mesh();
        const auto pos = lc.pos_en();
        const auto zlev = lc.zlev();
        const auto val = f.Local(n).val();
        for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (std::size_t p = 0; p < pos.extent(0); ++p) {
                err = std::max(err, std::abs(val(p, ke) - expected(pos(p, ke, 0), pos(p, ke, 1), zlev(p, ke))));
            }
        }
    }
    return err;
}

//! A box of 2 local meshes (x direction), p_h = p_v = 2, not periodic.
struct Box {
    HexahedralElement elem{2, 2, true};
    MeshCubeDom3D mesh{4, 2, 3, 0.0, 4000.0, 0.0, 2000.0, 0.0, 3000.0, false, false, false, elem, 2, 2, 1, 1, 0};
};

void TestVarInfo()
{
    std::cout << "TestVarInfo\n";
    bool keys = true;
    for (int i = 0; i < nh::kPrgVarNum; ++i) keys = keys && nh::PrgVarInfo()[static_cast<std::size_t>(i)].keyID == i;
    for (int i = 0; i < nh::kAuxVarNum; ++i) keys = keys && nh::AuxVarInfo()[static_cast<std::size_t>(i)].keyID == i;
    for (int i = 0; i < nh::kPhyTendNum; ++i) keys = keys && nh::PhyTendInfo()[static_cast<std::size_t>(i)].keyID == i;
    Check(keys, "keyID = 0-based index");
    Check(nh::PrgVarInfo()[nh::kPrgVarDDENS].NAME == "DDENS" && nh::PrgVarInfo()[nh::kPrgVarTHERM].NAME == "THERM"
              && nh::PrgVarInfo()[nh::kPrgVarMOMY].NAME == "MOMY" && nh::PrgVarInfo()[nh::kPrgVarMOMZ].UNIT == "kg/m2/s",
          "prognostic variables");
    Check(nh::AuxVarInfo()[nh::kAuxVarPRESHYDRO_REF].NAME == "PRES_hyd_REF" && nh::AuxVarInfo()[nh::kAuxVarPT].UNIT == "K",
          "auxiliary variables");
    Check(nh::PhyTendInfo()[nh::kPhyTendRHOH].NAME == "RHOH_p" && nh::PhyTendInfo()[nh::kPhyTendRHOT].UNIT == "kg/m3.K/s",
          "tendencies of physical processes");
    Check(nh::kPrgVarDRHOT == nh::kPrgVarTHERM && nh::kPrgVarETOT == nh::kPrgVarTHERM && nh::kPrgVarNum == 5
              && nh::kPrgVarScalarNum + 2 * nh::kPrgVarHVecNum == nh::kPrgVarNum,
          "index constants");
}

// Hydrostatic state and the perturbation used below.
Real Phyd(Real, Real, Real z) { return 1.0e5 * std::exp(-z / 8000.0); }
Real Dhyd(Real, Real, Real z) { return 1.2 * std::exp(-z / 9000.0); }

void TestThermo()
{
    std::cout << "TestThermo\n";
    Box b;
    const auto c = FElib::common::Const();
    auto f = MakeFields(b.mesh, 14);
    MeshField3D &PRES = f[0], &DPRES = f[1], &DDENS = f[2], &MOMX = f[3], &MOMY = f[4], &MOMZ = f[5], &DRHOT = f[6];
    MeshField3D &PRES_hyd = f[7], &DENS_hyd = f[8], &THERM_hyd = f[9], &Rtot = f[10], &CVtot = f[11], &CPtot = f[12];
    MeshField3D& EnTot = f[13];
    const auto prg = [&](MeshField3D& THERM) { return fd::PrgVars{DDENS, MOMX, MOMY, MOMZ, THERM}; };
    const fd::AuxVars aux{PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd, PRES, Rtot, CVtot, CPtot};
    Fill(PRES_hyd, Phyd);
    Fill(DENS_hyd, Dhyd);
    Fill(Rtot, [&](Real, Real, Real) { return c.Rdry; });
    Fill(CVtot, [&](Real, Real, Real) { return c.CVdry; });
    Fill(CPtot, [&](Real, Real, Real) { return c.CPdry; });

    nh::CalcThermPhyd(THERM_hyd, PRES_hyd, DENS_hyd, false);
    const Fn rhot_hyd = [&](Real x, Real y, Real z) {
        return c.PRE00 / c.Rdry * std::pow(Phyd(x, y, z) / c.PRE00, c.CVdry / c.CPdry);
    };
    Check(MaxErr(THERM_hyd, rhot_hyd) < 1e-12, "CalcThermPhyd: RHOT_hyd = PRE00/Rdry (PRES_hyd/PRE00)^(CVdry/CPdry)");
    CheckThrows([&] { nh::CalcThermPhyd(THERM_hyd, PRES_hyd, DENS_hyd, true); }, "CalcThermPhyd: total energy");

    // DRHOT = 0: the hydrostatic pressure.
    Fill(DRHOT, [](Real, Real, Real) { return 0.0; });
    nh::CalcPressure(PRES, DPRES, prg(DRHOT), aux, false);
    Check(MaxErr(PRES, Phyd) < 1e-9, "DRHOT = 0: PRES = PRES_hyd");
    Check(MaxErr(DPRES, [](Real, Real, Real) { return 0.0; }) < 1e-9, "DRHOT = 0: DPRES = 0");

    // A perturbation: PRES against the closed form.
    const Fn drhot = [](Real x, Real y, Real z) { return 0.5 * std::sin(x / 700.0) * std::cos(y / 500.0) + z * 1e-5; };
    Fill(DRHOT, drhot);
    nh::CalcPressure(PRES, DPRES, prg(DRHOT), aux, false);
    const Fn pres = [&](Real x, Real y, Real z) {
        return c.PRE00 * std::pow(c.Rdry * (rhot_hyd(x, y, z) + drhot(x, y, z)) / c.PRE00, c.CPdry / c.CVdry);
    };
    Check(MaxErr(PRES, pres) < 1e-8, "DRHOT2PRES: PRES = PRE00 (Rtot RHOT/PRE00)^(CPtot/CVtot)");
    Check(MaxErr(DPRES, [&](Real x, Real y, Real z) { return pres(x, y, z) - Phyd(x, y, z); }) < 1e-8,
          "DRHOT2PRES: DPRES = PRES - PRES_hyd");

    // DRHOT -> EnTot -> PRES.
    const Fn ddens = [](Real x, Real, Real z) { return 0.01 * std::cos(x / 900.0) - z * 1e-6; };
    const Fn momx = [](Real x, Real y, Real) { return 10.0 + std::sin(x / 600.0 + y / 400.0); };
    const Fn momy = [](Real x, Real, Real z) { return -5.0 + z * 1e-3 + x * 1e-4; };
    const Fn momz = [](Real x, Real y, Real) { return 0.3 * std::cos(y / 300.0) * std::sin(x / 800.0); };
    Fill(DDENS, ddens);
    Fill(MOMX, momx);
    Fill(MOMY, momy);
    Fill(MOMZ, momz);
    for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
        nh::DRHOT2EnTot(EnTot.Local(n),
                        {DDENS.Local(n), MOMX.Local(n), MOMY.Local(n), MOMZ.Local(n), DRHOT.Local(n)},
                        {DENS_hyd.Local(n), PRES_hyd.Local(n), THERM_hyd.Local(n)},
                        {Rtot.Local(n), CVtot.Local(n), CPtot.Local(n)});
    }
    const Fn entot = [&](Real x, Real y, Real z) {
        const Real dens = Dhyd(x, y, z) + ddens(x, y, z);
        const Real kin = 0.5 * (std::pow(momx(x, y, z), 2) + std::pow(momy(x, y, z), 2) + std::pow(momz(x, y, z), 2)) / dens;
        return pres(x, y, z) * c.CVdry / c.Rdry + kin + c.GRAV * dens * z;
    };
    Check(MaxErr(EnTot, entot) < 1e-7, "DRHOT2EnTot: PRES CV/R + kinetic + GRAV DENS zlev (G_ij = identity)");
    nh::CalcPressure(PRES, DPRES, prg(EnTot), aux, true);
    Check(MaxErr(PRES, pres) < 1e-8, "EnTot2PRES recovers the PRES of DRHOT");

    // Errors.
    const MeshCubeDom3D other(4, 2, 3, 0.0, 4000.0, 0.0, 2000.0, 0.0, 3000.0, false, false, false, b.elem, 2, 2, 1, 1, 0);
    MeshField3D g("g", "1", other);
    MeshField3D h("h", "1", b.mesh, FElib::data::LocalMeshFieldType::kNodesFaceVal);
    CheckThrows([&] { nh::CalcRHOTHyd(g.Local(0), PRES_hyd.Local(0)); }, "fields on different local meshes");
    CheckThrows([&] { nh::CalcRHOTHyd(h.Local(0), PRES_hyd.Local(0)); }, "a kNodesFaceVal field");
}

void TestPhyTend()
{
    std::cout << "TestPhyTend\n";
    Box b;
    const auto c = FElib::common::Const();
    for (const bool entot : {false, true}) {
        auto f = MakeFields(b.mesh, 15);
        const Fn base[5] = {[](Real x, Real, Real) { return x * 1e-3; }, [](Real, Real y, Real) { return y * 1e-3; },
                            [](Real, Real, Real z) { return z * 1e-3; }, [](Real x, Real y, Real) { return x * y * 1e-7; },
                            [](Real x, Real, Real z) { return 1.0 + x * z * 1e-7; }};
        const Fn tp[6] = {[](Real x, Real, Real) { return std::sin(x); }, [](Real, Real y, Real) { return std::cos(y); },
                          [](Real x, Real y, Real) { return x - y; }, [](Real, Real, Real z) { return 2.0 * z; },
                          [](Real x, Real, Real) { return 0.1 * x; }, [](Real, Real y, Real z) { return 300.0 + y + z; }};
        for (int i = 0; i < 5; ++i) Fill(f[static_cast<std::size_t>(i)], base[i]);
        for (int i = 0; i < 6; ++i) Fill(f[static_cast<std::size_t>(5 + i)], tp[i]);
        const Fn dpres = [](Real x, Real, Real) { return 10.0 * std::sin(x / 500.0); };
        Fill(f[11], dpres);
        Fill(f[12], Phyd);
        Fill(f[13], [&](Real, Real, Real) { return c.Rdry; });
        Fill(f[14], [&](Real, Real, Real) { return c.CPdry; });
        for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
            auto L = [&](int i) -> FElib::data::LocalMeshField3D& { return f[static_cast<std::size_t>(i)].Local(n); };
            const nh::TendViews dt{L(0).DeviceVal(), L(1).DeviceVal(), L(2).DeviceVal(), L(3).DeviceVal(),
                                   L(4).DeviceVal()};
            const nh::PhyTendFields phytend{L(5), L(6), L(7), L(8), L(9), L(10)};
            (entot ? nh::AddPhyTendEnTot : nh::AddPhyTendRHOT)(dt, phytend, L(11), L(12), L(13), L(14));
            CheckThrows([&] { nh::AddPhyTendRHOT({}, phytend, L(11), L(12), L(13), L(14)); }, "empty tendency views");
        }
        Real err = 0.0;
        for (int i = 0; i < 4; ++i) {
            err = std::max(err, MaxErr(f[static_cast<std::size_t>(i)],
                                       [&](Real x, Real y, Real z) { return base[i](x, y, z) + tp[i](x, y, z); }));
        }
        const Fn therm = [&](Real x, Real y, Real z) {
            const Real exner = std::pow((Phyd(x, y, z) + dpres(x, y, z)) / c.PRE00, c.Rdry / c.CPdry);
            return entot ? base[4](x, y, z) + tp[5](x, y, z) + c.CPdry * exner * tp[4](x, y, z)
                         : base[4](x, y, z) + tp[4](x, y, z) + tp[5](x, y, z) / (c.CPdry * exner);
        };
        const Real et = MaxErr(f[4], therm);
        Check(err < 1e-12, std::string(entot ? "AddPhyTendEnTot" : "AddPhyTendRHOT") + ": DENS, MOMX, MOMY, MOMZ");
        Check(et < 1e-9, std::string(entot ? "AddPhyTendEnTot: EnTot_dt += RHOH_p + CPtot EXNER RHOT_tp"
                                           : "AddPhyTendRHOT: RHOT_dt += RHOT_tp + RHOH_p / (CPtot EXNER)"));
    }
}

//! DPhydDx, DPhydDy of PRES_hyd = PRES_hyd_ref + fn on mesh, against dfdx, dfdy.
template <typename ElemOp>
void CheckPhydHGrad(const std::string& name, MeshCubeDom3D& mesh, const ElemOp& op, const Fn& fn, const Fn& dfdx,
                    const Fn& dfdy, Real tol)
{
    auto f = MakeFields(mesh, 4);
    MeshField3D &DPhydDx = f[0], &DPhydDy = f[1], &PRES_hyd = f[2], &PRES_hyd_ref = f[3];
    const Fn ref = [](Real, Real, Real z) { return 1.0e5 - 10.0 * z; };
    Fill(PRES_hyd_ref, ref);
    Fill(PRES_hyd, [&](Real x, Real y, Real z) { return ref(x, y, z) + fn(x, y, z); });
    Exchange(mesh, {&PRES_hyd, &PRES_hyd_ref});
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        nh::CalcPhydHGrad(DPhydDx.Local(n), DPhydDy.Local(n), PRES_hyd.Local(n), PRES_hyd_ref.Local(n), op);
    }
    const Real ex = MaxErr(DPhydDx, dfdx), ey = MaxErr(DPhydDy, dfdy);
    Check(ex < tol, name + ": DPhydDx (err " + std::to_string(ex) + ")");
    Check(ey < tol, name + ": DPhydDy (err " + std::to_string(ey) + ")");
}

void TestPhydHGradFlat()
{
    std::cout << "TestPhydHGradFlat\n";
    Box b;
    const Real a = 1e-4, bb = 2e-4, cc = -3e-4;
    const ElementOperationTensorProd3D op(b.elem);
    CheckPhydHGrad("flat, quadratic", b.mesh, op, [=](Real x, Real y, Real z) { return a * x * x + bb * x * y + cc * x * z; },
                   [=](Real x, Real y, Real z) { return 2.0 * a * x + bb * y + cc * z; },
                   [=](Real x, Real, Real) { return bb * x; }, 1e-9);
}

//! A field constant in each element, f = 100 ix + 37 iy (element indices in x, y):
//! the face terms (central flux) give the whole gradient. With the LGL
//! quadrature of the lumped mass matrix, the DG gradient satisfies exactly
//! sum(w J DPhydDx) = integral over the boundary of f n_x (the jumps cancel in
//! pairs, the boundary faces see their own values): 100 (NeGX - 1) Ly Lz, and
//! 37 (NeGY - 1) Lx Lz for DPhydDy.
void TestPhydHGradJump()
{
    std::cout << "TestPhydHGradJump\n";
    Box b;
    const ElementOperationTensorProd3D op(b.elem);
    auto f = MakeFields(b.mesh, 4);
    MeshField3D &DPhydDx = f[0], &DPhydDy = f[1], &PRES_hyd = f[2], &PRES_hyd_ref = f[3];
    const Real dx = 1000.0, dy = 1000.0;  // element widths (4000 / 4, 2000 / 2)
    for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
        const auto pos = PRES_hyd.Local(n).Mesh().pos_en();
        auto val = PRES_hyd.Local(n).val();
        for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
            Real xc = 0.0, yc = 0.0;
            for (std::size_t p = 0; p < pos.extent(0); ++p) {
                xc += pos(p, ke, 0) / static_cast<Real>(pos.extent(0));
                yc += pos(p, ke, 1) / static_cast<Real>(pos.extent(0));
            }
            const Real v = 100.0 * std::floor(xc / dx) + 37.0 * std::floor(yc / dy);
            for (std::size_t p = 0; p < pos.extent(0); ++p) val(p, ke) = v;
        }
    }
    PRES_hyd.UpdateDevice();
    Fill(PRES_hyd_ref, [](Real, Real, Real) { return 0.0; });
    Exchange(b.mesh, {&PRES_hyd, &PRES_hyd_ref});
    for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
        nh::CalcPhydHGrad(DPhydDx.Local(n), DPhydDy.Local(n), PRES_hyd.Local(n), PRES_hyd_ref.Local(n), op);
    }
    DPhydDx.UpdateHost();
    DPhydDy.UpdateHost();
    Real ix = 0.0, iy = 0.0;
    const auto w = b.elem.IntWeightLgl();
    for (int n = 0; n < b.mesh.LocalMeshNum(); ++n) {
        const auto J = DPhydDx.Local(n).Mesh().J();
        const auto vx = DPhydDx.Local(n).val(), vy = DPhydDy.Local(n).val();
        for (std::size_t ke = 0; ke < J.extent(1); ++ke) {
            for (std::size_t p = 0; p < J.extent(0); ++p) {
                ix += w(p) * J(p, ke) * vx(p, ke);
                iy += w(p) * J(p, ke) * vy(p, ke);
            }
        }
    }
    const Real ex = 100.0 * 3 * 2000.0 * 3000.0, ey = 37.0 * 1 * 4000.0 * 3000.0;
    Check(std::abs(ix - ex) < 1e-9 * ex, "jump: sum(w J DPhydDx) = 100 (NeGX-1) Ly Lz");
    Check(std::abs(iy - ey) < 1e-9 * ey, "jump: sum(w J DPhydDy) = 37 (NeGY-1) Lx Lz");
}

void TestPhydHGradTerrain()
{
    std::cout << "TestPhydHGradTerrain\n";
    const HexahedralElement elem(2, 2, true);
    const Real zTop = 3000.0, a = 100.0, s = 0.05;
    MeshCubeDom3D mesh(4, 2, 3, 0.0, 4000.0, 0.0, 2000.0, 0.0, zTop, false, false, false, elem, 1, 1, 1, 1, 0);

    // Topography zs = a + s x, with its halo.
    MeshField2D topo("topo", "m", mesh.MeshRect2D());
    {
        const auto pos = mesh.MeshRect2D().LocalMesh(0).pos_en();
        auto val = topo.Local(0).val();
        for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (std::size_t p = 0; p < pos.extent(0); ++p) val(p, ke) = a + s * pos(p, ke, 0);
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
        comm.Put({&topo}, 0);
        comm.Exchange();
        comm.Get({&topo}, 0);
        topo.UpdateHost();
    }
    // Metrics, with their halos, set to the mesh.
    auto g = MakeFields(mesh, 4);
    MeshField3D &G13 = g[0], &G23 = g[1], &zlev = g[2], &GsqrtV = g[3];
    const auto& lc = mesh.LocalMesh(0);
    FElib::mesh::meshutil_vcoord::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(),
                                            GsqrtV.Local(0).val(), topo.Local(0).val(), zTop,
                                            FElib::mesh::meshutil_vcoord::kTerrainFollowingID, lc, *lc.LcMesh2D());
    for (auto& x : g) x.UpdateDevice();
    Exchange(mesh, {&G13, &G23, &zlev, &GsqrtV});
    for (auto& x : g) x.UpdateHost();
    mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(), G23.Local(0).val());

    // f = alpha x + beta z (z: actual height); its horizontal gradient at constant z is (alpha, 0).
    const Real alpha = 2e-3, beta = -11.0;
    const auto check = [&](const char* op_name, const auto& op) {
        CheckPhydHGrad(std::string("terrain, linear in (x, z), ") + op_name, mesh, op,
                       [=](Real x, Real, Real z) { return alpha * x + beta * z; },
                       [=](Real, Real, Real) { return alpha; }, [](Real, Real, Real) { return 0.0; }, 1e-9);
    };
    check("TensorProd3D", ElementOperationTensorProd3D(elem));
    check("General", ElementOperationGeneral(elem));
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_nonhydro3d_common_cpp", argc, argv, [] {
        TestVarInfo();
        TestThermo();
        TestPhyTend();
        TestPhydHGradFlat();
        TestPhydHGradJump();
        TestPhydHGradTerrain();
    });
}
