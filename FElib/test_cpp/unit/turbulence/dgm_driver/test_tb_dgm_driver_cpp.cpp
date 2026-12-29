/*
 * @par Description
 * Unit test of the sub-grid scale turbulence on the regional domain (turbulence::AtmPhyTbDGMDriver,
 * FElib/src_cpp/turbulence), without the Fortran version (the comparison with it is
 * FElib/test_cpp/compare/turbulence):
 *  - DNS: for sine waves in a flat box, periodic in x and y, with walls at the bottom and the top, the
 *    tendencies are those of the analytic diffusion, with SLIP and ADIABATIC, and NOSLIP and FIXVAL;
 *    with SLIP and ADIABATIC, the integrals of the tendencies are zero. A tracer that is not advected
 *    is not changed;
 *  - SMAGORINSKY: Nu, Kh and the stress of a linear shear in the neutral stratification, no
 *    turbulence in the strongly stable one, and the limit NU_MAX;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_driver.hpp"

using namespace FElib::test;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace tb = FElib::turbulence;
using Real = double;
using std::size_t;
using Func = std::function<Real(Real, Real, Real)>;

namespace {

const Real kPi = std::acos(-1.0);
constexpr Real kL = 1000.0;  // the size of the box

enum Var { kDDENS, kMOMX, kMOMY, kMOMZ, kTHERM, kPT, kPRES, kDENS_hyd, kRtot, kCPtot, kQ, kQ2, kVarNum };

//! The fields of a driver with two tracers, the second of which is not advected.
struct Case {
    HexahedralElement elem{7, 7, true};
    MeshCubeDom3D mesh{4, 4, 4, 0.0, kL, 0.0, kL, 0.0, kL, true, true, false, elem, 2, 2, 1, 1, 0};
    FElib::element::ElementOperationTensorProd3D op{elem};
    fd::AtmDynBnd bnd;
    std::vector<MeshField3D> v, tend, aux, diag;
    tb::AtmPhyTbDGMDriver driver;

    static fd::AtmDynBndParams Bnd(const std::string& vel, const std::string& thermal, Real temp)
    {
        fd::AtmDynBndParams p;
        for (const int b : {fd::kDomBndBtm, fd::kDomBndTop}) {
            p.vel_bc[static_cast<size_t>(b)] = vel;
            p.thermal_bc[static_cast<size_t>(b)] = thermal;
            p.thermal_fixval[static_cast<size_t>(b)] = temp;
        }
        return p;
    }

    Case(const tb::DriverTbParams& prm, const fd::AtmDynBndParams& b)
        : bnd(b, mesh), driver(FElib::common::ProcContext::FromComm(MPI_COMM_SELF), mesh, &op, bnd, prm,
                               {{"Q", true, true}, {"Q2", false, true}})
    {
        const auto make = [&](std::vector<MeshField3D>& l, int num, const std::string& name) {
            l.reserve(static_cast<size_t>(num));
            for (int i = 0; i < num; ++i) l.emplace_back(name + std::to_string(i), "1", mesh);
        };
        make(v, kVarNum, "v");
        make(tend, tb::kTbTendNum1 + 2, "t");
        make(aux, tb::kTbAuxNum, "a");
        make(diag, tb::kTbDiagNum, "d");
        const auto& c = FElib::common::Const();
        // the density 1 and PRES = PRE00, so that PT is the temperature (see also SetPT for Rtot)
        Set(v[kDENS_hyd], [](Real, Real, Real) { return 1.0; });
        Set(v[kPRES], [&](Real, Real, Real) { return c.PRE00; });
        Set(v[kCPtot], [&](Real, Real, Real) { return c.CPdry; });
        SetPT([](Real, Real, Real) { return 300.0; });
        Set(tend[tb::kTbTendNum1 + 1], [](Real, Real, Real) { return 7.0; });
    }

    template <typename F>
    void ForEach(F&& f) const
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) f(n, p, ke);
            }
        }
    }
    void Set(MeshField3D& q, const Func& f)
    {
        ForEach([&](int n, size_t p, size_t ke) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            q.Local(n).val()(p, ke) = f(pos(p, ke, 0), pos(p, ke, 1), pos(p, ke, 2));
        });
        q.UpdateDevice();
    }

    //! PT, with Rtot such that PRES = DENS Rtot PT.
    void SetPT(const Func& f)
    {
        Set(v[kPT], f);
        Set(v[kRtot], [&](Real x, Real y, Real z) { return FElib::common::Const().PRE00 / f(x, y, z); });
    }

    std::vector<MeshField3D*> Tend()
    {
        std::vector<MeshField3D*> l;
        for (auto& t : tend) l.push_back(&t);
        return l;
    }
    void Run()
    {
        std::vector<MeshField3D*> l;
        for (auto& f : v) l.push_back(&f);
        FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, kVarNum, 0, 0, mesh);
        comm.Put(std::vector<const FElib::data::MeshFieldBase*>(l.begin(), l.end()), 0);
        comm.Exchange();
        comm.Get(std::vector<FElib::data::MeshFieldBase*>(l.begin(), l.end()), 0);
        Calc(Tend());
        for (auto* s : {&tend, &aux, &diag}) {
            for (auto& f : *s) f.UpdateHost();
        }
    }
    void Calc(const std::vector<MeshField3D*>& t)
    {
        tb::TbVars vars;
        for (size_t i = 0; i < aux.size(); ++i) vars.aux[i] = &aux[i];
        for (size_t i = 0; i < diag.size(); ++i) vars.diag[i] = &diag[i];
        driver.CalcTendency(t, vars,
                            {{v[kDDENS], v[kMOMX], v[kMOMY], v[kMOMZ], v[kTHERM]},
                             v[kPT], v[kPRES], v[kDENS_hyd], v[kRtot], v[kCPtot]},
                            {&v[kQ], &v[kQ2]});
    }
    //! The largest |q - f| for the elements of the layers [kz0, kz1).
    Real Error(const MeshField3D& q, const Func& f, size_t kz0 = 0, size_t kz1 = 100) const
    {
        Real e = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const size_t kz = ke / static_cast<size_t>(lc.NeX() * lc.NeY());
            if (kz < kz0 || kz >= kz1) return;
            e = std::max(e, std::abs(q.Local(n).val()(p, ke) - f(pos(p, ke, 0), pos(p, ke, 1), pos(p, ke, 2))));
        });
        return e;
    }
    //! |integral of q| / integral of |q|.
    Real RelIntegral(const MeshField3D& q) const
    {
        Real s = 0.0, a = 0.0;
        ForEach([&](int n, size_t p, size_t ke) {
            const Real x = elem.IntWeightLgl()(p) * mesh.LocalMesh(n).J()(p, ke) * q.Local(n).val()(p, ke);
            s += x;
            a += std::abs(x);
        });
        return std::abs(s) / a;
    }
};

void CheckLE(Real v, Real tol, const std::string& what)
{
    std::ostringstream m;
    m << what << ": " << v << " (<= " << tol << ")";
    Check(v <= tol, m.str());
}

void TestDns(bool closed)
{
    const std::string name = closed ? "DNS, SLIP and ADIABATIC: " : "DNS, NOSLIP and FIXVAL: ";
    std::cout << "TestDns: " << name << "\n";
    tb::DriverTbParams prm;
    prm.tb_type = "DNS";
    prm.dns = {3.0, 5.0};
    Case c(prm, closed ? Case::Bnd("SLIP", "ADIABATIC", 0.0) : Case::Bnd("NOSLIP", "FIXVAL", 300.0));
    // the vertical structure: no gradient at the closed walls, and zero at the others
    const Real k = 2.0 * kPi / kL, m = kPi / kL;
    const auto wave = [&](Real x, Real z) { return std::sin(k * x) * (closed ? std::cos(m * z) : std::sin(m * z)); };
    const auto wall = [&](Real z) { return closed ? std::cos(m * z) : std::sin(m * z); };
    c.Set(c.v[kMOMX], [&](Real, Real y, Real z) { return std::sin(k * y) * wall(z); });
    c.Set(c.v[kMOMY], [&](Real x, Real, Real z) { return wave(x, z); });
    c.SetPT([&](Real x, Real, Real z) { return 300.0 + wave(x, z); });
    c.Set(c.v[kQ], [&](Real x, Real, Real z) { return 0.5 + std::sin(k * x) * std::cos(m * z); });
    c.Run();

    // the density is 1 except in the halo of the FIXVAL walls
    const Real s = k * k + m * m, tol = 1e-4;
    CheckLE(c.Error(c.tend[tb::kMOMX_t], [&](Real, Real y, Real z) { return -3.0 * s * std::sin(k * y) * wall(z); }) /
                (3.0 * s), tol, name + "relative error of MOMX_t");
    CheckLE(c.Error(c.tend[tb::kMOMY_t], [&](Real x, Real, Real z) { return -3.0 * s * wave(x, z); }) / (3.0 * s), tol,
            name + "relative error of MOMY_t");
    CheckLE(c.Error(c.tend[tb::kRHOT_t], [&](Real x, Real, Real z) { return -5.0 * s * wave(x, z); }) / (5.0 * s), tol,
            name + "relative error of RHOT_t");
    CheckLE(c.Error(c.tend[tb::kTbTendNum1],
                    [&](Real x, Real, Real z) { return -5.0 * s * std::sin(k * x) * std::cos(m * z); }) / (5.0 * s),
            tol, name + "relative error of the tendency of the tracer");
    Check(c.Error(c.tend[tb::kTbTendNum1 + 1], [](Real, Real, Real) { return 7.0; }) == 0.0,
          name + "a tracer that is not advected is not changed");
    Check(c.Error(c.diag[tb::kNu], [](Real, Real, Real) { return 3.0; }) == 0.0 &&
              c.Error(c.diag[tb::kKh], [](Real, Real, Real) { return 5.0; }) == 0.0 &&
              c.Error(c.diag[tb::kTKE], [](Real, Real, Real) { return 0.0; }) == 0.0,
          name + "Nu, Kh and TKE");
    if (!closed) return;
    // an asymmetric field, whose integral is not zero by the symmetry
    c.Set(c.v[kMOMX], [&](Real x, Real, Real z) { return std::exp(std::sin(k * x) + z / kL); });
    c.SetPT([&](Real x, Real, Real z) { return 300.0 + std::exp(std::sin(k * x) + z / kL); });
    c.Set(c.v[kQ], [&](Real x, Real, Real z) { return std::exp(std::sin(k * x) + z / kL); });
    c.Run();
    for (const size_t i : {size_t{tb::kMOMX_t}, size_t{tb::kRHOT_t}, size_t{tb::kTbTendNum1}}) {
        CheckLE(c.RelIntegral(c.tend[i]), 1e-11,
                name + "relative integral of tendency " + std::to_string(i));
    }
}

void TestSmagorinsky()
{
    std::cout << "TestSmagorinsky\n";
    constexpr Real kShear = 0.02;
    tb::DriverTbParams prm;
    Case c(prm, fd::AtmDynBndParams());
    c.Set(c.v[kMOMX], [&](Real, Real, Real z) { return kShear * z; });
    c.Run();
    // the layers that do not touch the walls
    Real err_nu = 0.0, err_kh = 0.0, err_t = 0.0, min_nu = 1e30, max_nu = 0.0;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto& lc = c.mesh.LocalMesh(n);
        const auto lambda = tb::CalcLambda(lc, prm.smg.Cs, prm.smg.filter_fac);
        const size_t np = static_cast<size_t>(c.elem.Np()), ne2 = static_cast<size_t>(lc.NeX() * lc.NeY());
        const auto lam = lambda.HostView<2>(np, static_cast<size_t>(lc.Ne()));
        for (size_t ke = ne2; ke < 3 * ne2; ++ke) {
            for (size_t p = 0; p < np; ++p) {
                const Real nu = lam(p, ke) * lam(p, ke) * kShear;
                min_nu = std::min(min_nu, nu);
                max_nu = std::max(max_nu, nu);
                err_nu = std::max(err_nu, std::abs(c.diag[tb::kNu].Local(n).val()(p, ke) / nu - 1.0));
                err_kh = std::max(err_kh, std::abs(c.diag[tb::kKh].Local(n).val()(p, ke) / nu * 0.7 - 1.0));
                err_t = std::max(err_t, std::abs(c.aux[tb::kT13].Local(n).val()(p, ke) / (nu * kShear) - 1.0));
                const Real iso = c.aux[tb::kT33].Local(n).val()(p, ke);
                const Real tke = c.diag[tb::kTKE].Local(n).val()(p, ke);
                err_t = std::max(err_t, std::abs(-1.5 * iso / tke - 1.0));
            }
        }
    }
    Check(min_nu > 0.0, "the mixing length is positive");
    CheckLE(err_nu, 1e-9, "neutral shear: relative error of Nu = lambda^2 |S|");
    CheckLE(err_kh, 1e-9, "neutral shear: relative error of Kh = Nu / 0.7");
    CheckLE(err_t, 1e-9, "neutral shear: relative error of T13 = Nu dU/dz and T33 = -2/3 TKE");

    // Ri = g / PT dPT/dz / S^2 = 0.33 / 4e-4 dPT/dz (0.04 K/m) >> 1/4
    c.SetPT([](Real, Real, Real z) { return 300.0 + 0.04 * z; });
    c.Run();
    const Func zero = [](Real, Real, Real) { return 0.0; };
    Check(c.Error(c.diag[tb::kNu], zero, 1, 3) == 0.0 && c.Error(c.diag[tb::kKh], zero, 1, 3) == 0.0 &&
              c.Error(c.diag[tb::kTKE], zero, 1, 3) == 0.0,
          "strongly stable: no turbulence");

    prm.smg.nu_max = 0.5 * min_nu;
    Case l(prm, fd::AtmDynBndParams());
    l.Set(l.v[kMOMX], [&](Real, Real, Real z) { return kShear * z; });
    l.Run();
    CheckLE(l.Error(l.diag[tb::kNu], [&](Real, Real, Real) { return prm.smg.nu_max; }, 1, 3) / max_nu, 1e-14, "NU_MAX");
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    tb::DriverTbParams prm;
    Case c(prm, fd::AtmDynBndParams());
    CheckThrows([&] { c.Calc({&c.tend[0]}); }, "a wrong number of tendencies throws");
    prm.tb_type = "SMAGORINSKY_GLOBAL";
    CheckThrows([&] { Case(prm, fd::AtmDynBndParams()); }, "SMAGORINSKY_GLOBAL throws on the box");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_tb_dgm_driver_cpp", argc, argv, [] {
        TestDns(true);
        TestDns(false);
        TestSmagorinsky();
        TestArgumentChecks();
    });
}
