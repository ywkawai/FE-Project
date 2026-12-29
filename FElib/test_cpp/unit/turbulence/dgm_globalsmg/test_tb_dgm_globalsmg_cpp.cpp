/*
 * @par Description
 * Unit test of the Smagorinsky-type turbulence on the cubed sphere (turbulence::AtmPhyTbDGMDriver with
 * SMAGORINSKY_GLOBAL, FElib/src_cpp/turbulence), without the Fortran version (the comparison with it is
 * FElib/test_cpp/compare/turbulence):
 *  - a solid-body rotation around a tilted axis has no strain: in the neutral stratification, there is no turbulence;
 *  - with an unstable stratification and a small NU_MAX, the coefficients are constant, and the tendencies are those of
 *    the diffusion on the sphere. For a spherical harmonic Y of degree 2 and the radius a, Laplacian(Y) = -6 Y / a^2,
 *    and the divergence of the stress of the nondivergent wind k x grad(Y) is -4 / a^2 times it (0 for the solid-body
 *    rotation, whose degree is 1). The errors decrease by a factor of 10 or more with twice the elements;
 *  - the integrals of the tendencies of RHOT and the tracer are zero;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_driver.hpp"

using namespace FElib::test;
using FElib::common::CubedSphereCoordCnv;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubedSphereDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace tb = FElib::turbulence;
using Real = double;
using std::size_t;
using Vec3 = CubedSphereCoordCnv::Vec3;
//! A function of the unit vector to the point and the height.
using Func = std::function<Real(const Vec3&, Real)>;
using VecFunc = std::function<Vec3(const Vec3&)>;

namespace {

constexpr Real kA = 1.0e4, kZTop = 4.0e3;  // the radius and the depth
constexpr size_t kNeGZ = 4;

enum Var { kDDENS, kMOMZ, kTHERM, kPT, kPRES, kDENS_hyd, kRtot, kCPtot, kQ, kMOMX, kMOMY, kVarNum };

Vec3 Cross(const Vec3& a, const Vec3& b)
{
    return {a.v2 * b.v3 - a.v3 * b.v2, a.v3 * b.v1 - a.v1 * b.v3, a.v1 * b.v2 - a.v2 * b.v1};
}
Real Dot(const Vec3& a, const Vec3& b) { return a.v1 * b.v1 + a.v2 * b.v2 + a.v3 * b.v3; }

// a spherical harmonic of degree 2, n A n with a symmetric A of trace 0 and no symmetry with the panels
Vec3 MulA(const Vec3& n)
{
    return {0.5 * n.v1 + 0.3 * n.v2 - 0.4 * n.v3, 0.3 * n.v1 - 0.8 * n.v2 + 0.6 * n.v3,
            -0.4 * n.v1 + 0.6 * n.v2 + 0.3 * n.v3};
}
Real Y2(const Vec3& n) { return Dot(n, MulA(n)); }
//! k x grad(Y2) on the unit sphere.
Vec3 Wind2(const Vec3& n)
{
    const Vec3 w = Cross(n, MulA(n));
    return {2.0 * w.v1, 2.0 * w.v2, 2.0 * w.v3};
}

struct Case {
    HexahedralElement elem{7, 3, true};
    MeshCubedSphereDom3D mesh;
    FElib::element::ElementOperationTensorProd3D op{elem};
    fd::AtmDynBnd bnd;
    std::vector<MeshField3D> v, tend, aux, diag;
    tb::AtmPhyTbDGMDriver driver;

    static fd::AtmDynBndParams Bnd()
    {
        fd::AtmDynBndParams p;
        for (const int b : {fd::kDomBndBtm, fd::kDomBndTop}) {
            p.vel_bc[static_cast<size_t>(b)] = "SLIP";
            p.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
        }
        return p;
    }

    explicit Case(const tb::DriverTbParams& prm, int NeG = 3)
        : mesh(NeG, NeG, static_cast<int>(kNeGZ), kA, 0.0, kZTop, elem, 6, 1, 0),
          bnd(Bnd(), mesh),
          driver(FElib::common::ProcContext::FromComm(MPI_COMM_SELF), mesh, &op, bnd, prm, {{"Q", true, true}})
    {
        const auto make = [&](std::vector<MeshField3D>& l, int num, const std::string& name) {
            l.reserve(static_cast<size_t>(num));
            for (int i = 0; i < num; ++i) l.emplace_back(name + std::to_string(i), "1", mesh);
        };
        make(v, kVarNum, "v");
        make(tend, tb::kTbTendNum1 + 1, "t");
        make(aux, tb::kTbAuxNum, "a");
        make(diag, tb::kTbDiagNum, "d");
        const auto& c = FElib::common::Const();
        Set(v[kDENS_hyd], [](const Vec3&, Real) { return 1.0; });
        Set(v[kPRES], [&](const Vec3&, Real) { return c.PRE00; });
        Set(v[kCPtot], [&](const Vec3&, Real) { return c.CPdry; });
        Set(v[kRtot], [&](const Vec3&, Real) { return c.Rdry; });
        Set(v[kPT], [](const Vec3&, Real) { return 300.0; });
    }

    //! f(n, p, ke, the unit vector, z) for the nodes of the layers [kz0, kz1).
    template <typename F>
    void ForEach(F&& f, size_t kz0 = 0, size_t kz1 = kNeGZ) const
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const CubedSphereCoordCnv cnv(lc.PanelID());
            const size_t ne2 = static_cast<size_t>(lc.NeX() * lc.NeY());
            for (size_t ke = kz0 * ne2; ke < kz1 * ne2; ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) {
                    const Vec3 x = cnv.CS2CartPos(pos(p, ke, 0), pos(p, ke, 1), 1.0);
                    const Real r = std::sqrt(Dot(x, x));
                    f(n, p, ke, Vec3{x.v1 / r, x.v2 / r, x.v3 / r}, pos(p, ke, 2));
                }
            }
        }
    }
    void Set(MeshField3D& q, const Func& f)
    {
        ForEach([&](int n, size_t p, size_t ke, const Vec3& x, Real z) { q.Local(n).val()(p, ke) = f(x, z); });
        q.UpdateDevice();
    }
    //! The components along alpha and beta [rad/s] of a wind [m/s].
    FElib::common::Vec2 ToCS(int n, size_t p, size_t ke, const Vec3& w) const
    {
        const auto& lc = mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        return CubedSphereCoordCnv(lc.PanelID())
            .Cart2CSVec(pos(p, ke, 0), pos(p, ke, 1), kA / FElib::common::Const().RADIUS, w);
    }
    void SetWind(const VecFunc& f)
    {
        ForEach([&](int n, size_t p, size_t ke, const Vec3& x, Real) {
            const auto w = ToCS(n, p, ke, f(x));
            v[kMOMX].Local(n).val()(p, ke) = w.v1;
            v[kMOMY].Local(n).val()(p, ke) = w.v2;
        });
        v[kMOMX].UpdateDevice();
        v[kMOMY].UpdateDevice();
    }

    void Run()
    {
        std::vector<MeshField3D*> l;
        for (auto& f : v) l.push_back(&f);
        FElib::data::MeshFieldCommCubedSphereDom3D comm(MPI_COMM_SELF, kVarNum - 2, 1, 0, mesh);
        comm.Put(std::vector<const FElib::data::MeshFieldBase*>(l.begin(), l.end()), 0);
        comm.Exchange();
        comm.Get(std::vector<FElib::data::MeshFieldBase*>(l.begin(), l.end()), 0);
        tb::TbVars vars;
        for (size_t i = 0; i < aux.size(); ++i) vars.aux[i] = &aux[i];
        for (size_t i = 0; i < diag.size(); ++i) vars.diag[i] = &diag[i];
        std::vector<MeshField3D*> t;
        for (auto& f : tend) t.push_back(&f);
        driver.CalcTendency(t, vars,
                            {{v[kDDENS], v[kMOMX], v[kMOMY], v[kMOMZ], v[kTHERM]},
                             v[kPT], v[kPRES], v[kDENS_hyd], v[kRtot], v[kCPtot]},
                            {&v[kQ]});
        for (auto* s : {&tend, &aux, &diag}) {
            for (auto& f : *s) f.UpdateHost();
        }
    }
    //! The largest |q - f| in the layers that do not touch the walls.
    Real Error(const MeshField3D& q, const Func& f) const
    {
        Real e = 0.0;
        ForEach([&](int n, size_t p, size_t ke, const Vec3& x,
                    Real z) { e = std::max(e, std::abs(q.Local(n).val()(p, ke) - f(x, z))); }, 1, kNeGZ - 1);
        return e;
    }
    //! The largest error of the tendencies of MOMX and MOMY, multiplied by the radius, in the same layers.
    Real WindError(const VecFunc& f) const
    {
        Real e = 0.0;
        ForEach([&](int n, size_t p, size_t ke, const Vec3& x, Real) {
            const auto w = ToCS(n, p, ke, f(x));
            e = std::max({e, kA * std::abs(tend[tb::kMOMX_t].Local(n).val()(p, ke) - w.v1),
                          kA * std::abs(tend[tb::kMOMY_t].Local(n).val()(p, ke) - w.v2)});
        }, 1, kNeGZ - 1);
        return e;
    }
    //! |integral of q| / integral of |q|.
    Real RelIntegral(const MeshField3D& q) const
    {
        Real s = 0.0, a = 0.0;
        ForEach([&](int n, size_t p, size_t ke, const Vec3&, Real) {
            const auto& lc = mesh.LocalMesh(n);
            const Real x = elem.IntWeightLgl()(p) * lc.J()(p, ke) * lc.Gsqrt()(p, ke) * q.Local(n).val()(p, ke);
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

Vec3 Rotation(const Vec3& n) { return Cross({0.3, -0.5, 0.8}, n); }

void TestRotation()
{
    std::cout << "TestRotation\n";
    tb::DriverTbParams prm;
    prm.tb_type = "SMAGORINSKY_GLOBAL";
    Case c(prm);
    const Func zero = [](const Vec3&, Real) { return 0.0; };
    c.SetWind(Wind2);
    c.Run();
    const Real nu = c.Error(c.diag[tb::kNu], zero), t = c.WindError([](const Vec3&) { return Vec3{0.0, 0.0, 0.0}; });
    Check(nu > 1e-3 && t > 0.0, "a wind with a strain has turbulence");
    c.SetWind(Rotation);
    c.Run();
    CheckLE(c.Error(c.diag[tb::kNu], zero) / nu, 1e-5, "solid-body rotation: Nu / (Nu of the wind with a strain)");
    CheckLE(c.WindError([](const Vec3&) { return Vec3{0.0, 0.0, 0.0}; }) / t, 1e-8,
            "solid-body rotation: tendency / (that of the wind with a strain)");
}

//! The relative errors of the tendencies of (MOMX, MOMY), MOMZ, RHOT and the tracer with NeG elements.
std::array<Real, 4> TestDiffusion(int NeG)
{
    std::cout << "TestDiffusion, NeG = " << NeG << "\n";
    constexpr Real nu = 2.0;
    tb::DriverTbParams prm;
    prm.tb_type = "SMAGORINSKY_GLOBAL";
    prm.smg.nu_max = nu;
    prm.smg.consistent_tke = false;
    Case c(prm, NeG);
    c.Set(c.v[kPT], [](const Vec3& n, Real z) { return 300.0 - 0.01 * z + 2.0 * Y2(n); });
    c.Set(c.v[kQ], [](const Vec3& n, Real) { return 3.0 + Y2(n); });
    c.Set(c.v[kMOMZ], [](const Vec3& n, Real) { return 0.7 * Y2(n); });
    c.SetWind([](const Vec3& n) {
        const Vec3 a = Wind2(n), b = Rotation(n);
        return Vec3{a.v1 + b.v1, a.v2 + b.v2, a.v3 + b.v3};
    });
    c.Run();
    const Func cst = [](const Vec3&, Real) { return nu; };
    Check(c.Error(c.diag[tb::kNu], cst) == 0.0 && c.Error(c.diag[tb::kKh], cst) == 0.0, "Nu = Kh = NU_MAX");
    const Real r = nu / (kA * kA);
    const auto scalar_error = [&](int id, Real amp) {
        return c.Error(c.tend[static_cast<size_t>(id)], [&](const Vec3& n, Real) { return -6.0 * r * amp * Y2(n); }) /
               (6.0 * r * amp);
    };
    const Real wind_error = c.WindError([&](const Vec3& n) {
        const Vec3 a = Wind2(n);
        return Vec3{-4.0 * r * a.v1, -4.0 * r * a.v2, -4.0 * r * a.v3};
    });
    const std::array<Real, 4> err = {wind_error / (4.0 * r), scalar_error(tb::kMOMZ_t, 0.7),
                                     scalar_error(tb::kRHOT_t, 2.0), scalar_error(tb::kTbTendNum1, 1.0)};

    // fields whose integral is not zero by the symmetry
    c.Set(c.v[kPT], [](const Vec3& n, Real z) { return 300.0 - 0.01 * z + std::exp(n.v1 + z / kZTop); });
    c.Set(c.v[kQ], [](const Vec3& n, Real z) { return std::exp(n.v1 - 0.5 * n.v3 + z / kZTop); });
    c.Run();
    CheckLE(c.RelIntegral(c.tend[tb::kRHOT_t]), 1e-10, "relative integral of RHOT_t");
    CheckLE(c.RelIntegral(c.tend[tb::kTbTendNum1]), 1e-10, "relative integral of the tendency of the tracer");
    return err;
}

void TestConvergence()
{
    const auto e2 = TestDiffusion(2), e4 = TestDiffusion(4);
    const char* const name[] = {"MOMX_t and MOMY_t", "MOMZ_t", "RHOT_t", "the tendency of the tracer"};
    for (size_t i = 0; i < 4; ++i) {
        CheckLE(e4[i], i == 0 ? 1e-3 : 1e-4, std::string("NeG = 4: relative error of ") + name[i]);
        CheckLE(e4[i] / e2[i], 0.1, std::string("error with NeG = 4 / that with NeG = 2, ") + name[i]);
    }
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    tb::DriverTbParams prm;
    for (const char* type : {"DNS", "SMAGORINSKY"}) {
        prm.tb_type = type;
        CheckThrows([&] { Case c(prm); }, std::string(type) + " throws on the cubed sphere");
    }
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_tb_dgm_globalsmg_cpp", argc, argv, [] {
        TestRotation();
        TestConvergence();
        TestArgumentChecks();
    });
}
