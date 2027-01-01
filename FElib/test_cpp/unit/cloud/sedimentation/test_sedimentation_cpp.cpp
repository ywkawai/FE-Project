/*
 * @par Description
 * Unit test of Sedimentation (FElib/src_cpp/cloud) with one hydrometeor of the liquid water and one of the ice:
 *  - nothing changes without hydrometeors;
 *  - the mass and the energy which a column loses are those of the fluxes at the surface and the work of
 *    the gravity, and the density and the specific heats change with the hydrometeors;
 *  - with a long time step, the hydrometeors do not become negative, and their mass above the surface is conserved;
 *  - a smooth distribution falls with the terminal velocity;
 *  - the tendency of the momentum of a uniform wind is that of the mass.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "cloud/scale_atm_phy_cloud_dgm_sedimentation.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::test;
namespace cl = FElib::cloud;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using std::size_t;

namespace {

constexpr double kZtop = 8.0e3;
const auto kHydro = FElib::atmosphere::ExactHydrometeorTable();

//! |a - b| <= tol * scale, where scale is |b| if it is not given.
void CheckNear(double a, double b, double tol, const std::string& what, double scale = 0.0)
{
    if (scale == 0.0) scale = std::abs(b);
    std::ostringstream os;
    os << what << ": " << a << ", expected " << b << ", difference / scale " << std::abs(a - b) / scale;
    Check(std::abs(a - b) <= tol * scale, os.str());
}

struct Column {
    FElib::element::HexahedralElement elem{2, 5, true};
    FElib::mesh::MeshCubeDom3D mesh;
    std::vector<MeshField3D> f;  // DENS, CPtot, CVtot, RHOE, liquid, ice, TEMP, vterm (liquid), vterm (ice), FLX_hydro
    MeshField2D rain, snow, engi;
    cl::Sedimentation sed;

    explicit Column(int NeZ)
        : mesh(1, 1, NeZ, 0.0, 1.0, 0.0, 1.0, 0.0, kZtop, true, true, false, elem, 1, 1, 1, 1, 0),
          rain("rain", "", mesh.Mesh2D()),
          snow("snow", "", mesh.Mesh2D()),
          engi("engi", "", mesh.Mesh2D()),
          sed(mesh, kHydro, 1, 1)
    {
        for (int i = 0; i < 10; ++i) f.emplace_back("f" + std::to_string(i), "", mesh);
    }
    size_t Size() const { return static_cast<size_t>(elem.Np() * mesh.LocalMesh(0).Ne()); }
    double* Val(int i) { return f[static_cast<size_t>(i)].Local(0).val().data(); }
    double Z(size_t i) const { return mesh.LocalMesh(0).pos_en().data()[i + 2 * Size()]; }

    //! @param liq, ice functions of z: rho q.
    template <typename F, typename G>
    void Init(F liq, G ice, double w_liq, double w_ice)
    {
        for (size_t i = 0; i < Size(); ++i) {
            const double z = Z(i), temp = 300.0 - 6.0e-3 * z;
            Val(0)[i] = 1.1 * std::exp(-z / 9.0e3);
            Val(1)[i] = 1010.0;
            Val(2)[i] = 720.0;
            Val(3)[i] = Val(0)[i] * Val(2)[i] * temp;
            Val(4)[i] = liq(z);
            Val(5)[i] = ice(z);
            Val(6)[i] = temp;
            Val(7)[i] = w_liq;
            Val(8)[i] = w_ice;
            Val(9)[i] = 0.0;
        }
        for (auto& g : f) g.UpdateDevice();
        for (auto* g : {&rain, &snow, &engi}) {
            std::fill_n(g->Local(0).val().data(), g->Local(0).val().size(), 0.0);
            g->UpdateDevice();
        }
    }
    void Step(double dt, double weight = 1.0)
    {
        sed.Step({f[0], f[1], f[2], f[3], {&f[4], &f[5]}}, {f[9], rain, snow, engi}, f[6], {&f[7], &f[8]}, dt, weight);
        for (auto& g : f) g.UpdateHost();
        for (auto* g : {&rain, &snow, &engi}) g->UpdateHost();
    }
    //! The integral over the domain.
    double Integral(const double* a) const
    {
        const auto& lc = mesh.LocalMesh(0);
        double s = 0.0;
        for (size_t i = 0; i < Size(); ++i) {
            s += lc.J().data()[i] * elem.IntWeightLgl()(i % static_cast<size_t>(elem.Np())) * a[i];
        }
        return s;
    }
};

double Bell(double z, double zc) { return 2.0e-3 * std::exp(-std::pow((z - zc) / 1.0e3, 2)); }

void TestDry()
{
    Column c(4);
    c.Init([](double) { return 0.0; }, [](double) { return 0.0; }, -5.0, -1.0);
    std::vector<std::vector<double>> before;
    for (int i = 0; i < 6; ++i) before.emplace_back(c.Val(i), c.Val(i) + c.Size());
    c.Step(10.0);
    double err = 0.0;
    for (int i = 0; i < 6; ++i) {
        for (size_t k = 0; k < c.Size(); ++k) {
            const double b = before[static_cast<size_t>(i)][k];
            err = std::max(err, std::abs(c.Val(i)[k] - b) / std::max(1.0, std::abs(b)));
        }
    }
    Check(err < 1e-15 && c.rain.Local(0).val().data()[0] == 0.0 && c.engi.Local(0).val().data()[0] == 0.0,
          "nothing changes without hydrometeors");
}

void TestBudget()
{
    Column c(6);
    const double wl = -6.0, wi = -1.5, dt = 5.0;
    c.Init([](double z) { return 1.0e-3 + Bell(z, 1.0e3) - 1.0e-3 * z / kZtop; },
           [](double z) { return 5.0e-4 * (1.0 - z / kZtop); }, wl, wi);
    const double m0 = c.Integral(c.Val(0)), l0 = c.Integral(c.Val(4)), i0 = c.Integral(c.Val(5)),
                 e0 = c.Integral(c.Val(3));
    std::vector<double> cp0(c.Size()), old(c.Val(4), c.Val(4) + c.Size()), oldi(c.Val(5), c.Val(5) + c.Size());
    for (size_t i = 0; i < c.Size(); ++i) cp0[i] = c.Val(0)[i] * c.Val(1)[i];
    const double sfc_l = c.Val(4)[0], sfc_i = c.Val(5)[0];
    c.Step(dt);
    const double fl = c.rain.Local(0).val().data()[0], fi = c.snow.Local(0).val().data()[0];
    CheckNear(fl, wl * sfc_l, 0.1, "flux of the rain at the surface");
    CheckNear(fi, wi * sfc_i, 0.1, "flux of the snow at the surface");
    CheckNear(c.Integral(c.Val(4)) - l0, dt * fl, 1e-2, "mass of the liquid water");
    // rho q is 0 at the top, where only the numerical diffusion gives a flux
    const double top = c.Val(9)[c.Size() - 1];
    CheckNear(c.Integral(c.Val(4)) - l0 + c.Integral(c.Val(5)) - i0, dt * (fl + fi - top), 1e-10,
              "mass of the hydrometeors with the flux at the top");
    Check(std::abs(top) < 0.05 * std::abs(fl + fi), "the flux at the top is small");
    CheckNear(c.Integral(c.Val(0)) - m0, c.Integral(c.Val(4)) - l0 + c.Integral(c.Val(5)) - i0, 1e-14,
              "the density changes with the hydrometeors", m0);
    const double work = -FElib::common::Const().GRAV * c.Integral(c.Val(9));
    CheckNear(c.Integral(c.Val(3)) - e0, dt * (c.engi.Local(0).val().data()[0] + work), 1e-2, "energy of the column");
    double err = 0.0;
    for (size_t i = 0; i < c.Size(); ++i) {
        const double d = kHydro.CP_WATER * (c.Val(4)[i] - old[i]) + kHydro.CP_ICE * (c.Val(5)[i] - oldi[i]);
        err = std::max(err, std::abs(c.Val(0)[i] * c.Val(1)[i] - cp0[i] - d) / cp0[i]);
    }
    Check(err < 1e-14, "the specific heat changes with the hydrometeors");
}

void TestLimiter()
{
    Column c(8);
    // discontinuous, and only above the third element
    const auto box = [](double z) { return z > 3.05e3 && z < 5.0e3 ? 1.0e-3 : 0.0; };
    c.Init(box, box, -8.0, -2.0);
    const double l0 = c.Integral(c.Val(4)), i0 = c.Integral(c.Val(5));
    c.Step(300.0);
    double qmin = 0.0, qmax = 0.0;
    for (size_t i = 0; i < c.Size(); ++i) {
        qmin = std::min({qmin, c.Val(4)[i], c.Val(5)[i]});
        qmax = std::max({qmax, c.Val(4)[i], c.Val(5)[i]});
    }
    Check(qmin >= 0.0 && qmax > 0.0, "a long step: no negative values");
    CheckNear(c.Integral(c.Val(4)), l0, 1e-12, "a long step: mass of the liquid water");
    CheckNear(c.Integral(c.Val(5)), i0, 1e-12, "a long step: mass of the ice");
}

void TestFall()
{
    const double w = -5.0, time = 200.0, zc = 5.0e3;
    double err[2] = {};
    for (const int k : {0, 1}) {
        Column c(k == 0 ? 8 : 16);
        c.Init([=](double z) { return Bell(z, zc); }, [](double) { return 0.0; }, w, 0.0);
        const int nstep = k == 0 ? 100 : 400;
        for (int i = 0; i < nstep; ++i) c.Step(time / nstep, 1.0 / nstep);
        for (size_t i = 0; i < c.Size(); ++i) {
            err[k] = std::max(err[k], std::abs(c.Val(4)[i] - Bell(c.Z(i), zc + w * time)) / 2.0e-3);
        }
    }
    std::ostringstream os;
    os << "the distribution falls with the terminal velocity: errors " << err[0] << ", " << err[1];
    Check(err[1] < 0.1 && err[1] < 0.6 * err[0], os.str());
}

void TestMomentum()
{
    Column c(5);
    c.Init([](double z) { return 1.0e-3 + Bell(z, 3.0e3); }, [](double) { return 1.0e-4; }, -6.0, -1.0);
    MeshField3D dens0("DENS0", "", c.mesh), zero("ZERO", "", c.mesh), mom("MOM", "", c.mesh);
    MeshField3D t[3] = {{"x", "", c.mesh}, {"y", "", c.mesh}, {"z", "", c.mesh}};
    const double u = 7.0;
    for (size_t i = 0; i < c.Size(); ++i) {
        dens0.Local(0).val().data()[i] = c.Val(0)[i];
        mom.Local(0).val().data()[i] = u * c.Val(0)[i];
    }
    dens0.UpdateDevice();
    mom.UpdateDevice();
    c.Step(5.0);
    c.sed.CalcMomentumTendency({t[0], t[1], t[2]}, {mom, zero, zero}, dens0, c.f[9]);
    for (auto& g : t) g.UpdateHost();
    const double *const tx = t[0].Local(0).val().data(), *const flx = c.Val(9);
    // The fluxes at the bottom and the top are those in the element.
    CheckNear(c.Integral(tx), u * (flx[0] - flx[c.Size() - 1]), 1e-13, "momentum of a uniform wind",
              u * std::abs(flx[0]));
    double other = 0.0;
    for (size_t i = 0; i < c.Size(); ++i) {
        other = std::max({other, std::abs(t[1].Local(0).val().data()[i]), std::abs(t[2].Local(0).val().data()[i])});
    }
    Check(other == 0.0, "no tendency without momentum");
}

void TestErrors()
{
    Column c(2);
    const Column other(2);
    MeshField3D g("g", "", other.mesh);
    CheckThrows([&] { cl::Sedimentation(c.mesh, kHydro, -1, 1); }, "negative number of the hydrometeors");
    CheckThrows(
        [&] { c.sed.Step({c.f[0], c.f[1], c.f[2], c.f[3], {&c.f[4]}}, {c.f[9], c.rain, c.snow, c.engi}, c.f[6],
                         {&c.f[7], &c.f[8]}, 1.0, 1.0); },
        "too few hydrometeors");
    CheckThrows([&] { c.sed.CalcMomentumTendency({c.f[0], c.f[1], c.f[2]}, {c.f[4], c.f[5], c.f[6]}, c.f[3], g); },
                "a field on another mesh");
}

}  // namespace

int main()
{
    return RunTestMain("test_sedimentation_cpp", [] {
        TestDry();
        TestBudget();
        TestLimiter();
        TestFall();
        TestMomentum();
        TestErrors();
    });
}
