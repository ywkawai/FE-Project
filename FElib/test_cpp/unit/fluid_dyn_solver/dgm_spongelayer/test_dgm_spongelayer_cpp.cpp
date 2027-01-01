/*
 * @par Description
 * Unit test of the sponge layer of the atmospheric dynamical cores
 * (fluid_dyn_solver::AtmDynSpongeLayer,
 * FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_spongelayer.*), without the Fortran
 * version (the comparison with it is case f of FElib/test_cpp/compare/nh3d_igw), on a
 * regional and a global mesh with two or more local meshes:
 *  - the coefficients are those of the formula, 0 below the height and 1/tau at the top;
 *  - the tendencies are -c MOM*, added to the values given, and those of the horizontal
 *    components and of the halo are not changed without the horizontal damping / at all;
 *  - the default damping time and the height by the number of the layer;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_spongelayer.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "utility/parallel_for.hpp"

using namespace FElib::test;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshBase3D;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshCubedSphereDom3D;
using FElib::fluid_dyn_solver::AtmDynSpongeLayer;
using FElib::fluid_dyn_solver::SpongeLayerParams;
using Real = double;
using std::size_t;

namespace {

constexpr Real kTop = 4000.0, kDt = 2.0;
// the boundaries of the elements in z (not uniform)
const std::vector<Real> kFZ{0.0, 500.0, 1500.0, 2500.0, 4000.0};

Real Formula(Real z, Real height, Real tau)
{
    return z > height ? 0.5 / tau * (1.0 - std::cos(std::acos(-1.0) * (z - height) / (kTop - height))) : 0.0;
}

void CheckLayer(const std::string& name, const MeshBase3D& mesh, const SpongeLayerParams& prm, Real tau, Real height)
{
    const AtmDynSpongeLayer sponge(mesh, prm, kDt);
    Check(sponge.Tau() == tau && std::abs(sponge.Height() - height) <= 1e-9, name + ": tau and height");

    std::vector<MeshField3D> mom, tend;
    mom.reserve(3);
    tend.reserve(3);
    for (const char* v : {"MOMX", "MOMY", "MOMZ"}) {
        mom.emplace_back(v, "kg/m2/s", mesh);
        tend.emplace_back(std::string(v) + "_dt", "kg/m2/s2", mesh);
    }
    const auto value = [](int iv, size_t p, size_t ke) {
        return 1.0 + iv + 0.01 * static_cast<Real>((7 * p + 3 * ke) % 101);
    };
    const auto before = [](int iv, size_t p, size_t ke) { return 1e-3 * (iv + 1) * static_cast<Real>((p + ke) % 5); };

    Real err_c = 0.0, err_t = 0.0, max_c = 0.0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lc = mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const size_t np = pos.extent(0), ne = static_cast<size_t>(lc.Ne()), ke0 = sponge.FirstElem(n);
        for (int iv = 0; iv < 3; ++iv) {
            auto q = mom[iv].Local(n).val(), t = tend[iv].Local(n).val();
            for (size_t ke = 0; ke < q.extent(1); ++ke) {
                for (size_t p = 0; p < np; ++p) {
                    q(p, ke) = value(iv, p, ke);
                    t(p, ke) = before(iv, p, ke);
                }
            }
            mom[iv].UpdateDevice();
            tend[iv].UpdateDevice();
        }
        const auto &MOMX = mom[0].Local(n), &MOMY = mom[1].Local(n), &MOMZ = mom[2].Local(n);
        FElib::fluid_dyn_solver::nonhydro3d::TendViews dt;  // DENS_dt and RHOT_dt are not used
        dt.MOMX_dt = tend[0].Local(n).DeviceVal();
        dt.MOMY_dt = tend[1].Local(n).DeviceVal();
        dt.MOMZ_dt = tend[2].Local(n).DeviceVal();
        sponge.AddTend(n, dt, {MOMX /*DDENS: not used*/, MOMX, MOMY, MOMZ, MOMX /*DRHOT: not used*/});
        FElib::utility::Fence();
        for (auto& t : tend) t.UpdateHost();

        const auto c = sponge.Coef(n);
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t p = 0; p < np; ++p) {
                const Real ref = Formula(pos(p, ke, 2), height, tau);
                err_c = std::max(err_c, std::abs((ke >= ke0 ? c(p, ke - ke0) : 0.0) - ref) * tau);
                max_c = std::max(max_c, ref * tau);
            }
        }
        for (int iv = 0; iv < 3; ++iv) {
            const auto t = tend[iv].Local(n).val();
            for (size_t ke = 0; ke < t.extent(1); ++ke) {
                for (size_t p = 0; p < np; ++p) {
                    const bool damped = ke < ne && (iv == 2 || prm.hveldamp);
                    const Real ref = damped ? Formula(pos(p, ke, 2), height, tau) * value(iv, p, ke) : 0.0;
                    err_t = std::max(err_t, std::abs(t(p, ke) - (before(iv, p, ke) - ref)));
                }
            }
        }
    }
    std::ostringstream m;
    m << name << ": error of c tau " << err_c << ", of the tendencies " << err_t;
    Check(err_c <= 1e-12 && err_t <= 1e-12, m.str());
    if (height < kTop) Check(std::abs(max_c - 1.0) <= 1e-12, name + ": c = 1/tau at the top");
}

void TestMesh(const std::string& name, const MeshBase3D& mesh)
{
    std::cout << "TestMesh: " << name << "\n";
    // the height is inside an element
    CheckLayer(name + ", MOMZ only", mesh, {50.0, 1900.0, -1, false}, 50.0, 1900.0);
    CheckLayer(name + ", horizontal damping", mesh, {50.0, 1900.0, -1, true}, 50.0, 1900.0);
    CheckLayer(name + ", by the layer, default tau", mesh, {-1.0, -1.0, 3, true}, 10.0 * kDt, kFZ[2]);
    CheckLayer(name + ", whole column", mesh, {kDt, -1.0, 1, false}, kDt, 0.0);
    CheckLayer(name + ", height above the top", mesh, {50.0, 5000.0, -1, true}, 50.0, 5000.0);
    CheckLayer(name + ", height at the top", mesh, {50.0, kTop, -1, true}, 50.0, kTop);
}

void TestArgumentChecks(const MeshBase3D& mesh, const MeshBase3D& other)
{
    std::cout << "TestArgumentChecks\n";
    CheckThrows([&] { AtmDynSpongeLayer(mesh, {50.0, -1.0, 5, false}, kDt); }, "SL_WDAMP_LAYER > NeGZ throws");
    CheckThrows([&] { AtmDynSpongeLayer(mesh, {0.5 * kDt, 1e3, -1, false}, kDt); }, "SL_WDAMP_TAU < dt throws");
    const AtmDynSpongeLayer sponge(mesh, {50.0, 1e3, -1, false}, kDt);
    MeshField3D q("q", "1", mesh), t("t", "1", mesh), qo("qo", "1", other);
    const auto dt = t.Local(0).DeviceData().val;
    const auto& q0 = q.Local(0);
    CheckThrows([&] { sponge.AddTend(0, {dt, dt, dt, dt, dt}, {q0, q0, q0, qo.Local(0), q0}); },
                "a field on another mesh throws");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_dgm_spongelayer_cpp", argc, argv, [] {
        const HexahedralElement elem(3, 4, true);
        const MeshCubeDom3D box(4, 2, 4, 0.0, 4e3, 0.0, 2e3, 0.0, kTop, true, true, false, elem, 2, 2, 1, 1, 0, kFZ);
        const MeshCubedSphereDom3D shell(2, 2, 4, 6.37122e6, 0.0, kTop, elem, 6, 1, 0, kFZ);
        TestMesh("regional", box);
        TestMesh("global", shell);
        TestArgumentChecks(box, shell);
    });
}
