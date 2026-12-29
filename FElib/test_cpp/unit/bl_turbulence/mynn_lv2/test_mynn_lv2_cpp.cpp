/*
 * @par Description
 * Unit test of the MYNN Level 2 closure (bl_turbulence::AtmPhyBlDgmMynnLv2, FElib/src_cpp/bl_turbulence), without the
 * Fortran version:
 *  - the closure: Rf = Ri S_H / S_M (the definition of the flux Richardson number), the critical Richardson numbers,
 *    and the limits of the stability functions;
 *  - Couette-like states, whose gradients are exact: the balance of the turbulent kinetic energy
 *    Nu S2 - Kh N2 = q^3 / (B1 l) and Nu, Kh for the exact gradients, for both the element operations;
 *  - the same on the cubed sphere, where the momentum has the contravariant components: the shear of the wind in m/s;
 *  - the effect of the gradient of Rtot, and no turbulence without shear or with a strong stratification.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "bl_turbulence/scale_atm_phy_bl_dgm_mynn_lv2.hpp"
#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace bl = FElib::bl_turbulence;
using Real = double;
using std::size_t;

namespace {

std::string Str(Real v)
{
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << v;
    return os.str();
}

void TestClosure()
{
    const bl::MynnLv2Closure c;
    // B1 l^2 S_M^(3/2) (1 - Rf)^(1/2) S = (k z)^2 S in the neutral surface layer: S_M = B1^(-1/3)
    const auto n = c.Calc(0.0);
    Check(std::abs(n.Rf) < 1e-15, "neutral: Rf = 0");
    Check(std::abs(n.S_M * std::cbrt(24.0) - 1.0) < 0.02, "neutral: S_M = B1^(-1/3) " + Str(n.S_M));
    Check(std::abs(n.S_M / n.S_H - 0.74) < 0.01, "neutral: the Prandtl number 0.74 " + Str(n.S_M / n.S_H));

    Real err = 0.0, prev = 1.0e10;
    bool monotonic = true;
    for (int i = 0; i <= 200; ++i) {
        const Real Ri = -10.0 + 10.18 * i / 200.0;
        const auto s = c.Calc(Ri);
        err = std::max(err, std::abs(s.Rf * s.S_M - Ri * s.S_H) / s.S_H);
        monotonic = monotonic && s.S_H < prev && s.S_M > 0.0;
        prev = s.S_H;
    }
    Check(err < 1e-12, "Rf = Ri S_H / S_M " + Str(err));
    Check(monotonic, "S_H decreases with Ri");
    // the critical Ri for Rf = G1 / (G1 + G2) in Rf = Ri S_H / S_M
    Check(c.Calc(0.57).S_H > 1e-4 && c.Calc(0.57).S_M > 1e-4, "turbulence for Ri = 0.57");
    for (const Real Ri : {0.572, 1.0, 1.0e3}) {
        const auto s = c.Calc(Ri);
        Check(s.S_M >= 0.0 && s.S_H >= 0.0 && s.S_H < 1e-8 && s.S_M < 1e-8, "no turbulence for Ri = " + Str(Ri));
    }
    const auto u = c.Calc(-1.0e16);
    Check(std::isfinite(u.Rf) && u.S_H > 0.0 && std::isfinite(u.S_H) && std::isfinite(u.S_M) && u.S_M >= 0.0,
          "free convection");
}

struct Case {
    HexahedralElement elem{2, 4, true};
    MeshCubeDom3D mesh{4, 2, 3, 0.0, 400.0, 0.0, 200.0, 0.0, 900.0, true, true, false, elem, 2, 2, 1, 1, 0};
    MeshField3D DDENS{"DDENS", "1", mesh}, DENS_hyd{"DENS_hyd", "1", mesh}, MOMX{"MOMX", "1", mesh},
        MOMY{"MOMY", "1", mesh}, PT{"PT", "K", mesh}, Rtot{"Rtot", "1", mesh};
    MeshField3D Nu{"Nu", "m2/s", mesh}, Kh{"Kh", "m2/s", mesh}, TKE{"TKE", "m2/s2", mesh};

    template <typename F>
    void ForEach(F&& f) const
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) f(n, p, ke, lc.zlev()(p, ke));
            }
        }
    }

    //! The wind (a z, b z^2 / 1000), PT = 300 + c z and Rtot = 287 (1 + d z), with the density linear in z.
    template <typename Op>
    void Run(const Op& op, Real a, Real b, Real c, Real d)
    {
        ForEach([&](int n, size_t p, size_t ke, Real z) {
            const Real dens = 1.2 - 2.0e-4 * z;
            DENS_hyd.Local(n).val()(p, ke) = 0.7;
            DDENS.Local(n).val()(p, ke) = dens - 0.7;
            MOMX.Local(n).val()(p, ke) = dens * a * z;
            MOMY.Local(n).val()(p, ke) = dens * b * z * z * 1e-3;
            PT.Local(n).val()(p, ke) = 300.0 + c * z;
            Rtot.Local(n).val()(p, ke) = 287.0 * (1.0 + d * z);
        });
        const std::vector<FElib::data::MeshFieldBase*> f{&DDENS, &DENS_hyd, &MOMX, &MOMY, &PT, &Rtot};
        for (auto* x : {&DDENS, &DENS_hyd, &MOMX, &MOMY, &PT, &Rtot}) x->UpdateDevice();
        FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, 6, 0, 0, mesh);
        comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
        comm.Exchange();
        comm.Get(f, 0);
        bl::AtmPhyBlDgmMynnLv2 scheme(mesh, {});
        scheme.CalVViscDiffCoef(Nu, Kh, TKE, {DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot}, &op);
        for (auto* x : {&Nu, &Kh, &TKE}) x->UpdateHost();
    }
};

template <typename Op>
void TestCouette(const std::string& name)
{
    Case t;
    const Op op(t.elem);
    const Real a = 0.02, b = 0.03;
    for (const Real c : {-3.0e-3, 0.0, 1.0e-3}) {
        for (const Real d : {0.0, 1.0e-6}) {
            t.Run(op, a, b, c, d);
            Real err = 0.0, err_nu = 0.0, err_kh = 0.0, nu_max = 0.0, prod_max = 0.0;
            t.ForEach([&](int n, size_t p, size_t ke, Real z) {
                const Real nu = t.Nu.Local(n).val()(p, ke), kh = t.Kh.Local(n).val()(p, ke);
                const Real q = std::sqrt(2.0 * t.TKE.Local(n).val()(p, ke)), vz = 2.0e-3 * b * z;
                const Real S2 = a * a + vz * vz, N2 = Const().GRAV * (c / (300.0 + c * z) + d / (1.0 + d * z));
                const Real kz = Const().KARMAN * std::max(z, 300.0 / 5.0 * 0.5), l = kz * 100.0 / (kz + 100.0);
                const auto s = bl::MynnLv2Closure().Calc(N2 / S2);
                const Real prod = nu * S2 - kh * N2;
                err = std::max(err, std::abs(prod - q * q * q / (24.0 * l)));
                err_nu = std::max(err_nu, std::abs(nu - l * q * s.S_M));
                err_kh = std::max(err_kh, std::abs(kh - l * q * s.S_H));
                prod_max = std::max(prod_max, std::abs(prod));
                nu_max = std::max(nu_max, nu);
            });
            const std::string w = name + ", dPT/dz = " + Str(c) + ", dRtot/dz / Rtot = " + Str(d) + ": ";
            Check(prod_max > 0.0 && err < 1e-10 * prod_max, w + "the balance of TKE " + Str(err / prod_max));
            Check(nu_max > 0.1 && err_nu < 1e-10 * nu_max && err_kh < 1e-10 * nu_max, w + "Nu, Kh, max " + Str(nu_max));
        }
    }

    // Rtot: the same buoyancy as by PT
    const auto max_nu = [&] {
        Real m = 0.0;
        t.ForEach([&](int n, size_t p, size_t ke, Real) {
            m = std::max({m, t.Nu.Local(n).val()(p, ke), t.Kh.Local(n).val()(p, ke), t.TKE.Local(n).val()(p, ke)});
        });
        return m;
    };
    t.Run(op, 0.0, 0.0, 3.0e-3, 0.0);
    Check(max_nu() < 1e-6, name + ", no wind and stable: no turbulence " + Str(max_nu()));
    t.Run(op, 0.01, 0.0, 0.05, 0.0);
    Check(max_nu() < 1e-6, name + ", strongly stable: no turbulence " + Str(max_nu()));
    t.Run(op, 0.01, 0.0, 0.0, 0.05 / 300.0);
    Check(max_nu() < 1e-6, name + ", strongly stable by Rtot: no turbulence " + Str(max_nu()));
}

//! The neutral air on the sphere, with the eastward wind a z and the northward one b z: S^2 = a^2 + b^2 everywhere.
void TestSphere()
{
    const Real a = 0.02, b = -0.01;
    // p_h = 3 and an element per panel: no node at the poles
    const HexahedralElement elem(3, 4, true);
    const FElib::mesh::MeshCubedSphereDom3D mesh(1, 1, 3, Const().RADIUS, 0.0, 900.0, elem, 6, 1, 0);
    MeshField3D DDENS("DDENS", "1", mesh), DENS_hyd("DENS_hyd", "1", mesh), MOMX("MOMX", "1", mesh),
        MOMY("MOMY", "1", mesh), PT("PT", "K", mesh), Rtot("Rtot", "1", mesh);
    MeshField3D Nu("Nu", "m2/s", mesh), Kh("Kh", "m2/s", mesh), TKE("TKE", "m2/s2", mesh);
    const auto for_each = [&](auto&& f) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) f(n, p, ke, lc.zlev()(p, ke));
            }
        }
    };
    for_each([&](int n, size_t p, size_t ke, Real z) {
        const auto& lc = mesh.LocalMesh(n);
        const FElib::common::CubedSphereCoordCnv cnv(lc.PanelID());
        const Real dens = 1.2 - 2.0e-4 * z;
        const auto v = cnv.LonLat2CSVec(lc.pos_en()(p, ke, 0), lc.pos_en()(p, ke, 1), 1.0, {a * z, b * z});
        DENS_hyd.Local(n).val()(p, ke) = 0.7;
        DDENS.Local(n).val()(p, ke) = dens - 0.7;
        MOMX.Local(n).val()(p, ke) = dens * v.v1;
        MOMY.Local(n).val()(p, ke) = dens * v.v2;
        PT.Local(n).val()(p, ke) = 300.0;
        Rtot.Local(n).val()(p, ke) = 287.0;
    });
    const std::vector<FElib::data::MeshFieldBase*> f{&DDENS, &DENS_hyd, &MOMX, &MOMY, &PT, &Rtot};
    for (auto* x : {&DDENS, &DENS_hyd, &MOMX, &MOMY, &PT, &Rtot}) x->UpdateDevice();
    FElib::data::MeshFieldCommCubedSphereDom3D comm(MPI_COMM_SELF, 6, 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(f, 0);
    const FElib::element::ElementOperationTensorProd3D op(elem);
    bl::AtmPhyBlDgmMynnLv2(mesh, {}).CalVViscDiffCoef(Nu, Kh, TKE, {DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot}, &op);
    for (auto* x : {&Nu, &Kh}) x->UpdateHost();

    const auto s = bl::MynnLv2Closure().Calc(0.0);
    Real err = 0.0, nu_max = 0.0;
    for_each([&](int n, size_t p, size_t ke, Real z) {
        const Real kz = Const().KARMAN * std::max(z, 300.0 / 5.0 * 0.5), l = kz * 100.0 / (kz + 100.0);
        const Real lq = l * l * std::sqrt(24.0 * s.S_M * (a * a + b * b));
        err = std::max({err, std::abs(Nu.Local(n).val()(p, ke) - lq * s.S_M),
                        std::abs(Kh.Local(n).val()(p, ke) - lq * s.S_H)});
        nu_max = std::max(nu_max, lq * s.S_M);
    });
    Check(nu_max > 1.0 && err < 1e-9 * nu_max, "sphere: Nu, Kh " + Str(err / nu_max) + ", max " + Str(nu_max));
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_mynn_lv2_cpp", argc, argv, [] {
        TestClosure();
        TestCouette<FElib::element::ElementOperationTensorProd3D>("tensor product");
        TestCouette<FElib::element::ElementOperationGeneral>("general");
        TestSphere();
    });
}
