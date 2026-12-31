/*
 * @par Description
 * Unit test of the surface fluxes (surface::SfConstFlux, SfSimpleFlux and AtmPhySfDGMDriver,
 * FElib/src_cpp/surface), without the Fortran version:
 *  - the fluxes at a node are those calculated by hand, with the limits of the wind speed and the bulk
 *    coefficient, the constant friction velocity (also in the calm) and the diurnal modulation;
 *  - the driver takes the wind at the second node from the surface, and the density and the temperature
 *    at the surface;
 *  - in each vertical line of the elements at the surface, the integral of the tendency is the flux; the
 *    tendencies are added to the present values, and those of the elements above are not changed;
 *  - the water vapor flux: the vertical integrals of the tendencies of the density and QV are the flux, and
 *    with the tendencies the internal energy rho CVtot TEMP increases by CV_VAPOR SFC_TEMP per unit mass of
 *    the vapor at each node, for the pressure calculated from RHOT;
 *  - these integrals are also the fluxes over a topography, where the depth of the elements changes;
 *  - on the cubed sphere, for a wind given by its eastward and northward components, the momentum flux
 *    is that calculated by hand for them, and so is the sensible heat flux;
 *  - SfSimpleFlux2D gives the fluxes of the driver for the same state, on the plane and the cubed sphere, and the
 *    vertical wind contributes to the wind speed;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "surface/scale_atm_phy_sf_dgm_driver.hpp"
#include "surface/scale_atm_phy_sf_simple_2d.hpp"

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace sf = FElib::surface;
using Real = double;
using std::size_t;

namespace {

const auto kHydro = FElib::atmosphere::ExactHydrometeorTable();

std::string Str(Real v)
{
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << v;
    return os.str();
}

void CheckFlux(const sf::SfNodeFlux& f, Real MU, Real MV, Real SH, const std::string& name)
{
    const auto err = [](Real a, Real b) { return std::abs(a - b) / std::max(std::abs(b), 1e-10); };
    const Real e = std::max({err(f.MU, MU), err(f.MV, MV), err(f.SH, SH)});
    Check(e <= 1e-12, name + ": max relative error " + Str(e));  // also false for NaN
}

void TestFlux()
{
    const sf::SfNodeState s{3.0, 4.0, 300.0, 1.2, 302.0, 0.01, 1.0e5};
    sf::SfConstParams p;
    p.SH = 200.0;
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)(s), -0.0198, -0.0264, 200.0, "CONST: constant bulk coefficient");
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)({200.0, 0.0, 300.0, 1.2, 300.0, 0.0, 1.0e5}), -26.4, 0.0, 200.0,
              "CONST: upper limit of the wind speed");
    p.U_min = 10.0;
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)(s), -0.0396, -0.0528, 200.0, "CONST: lower limit of the wind speed");
    p.U_min = 0.0;
    p.flg_sh_diurnal = true;
    CheckFlux(sf::SfConstFlux(p, kHydro, 7200.0)(s), -0.0198, -0.0264, 100.0, "CONST: diurnal modulation");
    p.flg_sh_diurnal = false;

    p.flg_mom_flux = 1;
    p.ustar = 0.2;
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)(s), -0.0288, -0.0384, 200.0, "CONST: constant friction velocity");
    p.ustar = 0.25;
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)({100.0, 0.0, 300.0, 1.2, 300.0, 0.0, 1.0e5}), -0.12, 0.0, 200.0,
              "CONST: constant friction velocity: lower limit of the coefficient");
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)({4.0, 0.0, 300.0, 1.2, 300.0, 0.0, 1.0e5}), -0.048, 0.0, 200.0,
              "CONST: constant friction velocity: upper limit of the coefficient");
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)({0.3, 0.0, 300.0, 1.2, 300.0, 0.0, 1.0e5}), -2.7e-4, 0.0, 200.0,
              "CONST: constant friction velocity: weak wind");
    CheckFlux(sf::SfConstFlux(p, kHydro, 0.0)({0.0, 0.0, 300.0, 1.2, 300.0, 0.0, 1.0e5}), 0.0, 0.0, 200.0,
              "CONST: constant friction velocity: calm");

    sf::SfSimpleParams sp;
    sp.Ce = 0.002;
    sp.beta = 0.5;
    const FElib::atmosphere::Saturation sat(kHydro.Type());
    const sf::SfNodeFlux f = sf::SfSimpleFlux(sp, kHydro, sat)(s);
    CheckFlux(f, -0.0198, -0.0264, 0.0528 * FElib::common::Const().CPdry, "SIMPLE");
    const Real lhv = kHydro.CalcLHV(302.0), qv = 0.002 * 6.0 * 0.5 * (sat.Pres2QsatAll(302.0, 1.0e5) - 0.01);
    // sqrt(3^2 + 4^2 + 12^2) = 13
    const sf::SfNodeFlux fw = sf::SfSimpleFlux(sp, kHydro, sat)({3.0, 4.0, 300.0, 1.2, 302.0, 0.01, 1.0e5, 12.0});
    CheckFlux(fw, -0.05148, -0.06864, 0.13728 * FElib::common::Const().CPdry, "SIMPLE: vertical wind");
    Check(f.MW == 0.0 && std::abs(fw.MW + 0.20592) <= 1e-15, "SIMPLE: flux of the vertical momentum");
    Check(std::abs(f.QV - qv) <= 1e-15 && std::abs(f.LH - lhv * qv) <= 1e-9, "SIMPLE: latent heat and vapor");
    const sf::SfNodeFlux g = sf::SfConstFlux(p, kHydro, 0.0)(s);
    Check(g.LH == 115.0 && std::abs(g.QV - 115.0 / lhv) <= 1e-18, "CONST: latent heat and vapor");
}

struct Case {
    HexahedralElement elem{4, 3, true};
    MeshCubeDom3D mesh{4, 2, 2, 0.0, 400.0, 0.0, 200.0, 0.0, 300.0, true, true, false, elem, 2, 2, 1, 1, 0};
    MeshField3D DDENS{"DDENS", "kg/m3", mesh}, MOMX{"MOMX", "1", mesh}, MOMY{"MOMY", "1", mesh},
        DENS_hyd{"DENS_hyd", "1", mesh}, PRES{"PRES", "Pa", mesh}, Rtot{"Rtot", "1", mesh},
        CVtot{"CVtot", "1", mesh}, CPtot{"CPtot", "1", mesh}, QV{"QV", "1", mesh};
    MeshField2D MU{"MU", "1", mesh.Mesh2D()}, MV{"MV", "1", mesh.Mesh2D()}, SH{"SH", "1", mesh.Mesh2D()},
        LH{"LH", "1", mesh.Mesh2D()}, FQV{"FQV", "1", mesh.Mesh2D()}, SFC_TEMP{"SFC_TEMP", "K", mesh.Mesh2D()};
    sf::SfFluxes flux{MU, MV, SH, LH, FQV};
    sf::SfInput in{DDENS, MOMX, MOMY, DENS_hyd, PRES, Rtot, CVtot, CPtot, &QV};

    // the state: they depend on x, y and the level k in the element, but not on the element in z
    static Real U(Real x, size_t k) { return 3.0 + 0.01 * x + static_cast<Real>(k); }
    static Real V(Real y, size_t k) { return -2.0 + 0.02 * y - 0.5 * static_cast<Real>(k); }
    static Real T(Real x, size_t k) { return 300.0 + 0.01 * x - static_cast<Real>(k); }
    static Real Dens(Real y, size_t k) { return 1.2 + 1e-4 * y - 0.01 * static_cast<Real>(k); }
    static Real Tsfc(Real y) { return 301.0 + 0.01 * y; }

    //! f(n, h, k, ke, p): horizontal node h and level k of element ke
    template <typename F>
    void ForEach(F&& f) const
    {
        const auto hs = elem.Hslice();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t k = 0; k < hs.extent(1); ++k) {
                    for (size_t h = 0; h < hs.extent(0); ++h) f(n, h, k, ke, static_cast<size_t>(hs(h, k)));
                }
            }
        }
    }

    //! @param topo with a topography, for which the depth of the columns is GsqrtV(x, y) times that without it
    explicit Case(bool topo = false)
    {
        for (int n = 0; topo && n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const size_t np = static_cast<size_t>(elem.Np());
            MeshField3D GsqrtV("GsqrtV", "1", mesh), zlev("zlev", "m", mesh);
            MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh);  // not used by the driver
            const auto g = GsqrtV.Local(n).val(), z = zlev.Local(n).val();
            for (size_t ke = 0; ke < g.extent(1); ++ke) {
                for (size_t p = 0; p < np; ++p) g(p, ke) = 1.0;
            }
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t p = 0; p < np; ++p) {
                    const Real x = lc.pos_en()(p, ke, 0), y = lc.pos_en()(p, ke, 1);
                    g(p, ke) = 0.8 + 0.1 * std::sin(0.02 * x) * std::cos(0.03 * y);
                    z(p, ke) = 300.0 - (300.0 - lc.pos_en()(p, ke, 2)) * g(p, ke);
                }
            }
            mesh.SetGeometricWithVCoord(n, g, z, G13.Local(n).val(), G23.Local(n).val());
        }
        ForEach([&](int n, size_t h, size_t k, size_t ke, size_t p) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            const Real x = pos(p, ke, 0), y = pos(p, ke, 1), dens = Dens(y, k);
            DENS_hyd.Local(n).val()(p, ke) = 1.0;
            DDENS.Local(n).val()(p, ke) = dens - 1.0;
            MOMX.Local(n).val()(p, ke) = dens * U(x, k);
            MOMY.Local(n).val()(p, ke) = dens * V(y, k);
            Rtot.Local(n).val()(p, ke) = 287.0;
            CVtot.Local(n).val()(p, ke) = 730.0;
            CPtot.Local(n).val()(p, ke) = 1017.0;
            QV.Local(n).val()(p, ke) = 0.01 - 0.001 * static_cast<Real>(k);
            PRES.Local(n).val()(p, ke) = dens * 287.0 * T(x, k);
            if (k == 0 && ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D())) {
                SFC_TEMP.Local(n).val()(h, ke) = Tsfc(y);
            }
        });
        for (auto* f : {&DDENS, &MOMX, &MOMY, &DENS_hyd, &PRES, &Rtot, &CVtot, &CPtot, &QV}) f->UpdateDevice();
        SFC_TEMP.UpdateDevice();
    }
};

void TestDriver(bool topo)
{
    const std::string name = topo ? "driver, topography: " : "driver: ";
    Case c(topo);
    sf::DriverSfParams prm;
    prm.sfcflx_type = "SIMPLE";
    const sf::AtmPhySfDGMDriver driver(c.mesh, prm);
    driver.CalcFlux(c.flux, c.SFC_TEMP, c.in, 0.0);
    for (auto* f : {&c.MU, &c.MV, &c.SH}) f->UpdateHost();

    const auto ne2d = [&](int n) { return static_cast<size_t>(c.mesh.LocalMesh(n).Ne2D()); };
    const Real cp = FElib::common::Const().CPdry;
    Real err = 0.0;
    c.ForEach([&](int n, size_t h, size_t k, size_t ke, size_t p) {
        if (k != 0 || ke >= ne2d(n)) return;
        const auto pos = c.mesh.LocalMesh(n).pos_en();
        const Real x = pos(p, ke, 0), y = pos(p, ke, 1);
        const Real u = Case::U(x, 1), v = Case::V(y, 1), a = std::sqrt(u * u + v * v) * Case::Dens(y, 0);
        const Real sh = 0.0044 * a * cp * (Case::Tsfc(y) - Case::T(x, 0));
        err = std::max({err, std::abs(c.MU.Local(n).val()(h, ke) + 0.0011 * a * u),
                        std::abs(c.MV.Local(n).val()(h, ke) + 0.0011 * a * v),
                        std::abs(c.SH.Local(n).val()(h, ke) - sh) / 100.0});
    });
    Check(err <= 1e-12, name + "the fluxes at the nodes: max error " + Str(err));

    // the tendencies, added to init
    constexpr Real init = 0.5;
    std::vector<MeshField3D> tp;
    for (const char* tpname : {"MOMX_tp", "MOMY_tp", "RHOH_p", "MOMZ_tp"}) tp.emplace_back(tpname, "1", c.mesh);
    for (auto& t : tp) {
        c.ForEach([&](int n, size_t, size_t, size_t ke, size_t p) { t.Local(n).val()(p, ke) = init; });
        t.UpdateDevice();
    }
    driver.AddTendency(tp[0], tp[1], tp[2], c.flux);
    driver.AddMomzTendency(tp[3], c.MV);  // any flux: it is not calculated by the driver
    const auto w = c.elem.IntWeightLgl();
    const auto col = c.elem.Colmask();
    const MeshField2D* const flx[] = {&c.MU, &c.MV, &c.SH, &c.MV};
    Real err_int = 0.0, above = 0.0;
    for (size_t i = 0; i < tp.size(); ++i) {
        tp[i].UpdateHost();
        const Real scale = (i == 2) ? 100.0 : 1.0;
        c.ForEach([&](int n, size_t h, size_t k, size_t ke, size_t p) {
            const auto t = tp[i].Local(n).val();
            if (ke >= ne2d(n)) above = std::max(above, std::abs(t(p, ke) - init));
            if (k != 0 || ke >= ne2d(n)) return;
            Real sum = 0.0, wsum = 0.0;
            for (size_t l = 0; l < col.extent(0); ++l) {
                const size_t q = static_cast<size_t>(col(l, h));
                sum += w(q) * c.mesh.LocalMesh(n).Gsqrt()(q, ke) * (t(q, ke) - init);
                wsum += w(q);
            }
            // the depth of the elements is 150 m times GsqrtV
            err_int = std::max(err_int, std::abs(sum / wsum * 150.0 - flx[i]->Local(n).val()(h, ke)) / scale);
        });
    }
    Check(err_int <= 1e-12, name + "the vertical integrals of the tendencies: max error " + Str(err_int));
    Check(above == 0.0, name + "the elements above the surface are not changed");

    prm.sfcflx_type = "CONST";
    prm.constant.SH = 120.0;
    sf::AtmPhySfDGMDriver(c.mesh, prm).CalcFlux(c.flux, c.SFC_TEMP, c.in, 0.0);
    c.SH.UpdateHost();
    Check(c.SH.Local(1).val()(3, 1) == 120.0, name + "CONST");
}

void TestVapor(bool topo)
{
    const std::string name = topo ? "vapor, topography: " : "vapor: ";
    Case c(topo);
    sf::DriverSfParams prm;
    prm.sfcflx_type = "SIMPLE";
    prm.hydro = kHydro;
    const sf::AtmPhySfDGMDriver driver(c.mesh, prm);
    driver.CalcFlux(c.flux, c.SFC_TEMP, c.in, 0.0);
    MeshField3D dens_tp("DENS_tp", "1", c.mesh), qv_tp("RHOQV_tp", "1", c.mesh), rhoh("RHOH_p", "1", c.mesh);
    driver.AddVaporTendency(dens_tp, qv_tp, rhoh, c.flux, c.SFC_TEMP, c.in);
    for (auto* f : {&dens_tp, &qv_tp, &rhoh}) f->UpdateHost();
    c.FQV.UpdateHost();

    const auto& t = FElib::common::Const();
    const FElib::atmosphere::Saturation sat(kHydro.Type());
    const auto w = c.elem.IntWeightLgl();
    const auto col = c.elem.Colmask();
    Real err_flux = 0.0, err_int = 0.0, err_eng = 0.0, other = 0.0;
    c.ForEach([&](int n, size_t h, size_t k, size_t ke, size_t p) {
        const Real qv_t = qv_tp.Local(n).val()(p, ke), h_p = rhoh.Local(n).val()(p, ke);
        other = std::max(other, std::abs(dens_tp.Local(n).val()(p, ke) - qv_t));
        if (ke >= static_cast<size_t>(c.mesh.LocalMesh(n).Ne2D())) {
            other = std::max({other, std::abs(qv_t), std::abs(h_p)});
            return;
        }
        const auto pos = c.mesh.LocalMesh(n).pos_en();
        const Real x = pos(p, ke, 0), y = pos(p, ke, 1), pres = c.PRES.Local(n).val()(p, ke);
        if (k == 0) {
            const Real u = Case::U(x, 1), v = Case::V(y, 1), flx = c.FQV.Local(n).val()(h, ke);
            const Real ref = 0.0044 * std::sqrt(u * u + v * v) * Case::Dens(y, 0) *
                             (sat.Pres2QsatAll(Case::Tsfc(y), pres) - 0.01);
            Real sum = 0.0, wsum = 0.0;
            for (size_t l = 0; l < col.extent(0); ++l) {
                const size_t q = static_cast<size_t>(col(l, h));
                sum += w(q) * c.mesh.LocalMesh(n).Gsqrt()(q, ke) * qv_tp.Local(n).val()(q, ke);
                wsum += w(q);
            }
            err_flux = std::max(err_flux, std::abs(flx / ref - 1.0));
            err_int = std::max(err_int, std::abs(sum / wsum * 150.0 / ref - 1.0));
        }
        // the internal energy after the time dt with the constant tendencies
        const Real dens = Case::Dens(y, k), cv = 730.0, cp = 1017.0, r = cp - cv;
        const Real temp = Case::T(x, k), exner = std::pow(pres / t.PRE00, r / cp);
        const auto energy = [&](Real dt) {
            const Real dm = qv_t * dt, rhot = dens * temp / exner + h_p / (cp * exner) * dt;
            const Real cv1 = (dens * cv + kHydro.CV_VAPOR * dm) / (dens + dm);
            const Real cp1 = (dens * cp + kHydro.CP_VAPOR * dm) / (dens + dm), r1 = cp1 - cv1;
            return t.PRE00 * std::pow(r1 * rhot / t.PRE00, cp1 / cv1) * cv1 / r1;
        };
        const Real dt = 1e-3 / std::max(std::abs(qv_t), 1e-10);
        const Real rate = (energy(dt) - energy(-dt)) / (2.0 * dt), ref = kHydro.CV_VAPOR * Case::Tsfc(y) * qv_t;
        err_eng = std::max(err_eng, std::abs(rate / ref - 1.0));
    });
    Check(err_flux <= 1e-12, name + "the flux at the nodes: max relative error " + Str(err_flux));
    Check(err_int <= 1e-12, name + "the vertical integral of the tendency of QV: max relative error " + Str(err_int));
    Check(other == 0.0, name + "the same tendency for the density, and zero above the surface");
    Check(err_eng <= 1e-5, name + "the change of the internal energy: max relative error " + Str(err_eng));

    // without QV the specific humidity is 0
    const sf::SfInput dry{c.DDENS, c.MOMX, c.MOMY, c.DENS_hyd, c.PRES, c.Rtot, c.CVtot, c.CPtot, nullptr};
    const Real moist_flux = c.FQV.Local(0).val()(0, 0);
    driver.CalcFlux(c.flux, c.SFC_TEMP, dry, 0.0);
    c.FQV.UpdateHost();
    Check(c.FQV.Local(0).val()(0, 0) > moist_flux, name + "the flux without QV");
}

void TestSimple2D(const FElib::mesh::MeshBase3D& mesh, const sf::SfInput& in, const MeshField2D& SFC_TEMP,
                  const std::string& name);

void TestCubedSphere()
{
    using FElib::common::CubedSphereCoordCnv;
    using FElib::common::Vec2;
    const HexahedralElement elem(4, 3, true);
    constexpr Real kRadius = 1.0e4;  // small, so that the height matters in the conversion
    const FElib::mesh::MeshCubedSphereDom3D mesh(2, 2, 2, kRadius, 0.0, 600.0, elem, 6, 1, 0);
    MeshField3D DDENS("DDENS", "1", mesh), MOMX("MOMX", "1", mesh), MOMY("MOMY", "1", mesh),
        DENS_hyd("DENS_hyd", "1", mesh), PRES("PRES", "1", mesh), Rtot("Rtot", "1", mesh);
    const auto& mesh2d = mesh.Mesh2D();
    MeshField2D MU("MU", "1", mesh2d), MV("MV", "1", mesh2d), SH("SH", "1", mesh2d), LH("LH", "1", mesh2d),
        FQV("FQV", "1", mesh2d), SFC_TEMP("SFC_TEMP", "K", mesh2d);
    constexpr Real kDens = 1.2, kTemp = 299.0, kSfcTemp = 301.0;
    const auto wind = [](Real lon, Real lat) { return Vec2{8.0 * std::cos(lat) + 1.0, 3.0 * std::sin(lon)}; };

    //! f(cnv, m, n, h, ke, p, gam): node h at the surface; p and gam: the node of the wind
    const auto for_each = [&](auto&& f) {
        const auto hs = elem.Hslice();
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& m = mesh.LocalMesh(n);
            const CubedSphereCoordCnv cnv(m.PanelID());
            for (size_t ke = 0; ke < static_cast<size_t>(m.Ne2D()); ++ke) {
                for (size_t h = 0; h < hs.extent(0); ++h) {
                    const size_t p = static_cast<size_t>(hs(h, 1));
                    f(cnv, m, n, h, ke, p, 1.0 + m.zlev()(p, ke) / kRadius);
                }
            }
        }
    };
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
            for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) {
                DENS_hyd.Local(n).val()(p, ke) = kDens;
                Rtot.Local(n).val()(p, ke) = 287.0;
                PRES.Local(n).val()(p, ke) = kDens * 287.0 * kTemp;
            }
        }
    }
    const Real rplanet = FElib::common::Const().RADIUS;
    // CubedSphereCoordCnv uses the radius of the planet of Const()
    for_each([&](const auto& cnv, const auto& m, int n, size_t h, size_t ke, size_t p, Real gam) {
        const auto pos = m.pos_en();
        const Vec2 v = cnv.LonLat2CSVec(pos(p, ke, 0), pos(p, ke, 1), gam * kRadius / rplanet,
                                        wind(m.lon2D()(h, ke), m.lat2D()(h, ke)));
        MOMX.Local(n).val()(p, ke) = kDens * v.v1;
        MOMY.Local(n).val()(p, ke) = kDens * v.v2;
        SFC_TEMP.Local(n).val()(h, ke) = kSfcTemp;
    });
    for (auto* f : {&DDENS, &MOMX, &MOMY, &DENS_hyd, &PRES, &Rtot}) f->UpdateDevice();
    SFC_TEMP.UpdateDevice();

    sf::DriverSfParams prm;
    prm.sfcflx_type = "SIMPLE";
    sf::AtmPhySfDGMDriver(mesh, prm).CalcFlux({MU, MV, SH, LH, FQV}, SFC_TEMP,
                                              {DDENS, MOMX, MOMY, DENS_hyd, PRES, Rtot, Rtot, Rtot, nullptr}, 0.0);
    for (auto* f : {&MU, &MV, &SH}) f->UpdateHost();
    Real err = 0.0, err_sh = 0.0;
    for_each([&](const auto& cnv, const auto& m, int n, size_t h, size_t ke, size_t p, Real gam) {
        const auto pos = m.pos_en();
        const Vec2 v = wind(m.lon2D()(h, ke), m.lat2D()(h, ke));
        const Real a = kDens * std::sqrt(v.v1 * v.v1 + v.v2 * v.v2);
        const Vec2 f = cnv.LonLat2CSVec(pos(p, ke, 0), pos(p, ke, 1), gam * kRadius / rplanet,
                                        {-0.0011 * a * v.v1, -0.0011 * a * v.v2});
        err = std::max({err, kRadius * std::abs(MU.Local(n).val()(h, ke) - f.v1),
                        kRadius * std::abs(MV.Local(n).val()(h, ke) - f.v2)});
        const Real sh = 0.0044 * a * FElib::common::Const().CPdry * (kSfcTemp - kTemp);
        err_sh = std::max(err_sh, std::abs(SH.Local(n).val()(h, ke) / sh - 1.0));
    });
    TestSimple2D(mesh, {DDENS, MOMX, MOMY, DENS_hyd, PRES, Rtot, Rtot, Rtot, nullptr}, SFC_TEMP, "cubed sphere: ");
    Check(err <= 1e-13, "cubed sphere: the momentum fluxes: max error " + Str(err));
    Check(err_sh <= 1e-12, "cubed sphere: the sensible heat flux: max relative error " + Str(err_sh));
}

//! The fluxes of SfSimpleFlux2D are those of the driver, for the 2D fields made from the 3D state in.
void TestSimple2D(const FElib::mesh::MeshBase3D& mesh, const sf::SfInput& in, const MeshField2D& SFC_TEMP,
                  const std::string& name)
{
    const auto& mesh2d = mesh.Mesh2D();
    const auto make = [&](const char* var, int num) {
        std::vector<MeshField2D> f;
        for (int i = 0; i < num; ++i) f.emplace_back(var, "1", mesh2d);
        return f;
    };
    auto air = make("air", 8), f3 = make("f3", 5), f2 = make("f2", 6);
    const auto hs = mesh.RefElem3D().Hslice();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D()); ++ke) {
            for (size_t h = 0; h < hs.extent(0); ++h) {
                const size_t p0 = static_cast<size_t>(hs(h, 0)), p1 = static_cast<size_t>(hs(h, 1));
                const auto at = [&](const MeshField3D& f, size_t p) { return f.Local(n).val()(p, ke); };
                const Real dens0 = at(in.DENS_hyd, p0) + at(in.DDENS, p0);
                const Real dens1 = at(in.DENS_hyd, p1) + at(in.DDENS, p1);
                const Real v[] = {at(in.MOMX, p1) / dens1, at(in.MOMY, p1) / dens1, 0.0,
                                  at(in.PRES, p0) / (at(in.Rtot, p0) * dens0), in.QV ? at(*in.QV, p0) : 0.0, dens0,
                                  at(in.PRES, p0), mesh.LocalMesh(n).zlev()(p1, ke)};
                for (size_t i = 0; i < air.size(); ++i) air[i].Local(n).val()(h, ke) = v[i];
            }
        }
    }
    for (auto& f : air) f.UpdateDevice();
    sf::DriverSfParams prm;
    prm.sfcflx_type = "SIMPLE";
    prm.simple.Ch = 0.003;
    prm.simple.beta = 0.7;
    sf::AtmPhySfDGMDriver(mesh, prm).CalcFlux({f3[0], f3[1], f3[2], f3[3], f3[4]}, SFC_TEMP, in, 0.0);
    sf::SfSimpleFlux2D(mesh2d, prm.simple, prm.hydro, prm.saturation)
        .CalcFlux({f2[0], f2[1], f2[2], f2[3], f2[4]}, f2[5], SFC_TEMP,
                  {air[0], air[1], air[2], air[3], air[4], air[5], air[6], air[7]});
    for (size_t i = 0; i < f3.size(); ++i) {
        f2[i].UpdateHost();
        f3[i].UpdateHost();
        Real err = 0.0, fmax = 0.0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D()); ++ke) {
                for (size_t h = 0; h < hs.extent(0); ++h) {
                    const Real a = f2[i].Local(n).val()(h, ke), b = f3[i].Local(n).val()(h, ke);
                    err = std::max(err, std::abs(a - b));
                    fmax = std::max(fmax, std::abs(b));
                }
            }
        }
        Check(fmax > 0.0 && err <= 1e-14 * fmax,
              name + "SfSimpleFlux2D, flux " + std::to_string(i) + ": max relative error " + Str(err / fmax));
    }
}

void TestSimple2DArgs()
{
    Case a, b;
    const sf::SfSimpleFlux2D s(a.mesh.Mesh2D(), {}, kHydro, {});
    MeshField2D &x = a.SFC_TEMP, &y = b.SFC_TEMP;
    const char* const name = "SfSimpleFlux2D: a field on a different mesh";
    CheckThrows([&] { s.CalcFlux(a.flux, a.MU, x, {x, x, x, x, y, x, x, x}); }, name);
    CheckThrows([&] { s.CalcFlux(a.flux, a.MU, y, {x, x, x, x, x, x, x, x}); }, name);
    CheckThrows([&] { s.CalcFlux(a.flux, b.MU, x, {x, x, x, x, x, x, x, x}); }, name);
}

void TestArgs()
{
    Case a, b;
    sf::DriverSfParams p;
    const sf::AtmPhySfDGMDriver d(a.mesh, p);
    CheckThrows([&] { d.CalcFlux(b.flux, a.SFC_TEMP, a.in, 0.0); }, "fluxes on a different mesh");
    CheckThrows([&] { d.CalcFlux(a.flux, b.SFC_TEMP, a.in, 0.0); }, "SFC_TEMP on a different mesh");
    CheckThrows([&] { d.CalcFlux(a.flux, a.SFC_TEMP, b.in, 0.0); }, "input on a different mesh");
    CheckThrows([&] { d.AddTendency(a.MOMX, b.MOMY, a.PRES, a.flux); }, "tendency on a different mesh");
    CheckThrows([&] { d.AddTendency(a.MOMX, a.MOMY, a.PRES, b.flux); }, "AddTendency: fluxes on a different mesh");
    CheckThrows([&] { d.AddMomzTendency(b.MOMX, a.MU); }, "AddMomzTendency: tendency on a different mesh");
    CheckThrows([&] { d.AddMomzTendency(a.MOMX, b.MU); }, "AddMomzTendency: flux on a different mesh");
    CheckThrows([&] { d.AddVaporTendency(a.MOMX, b.MOMY, a.PRES, a.flux, a.SFC_TEMP, a.in); },
                "AddVaporTendency: tendency on a different mesh");
    CheckThrows([&] { d.AddVaporTendency(a.MOMX, a.MOMY, a.PRES, a.flux, a.SFC_TEMP, b.in); },
                "AddVaporTendency: input on a different mesh");
    p.constant.flg_mom_flux = 2;
    CheckThrows([&] { sf::AtmPhySfDGMDriver x(a.mesh, p); }, "FLG_MOM_FLUX = 2");
    p.sfcflx_type = "BULK";
    CheckThrows([&] { sf::AtmPhySfDGMDriver x(a.mesh, p); }, "SFCFLX_TYPE = BULK");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_sf_dgm_driver_cpp", argc, argv, [] {
        TestFlux();
        TestDriver(false);
    TestDriver(true);
        TestVapor(false);
    TestVapor(true);
        TestCubedSphere();
        const Case plane;
        TestSimple2D(plane.mesh, plane.in, plane.SFC_TEMP, "plane: ");
        TestSimple2DArgs();
        TestArgs();
    });
}
