/*
 * @par Description
 * Unit test of the radiation (radiation::SolarInsSimple, RdSimple and CalcRadiativeHeating,
 * FElib/src_cpp/radiation), without the Fortran version:
 *  - the insolation: the daily mean at the equinox and in the polar day and night, the global mean of
 *    FRIERSON2006, the annual mean as the mean of the samples, and the dates of the samples;
 *  - an isothermal dry atmosphere over a topography, whose optical depth is proportional to the pressure: the
 *    fluxes at all the nodes are the exact ones, for both schemes, with CO2 and the diffusivity factor;
 *  - a moist atmosphere over a topography: the vertical integral of the heating is the convergence of the fluxes at the
 *    top and the surface, for both the element operations; the vapor increases the optical depth;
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
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "radiation/scale_atm_phy_rd_dgm_common.hpp"
#include "radiation/scale_atm_phy_rd_dgm_simple.hpp"
#include "radiation/scale_atm_phy_rd_solarins_simple.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace rd = FElib::radiation;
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

void TestInsolation()
{
    const Real pi = Const().PI, s0 = 1360.0, dec = 0.4;
    const auto near = [](Real a, Real b) { return std::abs(a - b) <= 1e-12 * 1360.0; };
    const rd::OrbitState equinox{1.02, 0.0, 1.0}, summer{0.97, std::sin(dec), std::cos(dec)};
    Check(near(rd::DailyMeanInsolation(0.7, s0, equinox), s0 * 1.02 / pi * std::cos(0.7)), "equinox");
    Check(near(rd::DailyMeanInsolation(1.4, s0, summer), s0 * 0.97 * std::sin(1.4) * std::sin(dec)), "polar day");
    Check(rd::DailyMeanInsolation(-1.4, s0, summer) == 0.0, "polar night");
    Check(near(rd::DailyMeanInsolation(0.5 * pi, s0, summer), s0 * 0.97 * std::sin(dec)) &&
              rd::DailyMeanInsolation(-0.5 * pi, s0, summer) == 0.0,
          "poles");

    rd::SolarInsParams p;
    p.solarins_type = "CONST";
    Check(rd::SolarInsSimple(p, {}).Get(1.0) == 340.0, "CONST");
    p.solarins_type = "FRIERSON2006";
    const rd::SolarInsSimple fr(p, {s0, {}});
    Real mean = 0.0;  // the midpoint rule in sin(lat), and its error for the quadratic function
    for (int i = 0; i < 200; ++i) mean += fr.Get(std::asin((i + 0.5) / 200.0)) / 200.0;
    Check(std::abs(mean - 0.25 * s0) <= 1e-5 * s0 && near(fr.Get(0.0), 0.25 * s0 * 1.35), "FRIERSON2006: global mean");
    p.solarins_type = "ANNUAL_MEAN";
    const rd::SolarInsSimple am(p, {s0, {equinox, summer, summer}});
    Check(near(am.Get(0.3), (rd::DailyMeanInsolation(0.3, s0, equinox) +
                             2.0 * rd::DailyMeanInsolation(0.3, s0, summer)) / 3.0),
          "ANNUAL_MEAN is the mean of the samples");

    const auto d = rd::AnnualSampleDates(2000, 1);
    using Date = std::array<int, 6>;
    Check(d.size() == 366 && rd::AnnualSampleDates(1900, 2).size() == 730 && d[59] == Date{2000, 2, 29, 12, 0, 0} &&
              d.back() == Date{2000, 12, 31, 12, 0, 0} && rd::AnnualSampleDates(2001, 16)[1] == Date{2001, 1, 1, 2, 15, 0},
          "the dates of the samples");
}

struct Case {
    static constexpr Real kZTop = 12.0e3;
    HexahedralElement elem{3, 5, true};
    MeshCubeDom3D mesh{4, 2, 4, 0.0, 400.0, 0.0, 200.0, 0.0, kZTop, true, true, false, elem, 2, 2, 1, 1, 0};
    MeshField3D DDENS{"DDENS", "kg/m3", mesh}, DENS_hyd{"DENS_hyd", "1", mesh}, PRES{"PRES", "Pa", mesh},
        Rtot{"Rtot", "1", mesh}, QV{"QV", "1", mesh}, FLX{"FLX", "W/m2", mesh}, RHOH{"RHOH", "W/m3", mesh};
    std::vector<MeshField2D> f2d;  // SFC: LW_up, LW_dn, SW_up, SW_dn, TOA: the same
    MeshField2D SOLINS{"SOLINS", "W/m2", mesh.Mesh2D()}, SFC_TEMP{"SFC_TEMP", "K", mesh.Mesh2D()},
        SFC_ALB{"SFC_ALB", "1", mesh.Mesh2D()};
    rd::RdInput in{DDENS, DENS_hyd, PRES, Rtot, nullptr};

    //! f(n, h, v, ke2d, kz, p, ke)
    template <typename F>
    void ForEach(F&& f) const
    {
        const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v());
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const size_t ne2d = static_cast<size_t>(mesh.LocalMesh(n).Ne2D());
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < nh * nv; ++p) f(n, p % nh, p / nh, ke % ne2d, ke / ne2d, p, ke);
            }
        }
    }

    //! @param dtdz decrease of the temperature with the height, from 290 K [K/m]; the surface is as warm as the air.
    Case(Real dtdz, Real qv0)
    {
        for (int i = 0; i < 8; ++i) f2d.emplace_back("f2d", "W/m2", mesh.Mesh2D());
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            MeshField3D GsqrtV("GsqrtV", "1", mesh), zlev("zlev", "m", mesh);
            MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh);  // not used
            const auto g = GsqrtV.Local(n).val(), z = zlev.Local(n).val();
            for (size_t ke = 0; ke < g.extent(1); ++ke) {
                for (size_t p = 0; p < g.extent(0); ++p) {
                    g(p, ke) = 1.0;
                    if (ke >= static_cast<size_t>(lc.Ne())) continue;
                    g(p, ke) = 0.8 + 0.1 * std::sin(0.02 * lc.pos_en()(p, ke, 0)) * std::cos(0.03 * lc.pos_en()(p, ke, 1));
                    z(p, ke) = kZTop - (kZTop - lc.pos_en()(p, ke, 2)) * g(p, ke);
                }
            }
            mesh.SetGeometricWithVCoord(n, g, z, G13.Local(n).val(), G23.Local(n).val());
        }
        ForEach([&](int n, size_t h, size_t v, size_t ke2d, size_t kz, size_t p, size_t ke) {
            const Real z = mesh.LocalMesh(n).zlev()(p, ke), t = 290.0 - dtdz * z, pres = 1.0e5 * std::exp(-z / 8.0e3);
            PRES.Local(n).val()(p, ke) = pres;
            Rtot.Local(n).val()(p, ke) = 287.0;
            DENS_hyd.Local(n).val()(p, ke) = 0.3;
            DDENS.Local(n).val()(p, ke) = pres / (287.0 * t) - 0.3;
            QV.Local(n).val()(p, ke) = qv0 * std::exp(-z / 3.0e3);
            if (v + kz == 0) {
                SFC_TEMP.Local(n).val()(h, ke2d) = t;
                SOLINS.Local(n).val()(h, ke2d) = 300.0 + static_cast<Real>(h);
                SFC_ALB.Local(n).val()(h, ke2d) = 0.1 + 0.1 * static_cast<Real>(ke2d % 3);
            }
        });
        for (auto* f : {&DDENS, &DENS_hyd, &PRES, &Rtot, &QV}) f->UpdateDevice();
        for (auto* f : {&SOLINS, &SFC_TEMP, &SFC_ALB}) f->UpdateDevice();
        if (qv0 > 0.0) in.QV = &QV;
    }

    void Run(const rd::RdSimpleParams& p, FElib::fluid_dyn_solver::ElemOpRef op)
    {
        rd::RdSimple scheme(mesh, p);
        scheme.CalcFlux(FLX, {f2d[0], f2d[1], f2d[2], f2d[3]}, {f2d[4], f2d[5], f2d[6], f2d[7]}, in, SOLINS, SFC_TEMP,
                        SFC_ALB);
        rd::CalcRadiativeHeating(RHOH, FLX, op);
        for (auto& f : f2d) f.UpdateHost();
        FLX.UpdateHost();
        RHOH.UpdateHost();
    }
};

void TestIsothermal()
{
    Case c(0.0, 0.0);
    const FElib::element::ElementOperationTensorProd3D op(c.elem);
    const Real sb = Const().STB * std::pow(290.0, 4);
    const size_t vt = static_cast<size_t>(c.elem.Np() - c.elem.Nfp_v());
    for (const bool gray : {true, false}) {
        rd::RdSimpleParams p;
        p.pCO2 = 720.0;
        p.diffusivity_factor = 1.66;
        p.bnd_sw_qv_above_mot = 0.0;
        if (!gray) p.simple_rd_type = "LWbnd2+SWbnd1";
        c.Run(p, &op);
        const Real l2 = std::log(2.0);
        const Real r[2] = {gray ? 1.0 : 0.6268, gray ? 0.0 : 0.3732};
        const Real a[2] = {gray ? 0.1627 + 0.17 * l2 : 0.1 + 0.2023 * l2, gray ? 0.0 : 0.215 + 0.0954 * l2};
        const Real asw = gray ? 0.0 : 5.96e-2 + 2.9e-3 * l2;
        Real err = 0.0, err2 = 0.0;
        c.ForEach([&](int n, size_t h, size_t v, size_t ke2d, size_t kz, size_t i, size_t ke) {
            const auto pres = c.PRES.Local(n).val();
            const size_t ne2d = static_cast<size_t>(c.mesh.LocalMesh(n).Ne2D());
            const Real pt = pres(vt + h, ke2d + 3 * ne2d), ps = pres(h, ke2d);
            const Real s = c.SOLINS.Local(n).val()(h, ke2d), alb = c.SFC_ALB.Local(n).val()(h, ke2d);
            const auto lw_dn = [&](Real q) {
                Real f = 0.0;
                for (int b = 0; b < 2; ++b) f += r[b] * sb * (1.0 - std::exp(-1.66 * a[b] * (q - pt) / 1e5));
                return f;
            };
            const auto sw_dn = [&](Real q) { return s * std::exp(-asw * q / 1e5); };
            const Real sw_up = alb * sw_dn(ps);
            err = std::max(err, std::abs(c.FLX.Local(n).val()(i, ke) -
                                         (sb + sw_up - lw_dn(pres(i, ke)) - sw_dn(pres(i, ke)))));
            if (v + kz > 0) return;
            const Real exact[8] = {sb, lw_dn(ps), sw_up, sw_dn(ps), sb, 0.0, sw_up, sw_dn(pt)};
            for (size_t k = 0; k < 8; ++k) err2 = std::max(err2, std::abs(c.f2d[k].Local(n).val()(h, ke2d) - exact[k]));
        });
        const std::string name = std::string("isothermal atmosphere, ") + p.simple_rd_type + ": max error of ";
        Check(err <= 1e-10, name + "the net flux " + Str(err) + " W/m2");
        Check(err2 <= 1e-10, name + "the fluxes at the surface and the top " + Str(err2) + " W/m2");
    }
}

template <typename Op>
void TestBudget(const std::string& type, const std::string& opname)
{
    Case c(6.0e-3, 0.015);
    const Op op(c.elem);
    rd::RdSimpleParams p;
    p.simple_rd_type = type;
    c.Run(p, &op);
    const auto w = c.elem.IntWeightLgl();
    const size_t nh = static_cast<size_t>(c.elem.Nfp_v()), nv = static_cast<size_t>(c.elem.Nnode_v());
    Real err = 0.0, max_heating = 0.0, min_greenhouse = 1e30;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto& lc = c.mesh.LocalMesh(n);
        const size_t ne2d = static_cast<size_t>(lc.Ne2D());
        for (size_t ke2d = 0; ke2d < ne2d; ++ke2d) {
            for (size_t h = 0; h < nh; ++h) {
                Real wsum = 0.0, sum = 0.0;
                for (size_t v = 0; v < nv; ++v) wsum += w(h + nh * v);
                for (size_t kz = 0; kz < 4; ++kz) {
                    for (size_t v = 0; v < nv; ++v) {
                        const size_t i = h + nh * v, ke = ke2d + ne2d * kz;
                        const Real q = c.RHOH.Local(n).val()(i, ke);
                        sum += w(i) / wsum * (Case::kZTop / 4.0) * lc.Gsqrt()(i, ke) * q;
                        max_heating = std::max(max_heating, std::abs(q));
                    }
                }
                const auto f = [&](size_t k) { return c.f2d[k].Local(n).val()(h, ke2d); };
                const Real net_sfc = f(0) + f(2) - f(1) - f(3), net_toa = f(4) + f(6) - f(5) - f(7);
                err = std::max(err, std::abs(sum - (net_sfc - net_toa)));
                min_greenhouse = std::min(min_greenhouse, f(0) - f(4));
            }
        }
    }
    const std::string name = type + ", " + opname + ": ";
    Check(err <= 1e-10, name + "the integral of the heating is the convergence of the flux: max error " + Str(err) +
                            " W/m2, max |RHOH| " + Str(max_heating) + " W/m3");
    Check(max_heating > 1e-3 && min_greenhouse > 50.0,
          name + "the outgoing longwave radiation is smaller than the emission at the surface, at least by " +
              Str(min_greenhouse) + " W/m2");
}

void TestArgs()
{
    Case c(0.0, 0.0), other(0.0, 0.0);
    const FElib::element::ElementOperationTensorProd3D op(c.elem);
    const auto bad = [&](auto modify, const std::string& what) {
        rd::RdSimpleParams p;
        modify(p);
        CheckThrows([&] { rd::RdSimple r(c.mesh, p); }, what);
    };
    bad([](auto& p) { p.simple_rd_type = "gray"; }, "an unknown SIMPLE_RD_TYPE");
    bad([](auto& p) { p.gray_params_type = "BAD"; }, "an unknown type of the gray parameters");
    bad([](auto& p) { p.simple_rd_type = "LWbnd2+SWbnd1"; p.bnd_params_type = "BAD"; }, "an unknown type of the band parameters");
    bad([](auto& p) { p.simple_rd_type = "LWbnd2+SWbnd1"; p.bnd_sw_kadd = 0; }, "no layer above the top");
    bad([](auto& p) { p.pCO2 = 0.0; }, "pCO2 = 0");
    CheckThrows([&] {
        rd::RdSimple r(other.mesh, {});
        r.CalcFlux(c.FLX, {c.f2d[0], c.f2d[1], c.f2d[2], c.f2d[3]}, {c.f2d[4], c.f2d[5], c.f2d[6], c.f2d[7]}, c.in,
                   c.SOLINS, c.SFC_TEMP, c.SFC_ALB);
    }, "fields on another mesh");
    CheckThrows([&] { rd::CalcRadiativeHeating(c.RHOH, other.FLX, &op); }, "the heating on another mesh");
    rd::SolarInsParams s;
    CheckThrows([&] { rd::SolarInsSimple i(s, {}); }, "ANNUAL_MEAN without samples");
    s.solarins_type = "BAD";
    CheckThrows([&] { rd::SolarInsSimple i(s, {}); }, "an unknown SOLARINS_TYPE");
    CheckThrows([&] { rd::AnnualSampleDates(2000, 0); }, "no sample in a day");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_rd_dgm_simple_cpp", argc, argv, [] {
        TestInsolation();
        TestIsothermal();
        using FElib::element::ElementOperationGeneral;
        using FElib::element::ElementOperationTensorProd3D;
        TestBudget<ElementOperationTensorProd3D>("Gray", "tensor product");
        TestBudget<ElementOperationTensorProd3D>("LWbnd2+SWbnd1", "tensor product");
        TestBudget<ElementOperationGeneral>("LWbnd2+SWbnd1", "general");
        TestArgs();
    });
}
