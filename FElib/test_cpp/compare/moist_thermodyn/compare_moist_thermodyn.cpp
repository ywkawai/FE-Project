/*
 * @par Description
 * Comparison of the moist thermodynamics (FElib/src_cpp/atmosphere) with the SCALE library, for the two
 * values of CONST_THERMODYN_TYPE and limits of the temperature that are not the defaults (test.conf):
 *  - the setup and the registration of QV through the C binding (AtmosMoistSetup, HydrometeorRegistQV);
 *  - the latent heat, the saturation vapor pressure and the saturation specific humidity;
 *  - the specific heats of the moist air with vapor, liquid water and a passive tracer;
 *  - the surface fluxes at a node (SfConstFlux, and SfSimpleFlux of FElib).
 * Also with FElib (Fortran), for the dry and moist air over a topography, with and without SFC_PRES:
 *  - hydrostatic::BuildRhoXYZ (hydrostatic_build_rho_XYZ).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "surface/scale_atm_phy_sf_flux.hpp"

using namespace FElib::common;
using namespace FElib::test;
namespace at = FElib::atmosphere;
using FElib::data::MeshField3D;

extern "C" {
void felib_cmp_moist_f_set_type(int exact);
void felib_cmp_moist_f_get_state(int* dry, int* iqv, double* tbl);
void felib_cmp_moist_f_node(double temp, double pres, double qdry, double* out);
void felib_cmp_moist_f_specific_heat(int n, int nq, const double* q, double* out);
void felib_cmp_moist_f_sf_flux(int simple, const double* in, double* out);
void felib_cmp_moist_f_build_rho(int porder_h, int porder_v, int NeGX, int NeGY, int NeGZ, double zmax, int np,
                                 int nea, int np2, int ne2a, int moist, int with_sfc, const double* GsqrtV,
                                 const double* zlev, const double* DENS_hyd, const double* PRES_hyd, const double* PT,
                                 const double* Rtot, const double* CPtot_ov_CVtot, const double* SFC_PRES,
                                 double* DDENS);
}

namespace {

double RelErr(double a, double b) { return a == b ? 0.0 : std::abs(a - b) / std::max(std::abs(b), 1e-300); }

void CheckErr(double err, double tol, const std::string& what)
{
    std::ostringstream os;
    os << what << ": max relative difference " << err;
    Check(err <= tol, os.str());  // also false for NaN
}

at::HydrometeorTable CompareNode(bool exact)
{
    const std::string type = exact ? "EXACT: " : "SIMPLE: ";
    felib_cmp_moist_f_set_type(exact ? 1 : 0);
    const auto h = AtmosMoistSetup();
    const auto t = exact ? at::ThermodynType::kExact : at::ThermodynType::kSimple;
    Check(h.Type() == t, type + "AtmosMoistSetup returns the type");
    const at::Saturation sat(t, {270.0, 240.0});
    int dry = 0, iqv = 0;
    double tbl[8];
    felib_cmp_moist_f_get_state(&dry, &iqv, tbl);
    Check(h.CV_VAPOR == tbl[0] && h.CP_VAPOR == tbl[1] && h.CV_WATER == tbl[2] && h.CP_WATER == tbl[3] &&
              h.LHV == tbl[4] && h.CV_ICE == tbl[5] && h.CP_ICE == tbl[6] && h.LHF == tbl[7],
          type + "specific heats and latent heats are the same");

    const char* const names[] = {"LHV", "alpha", "psat_liq", "psat_ice", "psat_all", "qsat_all", "qsat_all (qdry)"};
    if (exact) {
        const auto e = at::ExactHydrometeorTable();
        Check(h.CV_VAPOR == e.CV_VAPOR && h.CP_VAPOR == e.CP_VAPOR && h.CV_WATER == e.CV_WATER &&
                  h.CP_WATER == e.CP_WATER && h.CV_ICE == e.CV_ICE && h.CP_ICE == e.CP_ICE &&
                  h.LHV == e.LHV && h.LHF == e.LHF && h.LHV0 == e.LHV0 && h.TEM00 == e.TEM00 &&
                  h.emask == e.emask,
              type + "ExactHydrometeorTable is the same");
    }
    double err[7] = {};
    for (double temp = 180.0; temp <= 330.0; temp += 2.5) {
        for (const double pres : {3.0e4, 1.0e5}) {
            const double qdry = 0.98;
            double f[7];
            felib_cmp_moist_f_node(temp, pres, qdry, f);
            const double c[7] = {h.CalcLHV(temp),      sat.Alpha(temp),
                                 sat.PsatLiq(temp),    sat.PsatIce(temp),
                                 sat.PsatAll(temp),    sat.Pres2QsatAll(temp, pres),
                                 sat.Pres2QsatAll(temp, pres, qdry)};
            for (int i = 0; i < 7; ++i) {
                const double e = RelErr(c[i], f[i]);
                if (!(e <= err[i])) err[i] = e;
            }
        }
    }
    for (int i = 0; i < 7; ++i) CheckErr(err[i], 1e-13, type + names[i]);

    namespace sf = FElib::surface;
    sf::SfConstParams cp;  // the parameters of test.conf
    cp.LH = 150.0;
    sf::SfSimpleParams sp;
    sp.Ce = 0.003;
    sp.beta = 0.7;
    const sf::SfConstFlux sf_const(cp, h, 0.0);
    const sf::SfSimpleFlux sf_simple(sp, h, sat);
    for (const int simple : {0, 1}) {
        double e = 0.0;
        for (double sfc_temp = 250.0; sfc_temp <= 310.0; sfc_temp += 5.0) {
            const sf::SfNodeState s{4.0, -3.0, 288.0, 1.15, sfc_temp, 0.008, 9.8e4};
            const sf::SfNodeFlux c = simple ? sf_simple(s) : sf_const(s);
            const double in[7] = {s.ATM_U, s.ATM_V, s.ATM_TEMP, s.SFC_DENS, s.SFC_TEMP, s.ATM_QV, s.SFC_PRES};
            double f[5];
            felib_cmp_moist_f_sf_flux(simple, in, f);
            const double v[5] = {c.MU, c.MV, c.SH, c.LH, c.QV};
            for (int i = 0; i < 5; ++i) {
                const double x = RelErr(v[i], f[i]);
                if (!(x <= e)) e = x;
            }
        }
        CheckErr(e, 1e-12, type + "surface fluxes, " + (simple ? "SIMPLE" : "CONST"));
    }
    return h;
}

//! @param h the present table of the SCALE library
void CompareSpecificHeat(const at::HydrometeorTable& h)
{
    int dry = 0, iqv = 0;
    double tbl[8];
    felib_cmp_moist_f_get_state(&dry, &iqv, tbl);
    Check(dry == 1, "the atmosphere is dry at first");
    Check(TracerRegist("PTracer", "passive", "1") == 0 && HydrometeorRegistQV() == 1, "QV is the second tracer");
    felib_cmp_moist_f_get_state(&dry, &iqv, tbl);
    Check(dry == 0 && iqv == 2, "ATMOS_HYDROMETEOR_dry and I_QV are set");
    CheckThrows([] { HydrometeorRegistQV(); }, "QV is registered twice");

    const auto qv = TracerGet(1);
    Check(qv.name == "QV" && qv.unit == "kg/kg" && qv.attr.mass == 1 && qv.attr.advc == 1 &&
              qv.attr.CV == h.CV_VAPOR && qv.attr.CP == h.CP_VAPOR && qv.attr.R == Const().Rvap &&
              qv.attr.ENGI0 == h.LHV,
          "attributes of QV");
    TracerAttr w;
    w.CV = w.CP = 4218.0;
    w.mass = 1;
    TracerRegist("QC", "liquid water", "kg/kg", w);

    const FElib::element::HexahedralElement elem(3, 2, true);
    const FElib::mesh::MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, false, elem, 1, 1, 1, 1,
                                          0);
    std::vector<MeshField3D> q;
    std::vector<at::TracerThermo> thermo;
    for (int iq = 0; iq < TracerNum(); ++iq) {
        const auto t = TracerGet(iq);
        q.emplace_back(t.name, t.unit, mesh);
        thermo.push_back({t.attr.mass != 0, t.attr.R, t.attr.CV, t.attr.CP});
    }
    const std::size_t n = static_cast<std::size_t>(elem.Np() * mesh.LocalMesh(0).Ne());
    std::vector<double> qf(n * q.size()), ref(n * 4);
    for (std::size_t iq = 0; iq < q.size(); ++iq) {
        double* const v = q[iq].Local(0).val().data();
        for (std::size_t i = 0; i < n; ++i) {
            v[i] = (iq == 0 ? 1.0 : 0.02 / static_cast<double>(iq)) *
                   (1.0 + std::sin(0.37 * static_cast<double>(i + 5 * iq)));
            qf[i + n * iq] = v[i];
        }
        q[iq].UpdateDevice();
    }
    felib_cmp_moist_f_specific_heat(static_cast<int>(n), static_cast<int>(q.size()), qf.data(), ref.data());

    MeshField3D out[4] = {{"Qdry", "1", mesh}, {"Rtot", "1", mesh}, {"CVtot", "1", mesh}, {"CPtot", "1", mesh}};
    at::CalcSpecificHeat(out[0], out[1], out[2], out[3], {&q[0], &q[1], &q[2]}, thermo);
    for (std::size_t k = 0; k < 4; ++k) {
        out[k].UpdateHost();
        const double* const v = out[k].Local(0).val().data();
        double err = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double e = RelErr(v[i], ref[i + n * k]);
            if (!(e <= err)) err = e;
        }
        CheckErr(err, 1e-14, "CalcSpecificHeat: " + out[k].VarName());
    }
}

//! The potential temperature, the vapor and the topography depend on x, y (and z).
void CompareBuildRho(const at::HydrometeorTable& h)
{
    namespace hs = FElib::fluid_dyn_solver::hydrostatic;
    using std::size_t;
    const auto& c = Const();
    const int ph = 2, pv = 4, ne[3] = {2, 2, 3};
    const double ztop = 9000.0;
    const FElib::element::HexahedralElement elem(ph, pv, true);
    FElib::mesh::MeshCubeDom3D mesh(ne[0], ne[1], ne[2], 0.0, 1.0, 0.0, 1.0, 0.0, ztop, false, false, false, elem, 1,
                                    1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    const auto pos = lc.pos_en();
    const size_t np = pos.extent(0), n_in = np * static_cast<size_t>(lc.Ne());
    const auto val = [](MeshField3D& f) { return f.Local(0).val(); };

    MeshField3D gv("GsqrtV", "1", mesh), zlev("zlev", "m", mesh), zero("zero", "1", mesh);
    const auto topo = [](double x, double y) { return 800.0 * (1.0 + std::sin(5.0 * x + 1.0) * std::cos(4.0 * y)); };
    for (size_t ke = 0; ke < pos.extent(1); ++ke) {
        for (size_t p = 0; p < np; ++p) {
            const double zs = topo(pos(p, ke, 0), pos(p, ke, 1));
            val(gv)(p, ke) = 1.0 - zs / ztop;
            val(zlev)(p, ke) = zs + (1.0 - zs / ztop) * pos(p, ke, 2);
        }
    }
    mesh.SetGeometricWithVCoord(0, val(gv), val(zlev), val(zero), val(zero));

    MeshField3D dens("DENS_hyd", "kg/m3", mesh), pres("PRES_hyd", "Pa", mesh), PT("PT", "K", mesh);
    MeshField3D Rtot("Rtot", "J/kg/K", mesh), gamma("CPtot_ov_CVtot", "1", mesh), DDENS("DDENS", "kg/m3", mesh);
    hs::CalcBasicStateConstPT(dens, pres, 300.0, 1.0e5, hs::ZCoord::kHeight);
    dens.UpdateHost();
    pres.UpdateHost();
    for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
        for (size_t p = 0; p < np; ++p) {
            const double z = val(zlev)(p, ke), qv = 0.02 * std::exp(-z / 2500.0) * (1.0 + 0.2 * pos(p, ke, 0));
            val(PT)(p, ke) = 300.0 + 4.0e-3 * z + pos(p, ke, 1);
            val(Rtot)(p, ke) = c.Rdry * (1.0 - qv) + c.Rvap * qv;
            val(gamma)(p, ke) = (c.CPdry * (1.0 - qv) + h.CP_VAPOR * qv) / (c.CVdry * (1.0 - qv) + h.CV_VAPOR * qv);
        }
    }
    FElib::data::MeshField2D sfc("SFC_PRES", "Pa", mesh.Mesh2D());
    const auto s2 = sfc.Local(0).val();
    for (size_t ke = 0; ke < s2.extent(1); ++ke) {
        for (size_t p = 0; p < s2.extent(0); ++p) s2(p, ke) = 9.0e4 + 100.0 * static_cast<double>(p + ke);
    }

    std::vector<double> ref(np * static_cast<size_t>(lc.NeA()));
    for (const bool moist : {false, true}) {
        for (const bool with_sfc : {false, true}) {
            const auto* const sp = with_sfc ? &sfc : nullptr;
            if (moist) hs::BuildRhoXYZ(DDENS, dens, pres, PT, Rtot, gamma, sp);
            if (!moist) hs::BuildRhoXYZ(DDENS, dens, pres, PT, sp);
            felib_cmp_moist_f_build_rho(ph, pv, ne[0], ne[1], ne[2], ztop, static_cast<int>(np), lc.NeA(),
                                        static_cast<int>(s2.extent(0)), static_cast<int>(s2.extent(1)), moist,
                                        with_sfc, val(gv).data(),
                                        val(zlev).data(), val(dens).data(), val(pres).data(), val(PT).data(),
                                        val(Rtot).data(), val(gamma).data(), s2.data(), ref.data());
            double err = 0.0;
            for (size_t i = 0; i < n_in; ++i) {
                const double e = std::abs(val(DDENS).data()[i] - ref[i]) / val(dens).data()[i];
                if (!(e <= err)) err = e;
            }
            CheckErr(err, 1e-11, std::string("BuildRhoXYZ: ") + (moist ? "moist" : "dry") +
                                     (with_sfc ? ", SFC_PRES" : "") + " (/ DENS_hyd)");
        }
    }
}

}  // namespace

int main()
{
    ScaleSetup("compare_moist_thermodyn", "test.conf");
    ConstSyncFromFortran();
    const int ret = RunTestMain("compare_moist_thermodyn", [] {
        CompareNode(true);
        const auto h = CompareNode(false);
        CompareSpecificHeat(h);
        CompareBuildRho(h);
    });
    ScaleFinalize();
    return ret;
}
