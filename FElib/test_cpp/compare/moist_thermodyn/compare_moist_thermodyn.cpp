/*
 * @par Description
 * Comparison of the moist thermodynamics (FElib/src_cpp/atmosphere) with the SCALE library, for the two
 * values of CONST_THERMODYN_TYPE and limits of the temperature that are not the defaults (test.conf):
 *  - the setup and the registration of QV through the C binding (AtmosMoistSetup, HydrometeorRegistQV);
 *  - the latent heat, the saturation vapor pressure and the saturation specific humidity;
 *  - the specific heats of the moist air with vapor, liquid water and a passive tracer.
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
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::common;
using namespace FElib::test;
namespace at = FElib::atmosphere;
using FElib::data::MeshField3D;

extern "C" {
void felib_cmp_moist_f_set_type(int exact);
void felib_cmp_moist_f_get_state(int* dry, int* iqv, double* tbl);
void felib_cmp_moist_f_node(double temp, double pres, double qdry, double* out);
void felib_cmp_moist_f_specific_heat(int n, int nq, const double* q, double* out);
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
    double tbl[5];
    felib_cmp_moist_f_get_state(&dry, &iqv, tbl);
    Check(h.CV_VAPOR == tbl[0] && h.CP_VAPOR == tbl[1] && h.CV_WATER == tbl[2] && h.CP_WATER == tbl[3] &&
              h.LHV == tbl[4],
          type + "specific heats and LHV are the same");

    const char* const names[] = {"LHV", "alpha", "psat_liq", "psat_ice", "psat_all", "qsat_all", "qsat_all (qdry)"};
    if (exact) {
        const auto e = at::ExactHydrometeorTable();
        Check(h.CV_VAPOR == e.CV_VAPOR && h.CP_VAPOR == e.CP_VAPOR && h.CV_WATER == e.CV_WATER &&
                  h.CP_WATER == e.CP_WATER && h.LHV == e.LHV && h.LHV0 == e.LHV0 && h.TEM00 == e.TEM00 &&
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
    return h;
}

//! @param h the present table of the SCALE library
void CompareSpecificHeat(const at::HydrometeorTable& h)
{
    int dry = 0, iqv = 0;
    double tbl[5];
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

}  // namespace

int main()
{
    ScaleSetup("compare_moist_thermodyn", "test.conf");
    ConstSyncFromFortran();
    const int ret = RunTestMain("compare_moist_thermodyn", [] {
        CompareNode(true);
        CompareSpecificHeat(CompareNode(false));
    });
    ScaleFinalize();
    return ret;
}
