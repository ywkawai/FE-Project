/*
 * @par Description
 * Comparison of the cloud microphysics (FElib/src_cpp/cloud) with the Fortran version:
 *  - the registration of the tracers of KESSLER through the C binding (RegistMpTracers);
 *  - AtmPhyMpDGMDriver::CalcSchemeTendency with the same calculation in Fortran, where the arrays given to
 *    the scheme are only on the host.
 * Also the laws which the tendencies obey:
 *  - the water is conserved, and the heating is that of the latent heat and the change of the composition;
 *  - the air with cloud water is saturated after the phase changes.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "atmosphere/scale_atmos_saturation.hpp"
#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "cloud/scale_atm_phy_mp_dgm_driver.hpp"
#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::common;
using namespace FElib::test;
namespace at = FElib::atmosphere;
namespace cl = FElib::cloud;
using FElib::data::MeshField3D;
using std::size_t;

extern "C" {
void felib_cmp_mp_f_kessler(int np, int ne, double dt, const double* DENS, const double* PRES, const double* Rtot,
                            const double* CVtot, const double* CPtot, const double* QTRC, double* RHOQ_t, double* RHOH,
                            double* EVAPORATE);
}

namespace {

void CheckErr(double err, double tol, const std::string& what)
{
    std::ostringstream os;
    os << what << ": max relative difference " << err;
    Check(err <= tol, os.str());  // also false for NaN
}

cl::MpTracers TestRegist(const at::HydrometeorTable& h)
{
    CheckThrows([] { cl::MpTypeFromName("SN14"); }, "MP_TYPE which is not supported");
    const auto type = cl::MpTypeFromName("KESSLER");
    TracerRegist("PTracer", "passive", "1");
    const auto t = cl::RegistMpTracers(type);
    Check(t.qs == 1 && t.nwaters == 2 && t.nices == 0 && t.Num() == 3 && TracerNum() == 4,
          "KESSLER has QV and two tracers of the liquid water");
    const char* const names[] = {"QV", "QC", "QR"};
    bool ok = true;
    for (int iq = 0; iq < 3; ++iq) {
        const auto a = TracerGet(t.qs + iq);
        const bool v = iq == 0;
        ok = ok && a.name == names[iq] && a.attr.mass == 1 && a.attr.advc == 1 &&
             a.attr.CV == (v ? h.CV_VAPOR : h.CV_WATER) && a.attr.CP == (v ? h.CP_VAPOR : h.CP_WATER) &&
             a.attr.R == (v ? Const().Rvap : 0.0) && a.attr.ENGI0 == (v ? h.LHV : 0.0);
    }
    Check(ok, "names and attributes of the tracers");
    CheckThrows([&] { cl::RegistMpTracers(type); }, "the tracers are registered twice");
    return t;
}

void CompareKessler(const at::HydrometeorTable& h, const cl::MpTracers& tracers)
{
    const FElib::element::HexahedralElement elem(3, 3, true);
    const FElib::mesh::MeshCubeDom3D mesh(3, 2, 3, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0e4, true, true, false, elem, 1, 1, 1, 1,
                                          0);
    const auto& lc = mesh.LocalMesh(0);
    const size_t np = static_cast<size_t>(elem.Np()), ne = static_cast<size_t>(lc.Ne()), len = np * ne;
    const auto val = [](MeshField3D& f) { return f.Local(0).val().data(); };
    const auto& c = Const();
    const double dt = 6.0;
    const at::Saturation sat(h.Type());

    MeshField3D DDENS("DDENS", "", mesh), DENS_hyd("DENS_hyd", "", mesh), PRES("PRES", "", mesh);
    MeshField3D Rtot("Rtot", "", mesh), CVtot("CVtot", "", mesh), CPtot("CPtot", "", mesh), Qdry("Qdry", "", mesh);
    std::vector<MeshField3D> q, rhoq_t;
    std::vector<at::TracerThermo> thermo;
    for (int iq = 0; iq < 3; ++iq) {
        const auto t = TracerGet(tracers.qs + iq);
        q.emplace_back(t.name, "", mesh);
        rhoq_t.emplace_back(t.name + "_t", "", mesh);
        thermo.push_back({t.attr.mass != 0, t.attr.R, t.attr.CV, t.attr.CP});
    }
    // Relative humidity of 40 to 130 %; a third of the nodes without cloud, a quarter without rain, and
    // some with a slightly negative cloud water.
    std::vector<double> temp(len);
    for (size_t i = 0; i < len; ++i) {
        const double x = static_cast<double>(i), z = lc.pos_en().data()[i + 2 * np * lc.pos_en().extent(1)];
        temp[i] = 302.0 - 6.0e-3 * z + 2.0 * std::sin(0.7 * x);
        val(PRES)[i] = 1.0e5 * std::exp(-z / 8.0e3);
        val(q[0])[i] = sat.Pres2QsatAll(temp[i], val(PRES)[i]) * (0.85 + 0.45 * std::sin(1.3 * x));
        val(q[1])[i] = i % 3 == 0 ? 0.0 : i % 17 == 1 ? -1.0e-9 : 2.0e-3 * (1.0 + std::sin(2.1 * x));
        val(q[2])[i] = i % 4 == 0 ? 0.0 : 3.0e-3 * (1.0 + std::sin(0.9 * x));
    }
    for (auto& f : q) f.UpdateDevice();
    at::CalcSpecificHeat(Qdry, Rtot, CVtot, CPtot, {&q[0], &q[1], &q[2]}, thermo);
    for (auto* f : {&Rtot, &CVtot, &CPtot}) f->UpdateHost();
    std::vector<double> dens(len), qf(3 * len), ref_q(3 * len), ref_h(len), ref_e(len);
    for (size_t i = 0; i < len; ++i) {
        const double d = val(PRES)[i] / (val(Rtot)[i] * temp[i]);
        val(DENS_hyd)[i] = 0.99 * d;
        val(DDENS)[i] = d - val(DENS_hyd)[i];
        dens[i] = val(DENS_hyd)[i] + val(DDENS)[i];
        for (size_t iq = 0; iq < 3; ++iq) qf[i + len * iq] = val(q[iq])[i];
    }
    for (auto* f : {&PRES, &DENS_hyd, &DDENS}) f->UpdateDevice();
    felib_cmp_mp_f_kessler(static_cast<int>(np), static_cast<int>(ne), dt, dens.data(), val(PRES), val(Rtot),
                           val(CVtot), val(CPtot), qf.data(), ref_q.data(), ref_h.data(), ref_e.data());

    MeshField3D RHOH("RHOH", "", mesh), EVAP("EVAPORATE", "", mesh);
    cl::DriverMpParams params;
    params.tracers = tracers;
    params.hydro = h;
    CheckThrows([&] { cl::AtmPhyMpDGMDriver(mesh, params); }, "no time step");
    params.dtsec = dt;
    cl::AtmPhyMpDGMDriver driver(mesh, params);
    const cl::MpTends tend{RHOH, EVAP, {&rhoq_t[0], &rhoq_t[1], &rhoq_t[2]}};
    CheckThrows([&] { driver.CalcSchemeTendency(tend, {DDENS, DENS_hyd, PRES, Rtot, CVtot, CPtot, {&q[0]}}); },
                "too few tracers");
    const std::vector<double> pres(val(PRES), val(PRES) + len);
#ifdef _OPENACC
    // the scheme must use the arrays on the device
    std::fill(val(PRES), val(PRES) + len, std::numeric_limits<double>::quiet_NaN());
#endif
    driver.CalcSchemeTendency(tend, {DDENS, DENS_hyd, PRES, Rtot, CVtot, CPtot, {&q[0], &q[1], &q[2]}});
    for (auto* f : {&rhoq_t[0], &rhoq_t[1], &rhoq_t[2], &RHOH, &EVAP}) f->UpdateHost();

    const auto err = [len](const double* a, const double* b) {
        double e = 0.0, m = 0.0;
        for (size_t i = 0; i < len; ++i) {
            m = std::max(m, std::abs(b[i]));
            if (!(std::abs(a[i] - b[i]) <= e)) e = std::abs(a[i] - b[i]);
        }
        return m > 0.0 ? e / m : 1.0;  // the tendencies must not be zero
    };
    for (size_t iq = 0; iq < 3; ++iq) CheckErr(err(val(rhoq_t[iq]), &ref_q[len * iq]), 1e-12, rhoq_t[iq].VarName());
    CheckErr(err(val(RHOH), ref_h.data()), 1e-12, "RHOH");
    CheckErr(err(val(EVAP), ref_e.data()), 1e-12, "EVAPORATE");

    std::vector<double> heat(len), water(len), minus_qv(len);
    double e_sat = 0.0;
    size_t n_sat = 0;
    bool nonneg = true;
    for (size_t i = 0; i < len; ++i) {
        double cp_t = 0.0, cv_t = 0.0;
        for (size_t iq = 0; iq < 3; ++iq) {
            cp_t += thermo[iq].CP * val(rhoq_t[iq])[i] / dens[i];
            cv_t += thermo[iq].CV * val(rhoq_t[iq])[i] / dens[i];
        }
        const double cp = val(CPtot)[i], cv = val(CVtot)[i], qv_t = val(rhoq_t[0])[i];
        heat[i] = -h.LHV * qv_t -
                  (cp_t + std::log(pres[i] / c.PRE00) * (cv / cp * cp_t - cv_t)) * pres[i] / val(Rtot)[i];
        water[i] = val(rhoq_t[1])[i] + val(rhoq_t[2])[i];
        minus_qv[i] = -qv_t;
        const double qv1 = qf[i] + qv_t * dt / dens[i], qc1 = qf[i + len] + val(rhoq_t[1])[i] * dt / dens[i];
        if (qf[i + len] >= 0.0 && qc1 < -1e-15) nonneg = false;
        if (qc1 > 1e-6) {
            const double t1 = (temp[i] * cv - h.LHV * qv_t * dt / dens[i]) / (cv + cv_t * dt);
            e_sat = std::max(e_sat, std::abs(dens[i] * qv1 * c.Rvap * t1 / sat.PsatLiq(t1) - 1.0));
            ++n_sat;
        }
    }
    CheckErr(err(water.data(), minus_qv.data()), 1e-13, "the water is conserved");
    CheckErr(err(val(RHOH), heat.data()), 1e-9, "RHOH is the heating by the latent heat and the composition");
    Check(nonneg, "the cloud water does not become negative");
    Check(n_sat > len / 10 && n_sat < len, "nodes with and without cloud after the adjustment");
    CheckErr(e_sat, 1e-6, "the air with cloud water is saturated");
}

}  // namespace

int main()
{
    ScaleSetup("compare_microphysics", "test.conf");
    ConstSyncFromFortran();
    const int ret = RunTestMain("compare_microphysics", [] {
        const auto h = AtmosMoistSetup();
        CompareKessler(h, TestRegist(h));
    });
    ScaleFinalize();
    return ret;
}
