/*
 * @par Description
 * Comparison of the cloud microphysics and macrophysics (FElib/src_cpp/cloud) with the Fortran version:
 *  - the registration of the tracers of KESSLER and TOMITA08 (RegistMpTracers) and of LSCOND (RegistMacTracers)
 *    through the C binding;
 *  - for each, CalcTendency of AtmPhyMpDGMDriver or AtmPhyMacDGMDriver without and with the precipitation, with the
 *    same calculation in Fortran, where the arrays given to the scheme are only on the host;
 *  - Sedimentation with liquid water and ice over a topography, for a short and a long time step, and
 *    CondensateRemoval.
 * Also the laws which the tendencies obey:
 *  - the water is conserved, and the heating is that of the latent heat and the change of the composition;
 *  - with KESSLER, the air with cloud water is saturated after the phase changes;
 *  - with LSCOND, the air in which the vapor condenses becomes nearly saturated, and the mass which the columns lose
 *    is that of the rain at the surface.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "atmosphere/scale_atmos_saturation.hpp"
#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "cloud/scale_atm_phy_mac_dgm_driver.hpp"
#include "cloud/scale_atm_phy_mp_dgm_driver.hpp"
#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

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
void felib_cmp_mp_f_kessler_vterm(int ka, const double* DENS, const double* RHOQ, const double* REF_DENS,
                                  double* vterm);
void felib_cmp_mp_f_tomita08(int np2, int nv, int nez, int ne2, double dt, const double* DENS, const double* PRES,
                             const double* Rtot, const double* CVtot, const double* CPtot, const double* QTRC,
                             double* RHOQ_t, double* RHOH, double* EVAPORATE);
void felib_cmp_mp_f_tomita08_vterm(int ka, const double* DENS, const double* TEMP, const double* RHOQ,
                                   double* vterm);
void felib_cmp_mp_f_reset_tracers();
void felib_cmp_mp_f_lscond(int np, int ne, double dt, const double* DENS, const double* PRES, const double* Rtot,
                           const double* CVtot, const double* CPtot, const double* QTRC, double* RHOQ_t, double* RHOH);
void felib_cmp_mp_f_sedimentation(int porder_h, int porder_v, int NeGX, int NeGY, int NeGZ, double zmax, int np,
                                  int nea, int ne, int np2, int ne2, int nl, int ni, int nstep, double dt,
                                  const double* GsqrtV, const double* zlev, double* state, double* RHOQ,
                                  const double* vterm, const double* mom, double* mom_t, double* FLX_hydro, double* sflx);
}

namespace {

void CheckErr(double err, double tol, const std::string& what)
{
    std::ostringstream os;
    os << what << ": max relative difference " << err;
    Check(err <= tol, os.str());  // also false for NaN
}

constexpr int kPh = 3, kPv = 3, kNe[3] = {3, 2, 3};
constexpr double kZtop = 1.0e4;

FElib::mesh::MeshCubeDom3D MakeMesh(const FElib::element::HexahedralElement& elem)
{
    return FElib::mesh::MeshCubeDom3D(kNe[0], kNe[1], kNe[2], 0.0, 1.0, 0.0, 1.0, 0.0, kZtop, true, true, false, elem,
                                      1, 1, 1, 1, 0);
}

double* Val(MeshField3D& f) { return f.Local(0).val().data(); }

//! The maximum difference relative to the maximum of b, over n values from the beginning.
double RelMax(const double* a, const double* b, size_t n)
{
    double e = 0.0, m = 0.0;
    for (size_t i = 0; i < n; ++i) {
        m = std::max(m, std::abs(b[i]));
        if (!(std::abs(a[i] - b[i]) <= e)) e = std::abs(a[i] - b[i]);
    }
    return m > 0.0 ? e / m : 1.0;  // the values must not be all zero
}

//! The state and the results of felib_cmp_mp_f_sedimentation.
struct SedRef {
    std::vector<double> gsqrtv, zlev, state, rhoq, vterm, mom, mom_t, flx, sflx;

    void Calc(const FElib::mesh::LocalMesh3D& lc, int nl, int ni, int nstep, double dt)
    {
        const size_t np = lc.pos_en().extent(0), ne = static_cast<size_t>(lc.Ne());
        const size_t np2 = static_cast<size_t>(lc.RefElem3D().Nfp_v()), ne2 = static_cast<size_t>(lc.Ne2D());
        if (gsqrtv.empty()) gsqrtv.assign(np * static_cast<size_t>(lc.NeA()), 1.0);
        zlev.assign(lc.zlev().data(), lc.zlev().data() + np * ne);
        mom_t.resize(3 * np * ne);
        flx.resize(np * ne);
        sflx.resize(3 * np2 * ne2);
        felib_cmp_mp_f_sedimentation(kPh, kPv, kNe[0], kNe[1], kNe[2], kZtop, static_cast<int>(np), lc.NeA(), lc.Ne(),
                                     static_cast<int>(np2), lc.Ne2D(), nl, ni, nstep, dt, gsqrtv.data(), zlev.data(),
                                     state.data(), rhoq.data(), vterm.data(), mom.data(), mom_t.data(), flx.data(),
                                     sflx.data());
    }
};

enum class Scheme { kKessler, kTomita08, kLscond };

cl::CloudTracers Regist(Scheme scheme)
{
    if (scheme == Scheme::kLscond) return cl::RegistMacTracers(cl::MacTypeFromName("LSCOND"));
    return cl::RegistMpTracers(cl::MpTypeFromName(scheme == Scheme::kKessler ? "KESSLER" : "TOMITA08"));
}

//! The driver of the scheme: that of the microphysics or the macrophysics.
class Driver {
public:
    Driver(const FElib::mesh::MeshBase3D& mesh, const at::HydrometeorTable& h, Scheme scheme,
           const cl::CloudTracers& tracers, double dt, bool precipitation, int nstep)
    {
        if (scheme == Scheme::kLscond) {
            mac_ = std::make_unique<cl::AtmPhyMacDGMDriver>(
                mesh, cl::DriverMacParams{cl::MacType::kLscond, tracers, dt, h, precipitation});
        } else {
            const auto type = scheme == Scheme::kKessler ? cl::MpType::kKessler : cl::MpType::kTomita08;
            mp_ = std::make_unique<cl::AtmPhyMpDGMDriver>(
                mesh, cl::DriverMpParams{type, tracers, dt, h, precipitation, nstep});
        }
    }

    void CalcTendency(const cl::CloudTends& tend, const cl::CloudSfcFluxes& sflx, const cl::CloudInput& in)
    {
        if (mac_) {
            mac_->CalcTendency(tend, sflx, in);
        } else {
            mp_->CalcTendency(tend, sflx, in);
        }
    }

    const MeshField3D& TerminalVelocity(int i) const { return mp_->TerminalVelocity(i); }

private:
    std::unique_ptr<cl::AtmPhyMpDGMDriver> mp_;
    std::unique_ptr<cl::AtmPhyMacDGMDriver> mac_;
};

cl::CloudTracers TestRegist(const at::HydrometeorTable& h, Scheme type)
{
    std::vector<std::string> names{"QV", "QC"};
    if (type != Scheme::kLscond) names.push_back("QR");
    if (type == Scheme::kTomita08) names.insert(names.end(), {"QI", "QS", "QG"});
    const int nq = static_cast<int>(names.size()), nl = std::min(nq - 1, 2);
    TracerRegist("PTracer", "passive", "1");
    const auto t = Regist(type);
    Check(t.qs == 1 && t.nwaters == nl && t.nices == nq - 1 - nl && t.Num() == nq && TracerNum() == nq + 1,
          "QV, tracers of the liquid water: " + std::to_string(nl) + ", those of the ice: " + std::to_string(nq - 1 - nl));
    bool ok = true;
    for (int iq = 0; iq < nq; ++iq) {
        const auto a = TracerGet(t.qs + iq);
        const bool v = iq == 0, ice = iq > 2;
        ok = ok && a.name == names[static_cast<size_t>(iq)] && a.attr.mass == 1 && a.attr.advc == 1 &&
             a.attr.CV == (v ? h.CV_VAPOR : ice ? h.CV_ICE : h.CV_WATER) &&
             a.attr.CP == (v ? h.CP_VAPOR : ice ? h.CP_ICE : h.CP_WATER) &&
             a.attr.R == (v ? Const().Rvap : 0.0) && a.attr.ENGI0 == (v ? h.LHV : ice ? -h.LHF : 0.0);
    }
    Check(ok, "names and attributes of the tracers");
    CheckThrows([&] { Regist(type); }, "the tracers are registered twice");
    return t;
}

void CompareScheme(const at::HydrometeorTable& h, Scheme type, const cl::CloudTracers& tracers)
{
    const bool kessler = type == Scheme::kKessler, lscond = type == Scheme::kLscond;
    const size_t nq = static_cast<size_t>(tracers.Num()), nhyd = nq - 1;
    const FElib::element::HexahedralElement elem(kPh, kPv, true);
    const auto mesh = MakeMesh(elem);
    const auto& lc = mesh.LocalMesh(0);
    const size_t np = static_cast<size_t>(elem.Np()), ne = static_cast<size_t>(lc.Ne()), len = np * ne;
    const auto& c = Const();
    const double dt = 6.0;
    const at::Saturation sat(h.Type());

    MeshField3D DDENS("DDENS", "", mesh), DENS_hyd("DENS_hyd", "", mesh), PRES("PRES", "", mesh);
    MeshField3D Rtot("Rtot", "", mesh), CVtot("CVtot", "", mesh), CPtot("CPtot", "", mesh), Qdry("Qdry", "", mesh);
    std::vector<MeshField3D> q, rhoq_t;
    std::vector<at::TracerThermo> thermo;
    for (int iq = 0; iq < tracers.Num(); ++iq) {
        const auto t = TracerGet(tracers.qs + iq);
        q.emplace_back(t.name, "", mesh);
        rhoq_t.emplace_back(t.name + "_t", "", mesh);
        thermo.push_back({t.attr.mass != 0, t.attr.R, t.attr.CV, t.attr.CP});
    }
    // Relative humidity of 40 to 130 %; a third of the nodes without cloud, a quarter without rain, and
    // some with a slightly negative cloud water. The ice: in a half of the nodes, also where it is warm.
    std::vector<double> temp(len);
    for (size_t i = 0; i < len; ++i) {
        const double x = static_cast<double>(i), z = lc.pos_en().data()[i + 2 * np * lc.pos_en().extent(1)];
        temp[i] = 302.0 - 6.0e-3 * z + 2.0 * std::sin(0.7 * x);
        Val(PRES)[i] = 1.0e5 * std::exp(-z / 8.0e3);
        Val(q[0])[i] = sat.Pres2QsatAll(temp[i], Val(PRES)[i]) * (0.85 + 0.45 * std::sin(1.3 * x));
        Val(q[1])[i] = i % 3 == 0 ? 0.0 : i % 17 == 1 ? -1.0e-9 : 2.0e-3 * (1.0 + std::sin(2.1 * x));
        if (nq > 2) Val(q[2])[i] = i % 4 == 0 ? 0.0 : 3.0e-3 * (1.0 + std::sin(0.9 * x));
        for (size_t iq = 3; iq < nq; ++iq) {
            const double y = static_cast<double>(iq);
            Val(q[iq])[i] = std::sin(1.1 * x + 2.0 * y) > 0.0 ? 1.0e-3 * (1.0 + std::sin((0.4 + 0.3 * y) * x)) : 0.0;
        }
    }
    for (auto& f : q) f.UpdateDevice();
    std::vector<const MeshField3D*> q_ptr;
    std::vector<MeshField3D*> rhoq_t_ptr;
    for (size_t iq = 0; iq < nq; ++iq) {
        q_ptr.push_back(&q[iq]);
        rhoq_t_ptr.push_back(&rhoq_t[iq]);
    }
    at::CalcSpecificHeat(Qdry, Rtot, CVtot, CPtot, q_ptr, thermo);
    for (auto* f : {&Rtot, &CVtot, &CPtot}) f->UpdateHost();
    std::vector<double> dens(len), qf(nq * len), ref_q(nq * len), ref_h(len), ref_e(len);
    for (size_t i = 0; i < len; ++i) {
        const double d = Val(PRES)[i] / (Val(Rtot)[i] * temp[i]);
        Val(DENS_hyd)[i] = 0.99 * d;
        Val(DDENS)[i] = d - Val(DENS_hyd)[i];
        dens[i] = Val(DENS_hyd)[i] + Val(DDENS)[i];
        for (size_t iq = 0; iq < nq; ++iq) qf[i + len * iq] = Val(q[iq])[i];
    }
    for (auto* f : {&PRES, &DENS_hyd, &DDENS}) f->UpdateDevice();
    if (kessler) {
        felib_cmp_mp_f_kessler(static_cast<int>(np), static_cast<int>(ne), dt, dens.data(), Val(PRES), Val(Rtot),
                               Val(CVtot), Val(CPtot), qf.data(), ref_q.data(), ref_h.data(), ref_e.data());
    } else if (lscond) {
        felib_cmp_mp_f_lscond(static_cast<int>(np), static_cast<int>(ne), dt, dens.data(), Val(PRES), Val(Rtot),
                              Val(CVtot), Val(CPtot), qf.data(), ref_q.data(), ref_h.data());
    } else {
        felib_cmp_mp_f_tomita08(elem.Nfp_v(), elem.Nnode_v(), kNe[2], lc.Ne2D(), dt, dens.data(), Val(PRES), Val(Rtot),
                                Val(CVtot), Val(CPtot), qf.data(), ref_q.data(), ref_h.data(), ref_e.data());
    }

    MeshField3D RHOH("RHOH", "", mesh), EVAP("EVAPORATE", "", mesh);
    CheckThrows([&] { Driver(mesh, h, type, tracers, 0.0, false, 1); }, "no time step");
    Driver driver(mesh, h, type, tracers, dt, false, 1);
    MeshField3D DENS_t("DENS_t", "", mesh);
    std::vector<MeshField3D> mom, mom_t;
    for (int k = 0; k < 3; ++k) {
        mom.emplace_back("MOM" + std::to_string(k), "", mesh);
        mom_t.emplace_back("MOM_t" + std::to_string(k), "", mesh);
        for (size_t i = 0; i < len; ++i) Val(mom.back())[i] = 5.0 * std::sin(0.013 * static_cast<double>(i) + k);
        mom.back().UpdateDevice();
    }
    FElib::data::MeshField2D rain("RAIN", "", mesh.Mesh2D()), snow("SNOW", "", mesh.Mesh2D()),
        engi("ENGI", "", mesh.Mesh2D());
    const cl::CloudSfcFluxes sflx{rain, snow, engi};
    const cl::CloudTends tend{DENS_t, mom_t[0], mom_t[1], mom_t[2], RHOH, EVAP, rhoq_t_ptr};
    const auto input = [&](std::vector<const MeshField3D*> tracer_fields) {
        return cl::CloudInput{DDENS, mom[0], mom[1], mom[2], DENS_hyd, PRES, Rtot, CVtot, CPtot, tracer_fields};
    };
    CheckThrows([&] { driver.CalcTendency(tend, sflx, input({&q[0]})); }, "too few tracers");
    const std::vector<double> pres(Val(PRES), Val(PRES) + len);
#ifdef _OPENACC
    // the scheme must use the arrays on the device
    std::fill(Val(PRES), Val(PRES) + len, std::numeric_limits<double>::quiet_NaN());
#endif
    driver.CalcTendency(tend, sflx, input(q_ptr));
    for (auto* f : rhoq_t_ptr) f->UpdateHost();
    RHOH.UpdateHost();
    EVAP.UpdateHost();

    const auto err = [len](const double* a, const double* b) { return RelMax(a, b, len); };
    for (size_t iq = 0; iq < nq; ++iq) CheckErr(err(Val(rhoq_t[iq]), &ref_q[len * iq]), 1e-12, rhoq_t[iq].VarName());
    CheckErr(err(Val(RHOH), ref_h.data()), 1e-12, "RHOH");
    if (lscond) {
        Check(std::all_of(Val(EVAP), Val(EVAP) + len, [](double v) { return v == 0.0; }), "EVAPORATE is zero");
    } else {
        CheckErr(err(Val(EVAP), ref_e.data()), 1e-12, "EVAPORATE");
    }

    std::vector<double> heat(len), water(len), minus_qv(len);
    double e_sat = 0.0;
    size_t n_sat = 0;
    bool nonneg = true;
    for (size_t i = 0; i < len; ++i) {
        double cp_t = 0.0, cv_t = 0.0;
        double hyd_t = 0.0, ice_t = 0.0;
        for (size_t iq = 1; iq < nq; ++iq) (iq < 3 ? hyd_t : ice_t) += Val(rhoq_t[iq])[i];
        for (size_t iq = 0; iq < nq; ++iq) {
            cp_t += thermo[iq].CP * Val(rhoq_t[iq])[i] / dens[i];
            cv_t += thermo[iq].CV * Val(rhoq_t[iq])[i] / dens[i];
        }
        const double cp = Val(CPtot)[i], cv = Val(CVtot)[i], qv_t = Val(rhoq_t[0])[i];
        heat[i] = -h.LHV * qv_t + h.LHF * ice_t -
                  (cp_t + std::log(pres[i] / c.PRE00) * (cv / cp * cp_t - cv_t)) * pres[i] / Val(Rtot)[i];
        water[i] = hyd_t + ice_t;
        minus_qv[i] = -qv_t;
        const double qv1 = qf[i] + qv_t * dt / dens[i], qc1 = qf[i + len] + Val(rhoq_t[1])[i] * dt / dens[i];
        if (qf[i + len] >= 0.0 && qc1 < -1e-15) nonneg = false;
        if (lscond ? Val(rhoq_t[1])[i] > 0.0 : qc1 > 1e-6) {
            const double t1 = (temp[i] * cv - h.LHV * qv_t * dt / dens[i]) / (cv + cv_t * dt);
            e_sat = std::max(e_sat, std::abs(dens[i] * qv1 * c.Rvap * t1 / sat.PsatLiq(t1) - 1.0));
            ++n_sat;
        }
    }
    CheckErr(err(water.data(), minus_qv.data()), kessler ? 1e-13 : 1e-12, "the water is conserved");
    CheckErr(err(Val(RHOH), heat.data()), 1e-9, "RHOH is the heating by the latent heat and the composition");
    Check(nonneg, "the cloud water does not become negative");
    if (kessler || lscond) {
        Check(n_sat > len / 10 && n_sat < len, "nodes with and without cloud after the adjustment");
        CheckErr(e_sat, lscond ? 0.05 : 1e-6,
                 lscond ? "the air with condensation is nearly saturated" : "the air with cloud water is saturated");
    }

    // with the precipitation
    const auto& lm = mesh.LocalMesh(0);
    const size_t ne2 = static_cast<size_t>(lm.Ne2D()), np2 = static_cast<size_t>(elem.Nfp_v()), nv = np / np2;
    SedRef ref;
    ref.state.resize(4 * len);
    ref.rhoq.resize(nhyd * len);
    ref.vterm.resize(nhyd * len);
    ref.mom.resize(3 * len);
    for (size_t i = 0; i < len; ++i) {
        ref.state[i] = dens[i];
        ref.state[i + len] = Val(CPtot)[i];
        ref.state[i + 2 * len] = Val(CVtot)[i];
        ref.state[i + 3 * len] = pres[i] / Val(Rtot)[i] * Val(CVtot)[i];
        for (size_t k = 0; k < nhyd; ++k) {
            const size_t j = i + (k + 1) * len;
            ref.rhoq[i + k * len] = dens[i] * qf[j] + ref_q[j] * dt;
        }
        for (size_t k = 0; k < 3; ++k) ref.mom[i + k * len] = Val(mom[k])[i];
    }
    const size_t ka = nv * static_cast<size_t>(kNe[2]);
    std::vector<double> d1(ka), q1(nhyd * ka), r1(ka), t1(ka), v1(nhyd * ka);
    const auto node = [=](size_t h, size_t ke2, size_t k) { return h + np2 * (k % nv) + np * (ke2 + ne2 * (k / nv)); };
    for (size_t ke2 = 0; ke2 < ne2; ++ke2) {
        for (size_t h = 0; h < np2; ++h) {
            for (size_t k = 0; k < ka; ++k) {
                const size_t i = node(h, ke2, k);
                d1[k] = dens[i];
                r1[k] = Val(DENS_hyd)[i];
                t1[k] = pres[i] / (dens[i] * Val(Rtot)[i]);
                for (size_t iq = 0; iq < nhyd; ++iq) q1[k + iq * ka] = ref.rhoq[i + iq * len];
            }
            if (lscond) {
                std::fill(v1.begin(), v1.end(), 0.0);
            } else if (kessler) {
                felib_cmp_mp_f_kessler_vterm(static_cast<int>(ka), d1.data(), q1.data(), r1.data(), v1.data());
            } else {
                felib_cmp_mp_f_tomita08_vterm(static_cast<int>(ka), d1.data(), t1.data(), q1.data(), v1.data());
            }
            for (size_t k = 0; k < ka; ++k) {
                for (size_t iq = 0; iq < nhyd; ++iq) ref.vterm[node(h, ke2, k) + iq * len] = v1[k + iq * ka];
            }
        }
    }
    const SedRef before = ref;
    ref.Calc(lm, tracers.nwaters, tracers.nices, lscond ? 0 : 2, dt);
    for (size_t i = 0; i < len; ++i) {
        const double cp = Val(CPtot)[i], cv = Val(CVtot)[i], rt = Val(Rtot)[i];
        const double cp_t = (ref.state[i + len] - cp) / dt, cv_t = (ref.state[i + 2 * len] - cv) / dt;
        for (size_t k = 0; k < nhyd * len; k += len) ref_q[i + k + len] += (ref.rhoq[i + k] - before.rhoq[i + k]) / dt;
        ref_h[i] += (ref.state[i + 3 * len] - before.state[i + 3 * len]) / dt -
                    (cp_t + std::log(pres[i] / c.PRE00) * (cv / cp * cp_t - cv_t)) * pres[i] / rt;
        ref_e[i] = (ref.state[i] - dens[i]) / dt;
    }
    if (!lscond) {
        CheckThrows([&] { Driver(mesh, h, type, tracers, dt, true, 0); }, "no step of the sedimentation");
    }
    Driver driver_p(mesh, h, type, tracers, dt, true, 2);
    driver_p.CalcTendency(tend, sflx, input(q_ptr));
    for (auto* f : {&RHOH, &DENS_t}) f->UpdateHost();
    for (auto* v : {&rhoq_t, &mom_t}) {
        for (auto& g : *v) g.UpdateHost();
    }
    for (auto* f : {&rain, &snow, &engi}) f->UpdateHost();
    const std::string pr = "precipitation, ";
    for (size_t iq = 0; iq < (lscond ? 0 : nhyd); ++iq) {
        MeshField3D vt("Vterm", "", mesh);
        const double* const a = driver_p.TerminalVelocity(static_cast<int>(iq)).Local(0).DeviceData().val.data();
        double* const b = vt.Local(0).DeviceData().val.data();
        FElib::utility::ParallelFor(len, [=](size_t i) { b[i] = a[i]; });
        FElib::utility::Fence();
        vt.UpdateHost();
        const std::string what = pr + "terminal velocity of " + q[iq + 1].VarName();
        if (iq == 0) {
            Check(std::all_of(Val(vt), Val(vt) + len, [](double v) { return v == 0.0; }), what + " is zero");
        } else {
            CheckErr(err(Val(vt), &ref.vterm[len * iq]), 1e-12, what);
        }
    }
    for (size_t iq = 0; iq < nq; ++iq) {
        CheckErr(err(Val(rhoq_t[iq]), &ref_q[len * iq]), 1e-11, pr + rhoq_t[iq].VarName());
    }
    CheckErr(err(Val(RHOH), ref_h.data()), 1e-10, pr + "RHOH");
    CheckErr(err(Val(DENS_t), ref_e.data()), 1e-10, pr + "DENS_t");
    for (size_t k = 0; k < 3; ++k) CheckErr(err(Val(mom_t[k]), &ref.mom_t[len * k]), 1e-11, pr + mom_t[k].VarName());
    CheckErr(RelMax(rain.Local(0).val().data(), &ref.sflx[0], np2 * ne2), 1e-11, pr + "RAIN");
    const size_t n2 = np2 * ne2;
    for (size_t i = 0; i < n2; ++i) ref.sflx[i + 2 * n2] -= h.LHF * ref.sflx[i + n2];
    if (tracers.nices > 0) CheckErr(RelMax(snow.Local(0).val().data(), &ref.sflx[n2], n2), 1e-11, pr + "SNOW");
    CheckErr(RelMax(engi.Local(0).val().data(), &ref.sflx[2 * n2], n2), 1e-11, pr + "ENGI");
    if (lscond) {
        const auto w3 = elem.IntWeightLgl();
        std::vector<double> loss(n2, 0.0), flux(n2);
        for (size_t i = 0; i < len; ++i) {
            const size_t p = i % np, ke = i / np;  // the horizontal weight is that of the bottom nodes
            loss[p % np2 + np2 * (ke % ne2)] += w3(p) / w3(p % np2) * lm.J()(p, ke) * Val(DENS_t)[i];
        }
        const double c1 = 2.0 / (nv * (nv - 1.0));  // the vertical weight of the bottom nodes
        for (size_t i = 0; i < n2; ++i) flux[i] = rain.Local(0).val().data()[i] * lm.J()(i % np2, i / np2);
        const double jz = 0.5 * kZtop / kNe[2];
        for (double& v : loss) v *= c1 * jz;
        CheckErr(RelMax(flux.data(), loss.data(), n2), 1e-11, pr + "the mass which the columns lose is RAIN");
    }
}

//! Two hydrometeors of the liquid water and three of the ice, as TOMITA08, in smooth and in discontinuous
//! distributions.
void CompareSedimentation(const at::HydrometeorTable& h)
{
    const FElib::element::HexahedralElement elem(kPh, kPv, true);
    auto mesh = MakeMesh(elem);
    const auto& lc = mesh.LocalMesh(0);
    const auto pos = lc.pos_en();
    const size_t np = pos.extent(0), ne = static_cast<size_t>(lc.Ne()), len = np * ne;
    const size_t len2 = static_cast<size_t>(elem.Nfp_v() * lc.Ne2D());
    MeshField3D gv("GsqrtV", "", mesh), zlev("zlev", "", mesh), zero("zero", "", mesh);
    const auto val2 = [](MeshField3D& f) { return f.Local(0).val(); };
    for (size_t ke = 0; ke < ne; ++ke) {
        for (size_t p = 0; p < np; ++p) {
            const double zs = 800.0 * (1.0 + std::sin(5.0 * pos(p, ke, 0)) * std::cos(4.0 * pos(p, ke, 1)));
            val2(gv)(p, ke) = 1.0 - zs / kZtop;
            val2(zlev)(p, ke) = zs + val2(gv)(p, ke) * pos(p, ke, 2);
        }
    }
    for (size_t ke = ne; ke < val2(gv).extent(1); ++ke) {
        for (size_t p = 0; p < np; ++p) val2(gv)(p, ke) = 1.0;
    }
    mesh.SetGeometricWithVCoord(0, val2(gv), val2(zlev), val2(zero), val2(zero));

    const int nl = 2, ni = 3;
    cl::Sedimentation sed(mesh, h, nl, ni);
    const cl::CondensateRemoval removal(mesh, h, nl, ni);
    std::vector<MeshField3D> f, rhoq, vterm, mom_t;  // f: DENS, CPtot, CVtot, RHOE, TEMP, FLX_hydro, MOM*
    for (const char* name : {"DENS", "CPtot", "CVtot", "RHOE", "TEMP", "FLX_hydro", "MOMX", "MOMY", "MOMZ"}) {
        f.emplace_back(name, "", mesh);
    }
    for (int iq = 0; iq < nl + ni; ++iq) {
        rhoq.emplace_back("RHOQ" + std::to_string(iq), "", mesh);
        vterm.emplace_back("vterm" + std::to_string(iq), "", mesh);
    }
    for (const char* name : {"MOMX_t", "MOMY_t", "MOMZ_t"}) mom_t.emplace_back(name, "", mesh);

    for (const double dt : {10.0, 2000.0, 30.0}) {
        const bool remove = dt == 30.0;
        SedRef ref;
        ref.gsqrtv.assign(val2(gv).data(), val2(gv).data() + val2(gv).size());
        ref.state.resize(4 * len);
        ref.rhoq.resize(static_cast<size_t>(nl + ni) * len);
        ref.vterm.resize(ref.rhoq.size());
        ref.mom.resize(3 * len);
        for (size_t i = 0; i < len; ++i) {
            const double z = pos.data()[i + 2 * len], x = pos.data()[i], r = static_cast<double>(i);
            const double temp = 300.0 - 6.0e-3 * z;
            ref.state[i] = 1.1 * std::exp(-z / 9.0e3);
            ref.state[i + len] = 1010.0 + std::sin(r);
            ref.state[i + 2 * len] = 720.0 + std::cos(r);
            ref.state[i + 3 * len] = ref.state[i] * ref.state[i + 2 * len] * temp;
            for (size_t k = 0; k < static_cast<size_t>(nl + ni); ++k) {
                const double w = static_cast<double>(k);
                ref.rhoq[i + k * len] = 1.0e-3 * (k % 2 == 0 ? 1.0 + std::sin(1.0e-3 * z + 3.0 * x + w)
                                                             : (std::sin(r * 0.7 + w) > 0.0 ? 1.0 : 0.0));
                ref.vterm[i + k * len] = -(1.0 + 2.0 * w) * (1.0 + 0.3 * std::sin(2.0e-3 * z + x));
            }
            for (size_t k = 0; k < 3; ++k) ref.mom[i + k * len] = 5.0 * std::sin(1.0e-3 * z + 2.0 * x + 1.0 * k);
            for (size_t k = 0; k < 4; ++k) Val(f[k])[i] = ref.state[i + k * len];
            Val(f[4])[i] = ref.state[i + 3 * len] / (ref.state[i] * ref.state[i + 2 * len]);
            Val(f[5])[i] = 0.0;
            for (size_t k = 0; k < 3; ++k) Val(f[6 + k])[i] = ref.mom[i + k * len];
            for (size_t k = 0; k < rhoq.size(); ++k) {
                Val(rhoq[k])[i] = ref.rhoq[i + k * len];
                Val(vterm[k])[i] = ref.vterm[i + k * len];
            }
        }
        for (auto* v : {&f, &rhoq, &vterm}) {
            for (auto& g : *v) g.UpdateDevice();
        }
        FElib::data::MeshField2D rain("rain", "", mesh.Mesh2D()), snow("snow", "", mesh.Mesh2D()),
            engi("engi", "", mesh.Mesh2D());
        // the momentum with the density before the step, as in Fortran
        MeshField3D dens0("DENS0", "", mesh);
        std::copy(ref.state.begin(), ref.state.begin() + static_cast<std::ptrdiff_t>(len), Val(dens0));
        dens0.UpdateDevice();
        cl::SedimentationState s{f[0], f[1], f[2], f[3], {}};
        std::vector<const MeshField3D*> vt;
        for (size_t k = 0; k < rhoq.size(); ++k) {
            s.RHOQ.push_back(&rhoq[k]);
            vt.push_back(&vterm[k]);
        }
        if (remove) {
            removal.Apply(s, rain, snow, engi, f[4], dt);
            MeshField3D dens_t("DENS_t", "", mesh);
            const double* const d0 = dens0.Local(0).DeviceData().val.data();
            const double* const d1 = f[0].Local(0).DeviceData().val.data();
            double* const t = dens_t.Local(0).DeviceData().val.data();
            FElib::utility::ParallelFor(len, [=](size_t i) { t[i] = (d1[i] - d0[i]) / dt; });
            removal.CalcMomentumTendency({mom_t[0], mom_t[1], mom_t[2]}, {f[6], f[7], f[8]}, dens_t, dens0);
        } else {
            sed.Step(s, {f[5], rain, snow, engi}, f[4], vt, dt, 1.0);
            sed.CalcMomentumTendency({mom_t[0], mom_t[1], mom_t[2]}, {f[6], f[7], f[8]}, dens0, f[5]);
        }
        ref.Calc(lc, nl, ni, remove ? 0 : 1, dt);

        const std::string name = remove ? "condensate removal: "
                                        : "sedimentation, dt = " + std::to_string(static_cast<int>(dt)) + ": ";
        for (size_t k = 0; k < 4; ++k) {
            f[k].UpdateHost();
            CheckErr(RelMax(Val(f[k]), &ref.state[k * len], len), 1e-12, name + f[k].VarName());
        }
        f[5].UpdateHost();
        if (!remove) CheckErr(RelMax(Val(f[5]), ref.flx.data(), len), 1e-12, name + "FLX_hydro");
        double e = 0.0;
        bool zero_q = true;
        for (size_t k = 0; k < rhoq.size(); ++k) {
            rhoq[k].UpdateHost();
            zero_q = zero_q && std::all_of(Val(rhoq[k]), Val(rhoq[k]) + len, [](double v) { return v == 0.0; });
            if (!remove) e = std::max(e, RelMax(Val(rhoq[k]), &ref.rhoq[k * len], len));
        }
        if (remove) {
            Check(zero_q, name + "RHOQ is zero");
        } else {
            CheckErr(e, 1e-12, name + "RHOQ");
        }
        e = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            mom_t[k].UpdateHost();
            e = std::max(e, RelMax(Val(mom_t[k]), &ref.mom_t[k * len], len));
        }
        CheckErr(e, 1e-11, name + "momentum");
        e = 0.0;
        size_t k = 0;
        for (auto* g : {&rain, &snow, &engi}) {
            g->UpdateHost();
            e = std::max(e, RelMax(g->Local(0).val().data(), &ref.sflx[len2 * k++], len2));
        }
        CheckErr(e, 1e-12, name + "surface fluxes");
    }
}

}  // namespace

int main()
{
    ScaleSetup("compare_microphysics", "test.conf");
    ConstSyncFromFortran();
    const int ret = RunTestMain("compare_microphysics", [] {
        const auto h = AtmosMoistSetup();
        CheckThrows([] { cl::MpTypeFromName("SN14"); }, "MP_TYPE which is not supported");
        CheckThrows([] { cl::MpTypeFromName("LSCOND"); }, "LSCOND is not MP_TYPE but MAC_TYPE");
        CheckThrows([] { cl::MacTypeFromName("SUNDQVIST"); }, "MAC_TYPE which is not supported");
        for (const Scheme type : {Scheme::kKessler, Scheme::kTomita08, Scheme::kLscond}) {
            Check(true, std::string("Scheme: ") + (type == Scheme::kKessler    ? "KESSLER"
                                                   : type == Scheme::kTomita08 ? "TOMITA08"
                                                                               : "LSCOND"));
            CompareScheme(h, type, TestRegist(h, type));
            felib_cmp_mp_f_reset_tracers();
        }
        CompareSedimentation(h);
    });
    ScaleFinalize();
    return ret;
}
