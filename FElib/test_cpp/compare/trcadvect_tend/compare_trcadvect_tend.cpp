/*
 * @par Description
 * Comparison with the Fortran version of the tracer advection coupled with the
 * nonhydrostatic 3D dynamical cores (fluid_dyn_solver::trcadvect3d; Fortran
 * scale_atm_dyn_dgm_trcadvect3d_heve) and of the modal filter of tracers
 * (AtmDynModalFilter::ApplyTracer), and of the negative fixer (cloud::NegativeFixer; Fortran
 * scale_atm_phy_cloud_dgm_common), with a C++ main program. Each function is
 * called on both sides with the same inputs (those from an earlier function are
 * the results of C++), which are pseudo-random fields over a topography that jumps
 * across the elements (periodic box, one process). Two cases: the tensor-product
 * operator (p_h = p_v = 3) and the general operator (p_h = 3, p_v = 2). The meshes
 * and the metrics are compared in compare/heve_tend.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"
#include "common/scale_cbind_scalelib.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"

extern "C" {
void felib_cmp_trc_f_init(int porder_h, int porder_v, int tensorprod, int NeGX, int NeGY, int NeGZ, double xmax,
                          double ymax, double zmax, double etac, double alpha, int ord, int* Np, int* Ne, int* NeA,
                          int* NfpTot, int* ok);
void felib_cmp_trc_f_final();
void felib_cmp_trc_f_set_vcoord(int Np, int NeA, const double* GsqrtV, const double* zlev, const double* G13,
                                const double* G23);
void felib_cmp_trc_f_save_massflux(int Np, int NeA, int NfpTot, int Ne, double* MFLX_x, double* MFLX_y,
                                   double* MFLX_z, double* alph_M, double* alph_P, const double* DDENS,
                                   const double* MOMX, const double* MOMY, const double* MOMZ, const double* DPRES,
                                   const double* DENS_hyd, const double* PRES_hyd, int rkstage, double wh, double wv,
                                   int is_hevi, double* alph_vi);
void felib_cmp_trc_f_alphdens_advtest(int Np, int NeA, int NfpTot, int Ne, double* alph_M, double* alph_P,
                                      const double* DDENS, const double* MOMX, const double* MOMY,
                                      const double* MOMZ, const double* DENS_hyd);
void felib_cmp_trc_f_prep_massflux(int Np, int NeA, int NfpTot, int Ne, double* momflx_M, double* momflx_P,
                                   double* JFscale, double* CFLX_x, double* CFLX_y, double* CFLX_z,
                                   const double* MOMX, const double* MOMY, const double* MOMZ);
void felib_cmp_trc_f_calc_fct_coef(int Np, int NeA, int NfpTot, int Ne, double* fct_coef, double* numflux,
                                   double* upw_sign, const double* QTRC, const double* momflx_M,
                                   const double* momflx_P, const double* JFscale, const double* RHOQ_tp,
                                   const double* alph_M, const double* alph_P, const double* DENS_hyd,
                                   const double* DDENS, const double* DDENS0, double rk_c, double dt,
                                   int disable_limiter);
void felib_cmp_trc_f_cal_tend(int Np, int NeA, int NfpTot, int Ne, double* QTRC_dt, const double* QTRC,
                              const double* CFLX_x, const double* CFLX_y, const double* CFLX_z,
                              const double* numflux, const double* momflx_M, const double* upw_sign,
                              const double* fct_coef, const double* RHOQ_tp);
void felib_cmp_trc_f_tmar(int Np, int NeA, double* QTRC, const double* DENS_hyd, const double* DDENS);
void felib_cmp_trc_f_modalfilter(int Np, int NeA, double* QTRC, const double* DENS_hyd, const double* DDENS0,
                                 const double* DDENS, int apply_filter);
void felib_cmp_trc_f_negative_fixer(int Np, int NeA, int nq, double* Q, double* DDENS, double* PRES, double* CVtot,
                                    double* CPtot, double* Rtot, double* DRHOT, const double* DENS_hyd,
                                    const double* PRES_hyd);
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace trc = FElib::fluid_dyn_solver::trcadvect3d;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr Real kXmax = 3000.0, kYmax = 2000.0, kZtop = 2000.0;
constexpr double kTol = 1.0e-12;  //< relative to the largest |value| of the Fortran result

//! max |a - b| / max(max |b|, tiny) over the n values, reported and checked.
void Compare(const std::string& what, const Real* a, const Real* b, size_t n, double tol = kTol)
{
    double d = 0.0, s = 1.0e-300;
    for (size_t i = 0; i < n; ++i) {
        d = std::max(d, std::abs(a[i] - b[i]));
        s = std::max(s, std::abs(b[i]));
    }
    std::ostringstream m;
    m << what << ": rel. diff " << d / s << " (max |Fortran| " << s << ")";
    Check(d / s <= tol, m.str());
}

//! Deterministic pseudo-random values in [lo, hi) in the interior of f.
void FillRandom(MeshField3D& f, unsigned seed, double lo, double hi)
{
    auto v = f.Local(0).val();
    const size_t n = v.extent(0) * static_cast<size_t>(f.Local(0).Mesh().Ne());
    unsigned s = seed * 2654435761u + 12345u;
    for (size_t i = 0; i < n; ++i) {
        s = s * 1664525u + 1013904223u;
        v.data()[i] = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
    }
}

//! Copies the fields to the device and fills their halos (both sides are then up to date).
void Exchange(const MeshCubeDom3D& mesh, const std::vector<MeshField3D*>& f)
{
    for (auto* x : f) x->UpdateDevice();
    FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, static_cast<int>(f.size()), 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    for (auto* x : f) x->UpdateHost();
}

const Real* H(const MeshField3D& f) { return f.Local(0).val().data(); }

//! A host and device array, compared with a Fortran one of the same size.
struct Arr {
    size_t n0, n1;
    FElib::utility::DualArray<Real> d;
    std::vector<Real> f;
    Arr(size_t a, size_t b) : n0(a), n1(b), d(a * b), f(a * b, 0.0) {}
    trc::BndView V() { return d.DeviceView<2>(n0, n1); }
    const Real* H() const { return d.HostData(); }
    void Cmp(const std::string& what, size_t n)
    {
        d.UpdateHost();
        Compare(what, d.HostData(), f.data(), n);
    }
};

template <typename Op, typename Filter>
void RunCase(const std::string& name, int ph, int pv, bool tensorprod)
{
    std::cout << "Case: " << name << "\n";
    const FElib::element::ModalFilterParams mfp{0.3, 2.0, 4};
    const HexahedralElement elem(ph, pv, true);
    MeshCubeDom3D mesh(3, 2, 2, 0.0, kXmax, 0.0, kYmax, 0.0, kZtop, true, true, true, elem, 1, 1, 1, 1, 0);
    int fnp, fne, fnea, fnfp, ok;
    felib_cmp_trc_f_init(ph, pv, tensorprod ? 1 : 0, 3, 2, 2, kXmax, kYmax, kZtop, 0.3, 2.0, 4, &fnp, &fne, &fnea,
                         &fnfp, &ok);
    const auto& lc = mesh.LocalMesh(0);
    Check(ok == 1 && fnp == elem.Np() && fne == lc.Ne() && fnea == lc.NeA() && fnfp == elem.NfpTot(),
          "Fortran init (RP = double) and sizes");
    if (ok != 1) return;
    const size_t np = static_cast<size_t>(fnp), ne = static_cast<size_t>(fne), nea = static_cast<size_t>(fnea),
                 nfp = static_cast<size_t>(fnfp);

    MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
    {
        MeshField2D topo("topo", "m", mesh.MeshRect2D());
        const auto& lc2 = mesh.MeshRect2D().LocalMesh(0);
        const auto pos = lc2.pos_en();
        auto v = topo.Local(0).val();
        const Real pi = std::acos(-1.0);
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                // smooth part plus an offset per element, so that the metrics jump across the faces
                v(p, ke) = 150.0 +
                           100.0 * std::sin(2.0 * pi * pos(p, ke, 0) / kXmax) * std::cos(2.0 * pi * pos(p, ke, 1) / kYmax) +
                           20.0 * std::sin(1.7 * static_cast<Real>(ke) + 0.3);
            }
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
        comm.Put({&topo}, 0);
        comm.Exchange();
        comm.Get({&topo}, 0);
        topo.UpdateHost();
        vc::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(), GsqrtV.Local(0).val(),
                      topo.Local(0).val(), kZtop, vc::kTerrainFollowingID, mesh.LocalMesh(0), lc2);
        Exchange(mesh, {&G13, &G23, &zlev, &GsqrtV});
        mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(),
                                    G23.Local(0).val());
    }
    felib_cmp_trc_f_set_vcoord(fnp, fnea, H(GsqrtV), H(zlev), H(G13), H(G23));

    enum { DDENS, MOMX, MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd, DDENS0, QTRC, RHOQ_tp, kNum };
    const char* names[] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DPRES", "DENS_hyd", "PRES_hyd", "DDENS0", "QTRC", "RHOQ_tp"};
    const double range[][2] = {{-0.01, 0.01}, {-10.0, 10.0}, {-10.0, 10.0},  {-5.0, 5.0}, {-100.0, 100.0},
                               {0.9, 1.2},    {8e4, 1e5},    {-0.01, 0.01}, {-0.3, 1.0}, {-1e-3, 1e-3}};
    std::vector<MeshField3D> f;
    std::vector<MeshField3D*> all;
    f.reserve(kNum);
    for (int i = 0; i < kNum; ++i) {
        f.emplace_back(names[i], "1", mesh);
        FillRandom(f.back(), static_cast<unsigned>(i + 1), range[i][0], range[i][1]);
        all.push_back(&f.back());
    }
    Exchange(mesh, all);
    const auto L = [&](int i) -> const trc::LocalMeshField3D& { return f[static_cast<size_t>(i)].Local(0); };

    // --- mass flux averaged over two stages ------------------------------------------
    MeshField3D mx("MFLX_x", "", mesh), my("MFLX_y", "", mesh), mz("MFLX_z", "", mesh);
    Arr aM(nfp, ne), aP(nfp, ne), aVi(nfp, ne);
    for (const bool hevi : {false, true}) {
        std::vector<Real> fx(np * nea), fy(np * nea), fz(np * nea);
        for (int stage = 0; stage < 2; ++stage) {
            // the second stage: other momenta
            const int u = stage == 0 ? MOMX : MOMY, v = stage == 0 ? MOMY : MOMX;
            const Real wh = stage == 0 ? 0.4 : 0.6, wv = stage == 0 ? 0.3 : 0.7;
            const auto& unused = L(QTRC);  // DRHOT and THERM_hyd
            trc::SaveMassFlux({mx.Local(0), my.Local(0), mz.Local(0)}, {aM.V(), aP.V()}, aVi.V(),
                              {L(DDENS), L(u), L(v), L(MOMZ), unused}, {L(DENS_hyd), L(PRES_hyd), unused}, L(DPRES),
                              stage, wh, wv, hevi);
            felib_cmp_trc_f_save_massflux(fnp, fnea, fnfp, fne, fx.data(), fy.data(), fz.data(), aM.f.data(),
                                          aP.f.data(), H(f[DDENS]), H(f[static_cast<size_t>(u)]),
                                          H(f[static_cast<size_t>(v)]), H(f[MOMZ]), H(f[DPRES]), H(f[DENS_hyd]),
                                          H(f[PRES_hyd]), stage + 1, wh, wv, hevi ? 1 : 0, aVi.f.data());
        }
        for (auto* x : {&mx, &my, &mz}) x->UpdateHost();
        const std::string s = hevi ? "SaveMassFlux (HEVI) " : "SaveMassFlux (HEVE) ";
        Compare(s + "MFLX_x", H(mx), fx.data(), np * ne);
        Compare(s + "MFLX_y", H(my), fy.data(), np * ne);
        Compare(s + "MFLX_z", H(mz), fz.data(), np * ne);
        aM.Cmp(s + "alph_dens_M", nfp * ne);
        aP.Cmp(s + "alph_dens_P", nfp * ne);
        if (hevi) aVi.Cmp(s + "alph_vi", nfp * ne);
    }
    {
        Arr bM(nfp, ne), bP(nfp, ne);
        trc::CalAlphDensAdvtest({bM.V(), bP.V()}, L(DDENS), L(MOMX), L(MOMY), L(MOMZ), L(DENS_hyd));
        felib_cmp_trc_f_alphdens_advtest(fnp, fnea, fnfp, fne, bM.f.data(), bP.f.data(), H(f[DDENS]), H(f[MOMX]),
                                         H(f[MOMY]), H(f[MOMZ]), H(f[DENS_hyd]));
        bM.Cmp("CalAlphDensAdvtest alph_dens_M", nfp * ne);
        bP.Cmp("CalAlphDensAdvtest alph_dens_P", nfp * ne);
    }

    Exchange(mesh, {&mx, &my, &mz});
    Arr fM(nfp, ne), fP(nfp, ne), jf(nfp, ne), cx(np, nea), cy(np, nea), cz(np, nea);
    const trc::MassFluxViews mflx{fM.V(), fP.V(), jf.V(), cx.V(), cy.V(), cz.V()};
    trc::PrepMassFlux(mflx, mx.Local(0), my.Local(0), mz.Local(0));
    felib_cmp_trc_f_prep_massflux(fnp, fnea, fnfp, fne, fM.f.data(), fP.f.data(), jf.f.data(), cx.f.data(),
                                  cy.f.data(), cz.f.data(), H(mx), H(my), H(mz));
    fM.Cmp("PrepMassFlux momflx_M", nfp * ne);
    fP.Cmp("PrepMassFlux momflx_P", nfp * ne);
    jf.Cmp("PrepMassFlux JFscale", nfp * ne);
    cx.Cmp("PrepMassFlux CFLX_x", np * ne);
    cy.Cmp("PrepMassFlux CFLX_y", np * ne);
    cz.Cmp("PrepMassFlux CFLX_z", np * ne);

    // --- FCT coefficients and tendency -------------------------------------------------
    trc::TrcAdvect3DHeve solver(mesh);
    const Op op(elem);
    const Real rk_c = 0.6, dt = 6.0;  // dt: some elements are limited and others are not
    for (const bool disable : {false, true}) {
        const std::string s = disable ? " (no limiter)" : "";
        MeshField3D fct("FCT", "1", mesh);
        Arr nflx(nfp, ne), sgn(nfp, ne), tend(np, nea);
        std::vector<Real> ffct(np * nea, 0.0);
        solver.CalcFctCoef(fct.Local(0), {nflx.V(), sgn.V()}, L(QTRC), mflx, {aM.V(), aP.V()}, L(RHOQ_tp),
                           {L(DENS_hyd), L(DDENS), L(DDENS0)}, rk_c, dt, disable);
        felib_cmp_trc_f_calc_fct_coef(fnp, fnea, fnfp, fne, ffct.data(), nflx.f.data(), sgn.f.data(), H(f[QTRC]),
                                      fM.H(), fP.H(), jf.H(), H(f[RHOQ_tp]), aM.H(), aP.H(), H(f[DENS_hyd]),
                                      H(f[DDENS]), H(f[DDENS0]), rk_c, dt, disable ? 1 : 0);
        fct.UpdateHost();
        nflx.Cmp("CalcFctCoef numflux" + s, nfp * ne);
        sgn.Cmp("CalcFctCoef upw_sign" + s, nfp * ne);
        Compare("CalcFctCoef fct_coef" + s, H(fct), ffct.data(), np * ne);
        if (!disable) {
            size_t limited = 0;
            for (size_t ke = 0; ke < ne; ++ke) limited += fct.Local(0).val()(0, ke) < 1.0 ? 1 : 0;
            Check(limited > 0 && limited < ne,
                  "some elements are limited: " + std::to_string(limited) + " of " + std::to_string(ne));
        }
        Exchange(mesh, {&fct});
        solver.CalTend(tend.V(), L(QTRC), mflx, {nflx.V(), sgn.V()}, fct.Local(0), L(RHOQ_tp), op);
        felib_cmp_trc_f_cal_tend(fnp, fnea, fnfp, fne, tend.f.data(), H(f[QTRC]), cx.H(), cy.H(), cz.H(), nflx.H(),
                                 fM.H(), sgn.H(), H(fct), H(f[RHOQ_tp]));
        tend.Cmp("CalTend" + s, np * ne);
    }

    // --- TMAR and the modal filter -----------------------------------------------------
    for (const int k : {0, 1, 2}) {  // TMAR; the modal filter; the adjustment to the filter of the density
        MeshField3D q("Q", "1", mesh);
        std::copy(H(f[QTRC]), H(f[QTRC]) + np * nea, q.Local(0).val().data());
        q.UpdateDevice();
        std::vector<Real> fq(H(q), H(q) + np * nea);
        if (k > 0) {
            fd::AtmDynModalFilter mf;
            if (k == 1) {
                mf.ApplyTracer(q.Local(0), L(DENS_hyd), L(DDENS0), L(DDENS), Filter(elem, mfp, mfp));
            } else {
                mf.AdjustTracer(q.Local(0), L(DENS_hyd), L(DDENS0), L(DDENS));
            }
            felib_cmp_trc_f_modalfilter(fnp, fnea, fq.data(), H(f[DENS_hyd]), H(f[DDENS0]), H(f[DDENS]),
                                        k == 1 ? 1 : 0);
        } else {
            trc::Tmar(q.Local(0), L(DENS_hyd), L(DDENS));
            felib_cmp_trc_f_tmar(fnp, fnea, fq.data(), H(f[DENS_hyd]), H(f[DDENS]));
        }
        q.UpdateHost();
        Compare(k == 0 ? "Tmar" : (k == 1 ? "ApplyTracer (modal filter)" : "AdjustTracer"), H(q), fq.data(), np * nea);
        Real change = 0.0;
        for (size_t i = 0; i < np * ne; ++i) change = std::max(change, std::abs(H(q)[i] - H(f[QTRC])[i]));
        Check(change > 1.0e-3, "the tracer is changed");
    }

    // --- negative fixer: vapor, a passive tracer, liquid; one element has only negative vapor ----------
    {
        std::vector<FElib::atmosphere::TracerThermo> thermo;
        std::vector<MeshField3D> q, v;
        for (int iq = 0; iq < FElib::common::TracerNum(); ++iq) {
            const auto t = FElib::common::TracerGet(iq);
            thermo.push_back({t.attr.mass != 0, t.attr.R, t.attr.CV, t.attr.CP});
            q.emplace_back(t.name, "1", mesh);
            FillRandom(q.back(), 21u + static_cast<unsigned>(iq), -0.005, 0.02);
        }
        for (size_t p = 0; p < np; ++p) q[0].Local(0).val()(p, 1) = -0.001 * static_cast<Real>(p % 3 + 1);
        for (const char* name : {"DDENS", "PRES", "CVtot", "CPtot", "Rtot", "DRHOT", "Qdry", "THERM_hyd"}) {
            v.emplace_back(name, "1", mesh);
        }
        std::copy(H(f[DDENS]), H(f[DDENS]) + np * nea, v[0].Local(0).val().data());
        FillRandom(v[1], 31u, 8e4, 1e5);
        std::vector<MeshField3D*> qp;
        for (auto& x : q) qp.push_back(&x);
        for (auto* l : {&q, &v}) {
            for (auto& x : *l) x.UpdateDevice();
        }
        FElib::atmosphere::CalcSpecificHeat(v[6], v[4], v[2], v[3], {qp.begin(), qp.end()}, thermo);
        fd::nonhydro3d::CalcRHOTHyd(v[7].Local(0), L(PRES_hyd));
        std::vector<std::vector<Real>> fv;
        for (size_t i = 0; i < 6; ++i) {
            v[i].UpdateHost();
            fv.emplace_back(H(v[i]), H(v[i]) + np * nea);
        }
        std::vector<Real> fq;
        for (const auto& x : q) fq.insert(fq.end(), H(x), H(x) + np * nea);
        FElib::cloud::NegativeFixer fixer(mesh, thermo);
        fixer.Apply(qp, {v[0], v[1], v[4], v[2], v[3], v[6], &v[5], f[DENS_hyd], v[7]});
        felib_cmp_trc_f_negative_fixer(fnp, fnea, static_cast<int>(q.size()), fq.data(), fv[0].data(), fv[1].data(),
                                       fv[2].data(), fv[3].data(), fv[4].data(), fv[5].data(), H(f[DENS_hyd]),
                                       H(f[PRES_hyd]));
        Real mn = 1.0;
        for (size_t iq = 0; iq < q.size(); ++iq) {
            q[iq].UpdateHost();
            Compare("NegativeFixer " + q[iq].VarName(), H(q[iq]), &fq[iq * np * nea], np * ne);
            mn = std::min(mn, *std::min_element(H(q[iq]), H(q[iq]) + np * ne));
        }
        for (size_t i = 0; i < 6; ++i) {
            v[i].UpdateHost();
            Compare("NegativeFixer " + v[i].VarName(), H(v[i]), fv[i].data(), np * ne);
        }
        Check(mn >= 0.0 && H(q[0])[np] == 0.0, "NegativeFixer: no negative value, 0 in the element of negative mass");
    }
    felib_cmp_trc_f_final();
}

}  // namespace

int main()
{
    using namespace FElib::element;
    FElib::common::ScaleSetup("compare_trcadvect_tend");
    FElib::common::ConstSyncFromFortran();
    {
        namespace cm = FElib::common;
        const auto w = cm::AtmosMoistSetup();
        cm::HydrometeorRegistQV();
        cm::TracerRegist("PTRC", "passive", "1");
        cm::TracerAttr ql;
        ql.mass = 1;
        ql.CV = w.CV_WATER;
        ql.CP = w.CP_WATER;
        cm::TracerRegist("QC", "liquid", "kg/kg", ql);
    }
    const int ret = RunTestMain("compare_trcadvect_tend", [] {
        RunCase<ElementOperationTensorProd3D, ModalFilter3DTensorProd>("tensor-product operator, p_h = p_v = 3", 3, 3,
                                                                       true);
        RunCase<ElementOperationGeneral, ModalFilter3DGeneral>("general operator, p_h = 3, p_v = 2", 3, 2, false);
    });
    FElib::common::ScaleFinalize();
    return ret;
}
