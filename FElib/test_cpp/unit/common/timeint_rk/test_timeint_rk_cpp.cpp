// Unit test of scale_timeint_rk / scale_timeint_rk_butcher_tab
//
// Mirrors FElib/test/common/timeint_rk/test_timeint_rk.f90 (harmonic-oscillator
// convergence-rate checks for every ERK/IMEX scheme, plus the Shu-Osher ->
// Butcher conversion check), and adds:
//   - the forms of the stage update planned in the constructor,
//   - multi-point fields of Rank 1/2/3, sub-boxes and AdvanceVarlist (also of
//     more variables than one kernel updates),
//   - StoreVar0 before the first stage of an IMEX scheme,
//   - AdvanceTracerVar: equivalence to Advance of the weighted variable for a
//     constant weight, and mass conservation under a zero tendency.
// All the fields live on the device (built with OpenACC) and the tendencies
// are written into TendBufEx/Im by kernels, as a dynamical core does.

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "cpp_test_harness.hpp"
#include "scale_timeint_rk.hpp"
#include "scale_timeint_rk_butcher_tab.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using FElib::common::TimeIntRK;
using FElib::common::timeint_rk_detail::StageShape;
using FElib::utility::BoxRange;
using FElib::utility::DeviceSpace;
using FElib::utility::DualArray;
using FElib::utility::Fence;
using FElib::utility::ParallelFor;
using FElib::utility::View;
using namespace FElib::test;
using std::size_t;

namespace {

constexpr int kIdU = 0;
constexpr int kIdV = 1;
const double kPi = std::acos(-1.0);

template <int Rank>
size_t Product(const std::array<size_t, Rank>& n)
{
    size_t s = 1;
    for (auto e : n) s *= e;
    return s;
}

template <int Rank>
BoxRange<Rank> FullBox(const std::array<size_t, Rank>& extents)
{
    BoxRange<Rank> box;
    box.lo.fill(0);
    box.hi = extents;
    return box;
}

//! A device field of shape `extents` (owned by a DualArray).
template <int Rank>
struct Field {
    std::array<size_t, Rank> extents;
    DualArray<double> a;
    explicit Field(const std::array<size_t, Rank>& n) : extents(n), a(Product<Rank>(n)) {}
    View<double, Rank, DeviceSpace> D() const
    {
        return std::apply([&](auto... e) { return a.template DeviceView<Rank>(e...); }, extents);
    }
    View<double, 1, DeviceSpace> Flat() const { return a.DeviceView(); }
    double* H() const { return a.HostData(); }
};

//! The same storage seen as 1D (for point-wise kernels over the whole field).
template <int Rank>
View<double, 1, DeviceSpace> Flat(View<double, Rank, DeviceSpace> v)
{
    return View<double, 1, DeviceSpace>(v.data(), v.size());
}

// ---------------------------------------------------------------------------
// A. Convergence rates for the harmonic oscillator (test_timeint_rk.f90)
// ---------------------------------------------------------------------------

constexpr double kEndTime = 2.0;
constexpr double kDt1 = 0.02;
constexpr int kSaveErrorDstep1 = 1;
constexpr double kDt2 = 0.0025;
constexpr int kSaveErrorDstep2 = 8;

// Returns u at every save_dstep steps (recorded on the device, copied back once).
std::vector<double> RunOscillator(std::string_view scheme, double dt, int save_dstep, bool imex, bool store_var0)
{
    TimeIntRK<1> tint(scheme, dt, 2, {1});
    const BoxRange<1> box = FullBox<1>({1});

    const double omg = 2.0 * kPi;
    const double r = 0.1;
    const int nstep = static_cast<int>(kEndTime / dt);

    Field<1> u({1}), v({1});
    u.H()[0] = 1.0;
    u.a.UpdateDevice();
    DualArray<double> hist(static_cast<size_t>(nstep / save_dstep));
    const auto du = u.D(), dv = v.D();
    const auto dh = hist.DeviceView();

    for (int n = 1; n <= nstep; ++n) {
        if (store_var0) {
            tint.StoreVar0(du, kIdU, box);
            tint.StoreVar0(dv, kIdV, box);
        }
        for (int stage = 0; stage < tint.Nstage(); ++stage) {
            const int tb = tint.TendBufIndex(stage);
            const auto tu = tint.TendBufEx(kIdU, tb), tv = tint.TendBufEx(kIdV, tb);
            if (imex) {
                // Implicit part: the oscillation; explicit part: the damping
                const double fac = tint.GetImplicitDiagFac(stage);
                const double coef = fac * omg;
                const auto iu = tint.TendBufIm(kIdU, tb), iv = tint.TendBufIm(kIdV, tb);
                ParallelFor(1, [=](size_t i) {
                    const double uu = du(i), vv = dv(i);
                    if (fac != 0.0) {
                        const double ui = (uu + coef * vv) / (1.0 + coef * coef);
                        const double vi = (vv - coef * uu) / (1.0 + coef * coef);
                        iu(i) = (ui - uu) / fac;
                        iv(i) = (vi - vv) / fac;
                    } else {
                        iu(i) = omg * vv;
                        iv(i) = -omg * uu;
                    }
                });
                tint.StoreImplicit(stage, du, kIdU, box);
                tint.StoreImplicit(stage, dv, kIdV, box);
                ParallelFor(1, [=](size_t i) {
                    tu(i) = -r * du(i);
                    tv(i) = 0.0;
                });
            } else {
                ParallelFor(1, [=](size_t i) {
                    tu(i) = omg * dv(i);
                    tv(i) = -omg * du(i);
                });
            }
            tint.Advance(stage, du, kIdU, box);
            tint.Advance(stage, dv, kIdV, box);
        }
        if (n % save_dstep == 0) {
            const size_t k = static_cast<size_t>(n / save_dstep - 1);
            ParallelFor(1, [=](size_t) { dh(k) = du(0); });
        }
    }
    hist.UpdateHost();

    std::vector<double> err(hist.size());
    const double omgg = std::sqrt(omg * omg - r * r / 4.0);
    for (size_t k = 0; k < hist.size(); ++k) {
        const double t = static_cast<double>((k + 1) * save_dstep) * dt;
        const double ans = imex ? (std::cos(omgg * t) - r / (2.0 * omgg) * std::sin(omgg * t)) * std::exp(-0.5 * r * t)
                                : std::cos(omg * t);
        err[k] = hist.HostData()[k] - ans;
    }
    return err;
}

double Rms(const std::vector<double>& e)
{
    double s = 0.0;
    for (double v : e) s += v * v;
    return std::sqrt(s);
}

void CheckTscheme(std::string_view scheme, double check_ord, bool imex)
{
    const double e1 = Rms(RunOscillator(scheme, kDt1, kSaveErrorDstep1, imex, false));
    const double e2 = Rms(RunOscillator(scheme, kDt2, kSaveErrorDstep2, imex, false));
    const double conv_rate = std::log(e1 / e2) / std::log(kDt1 / kDt2);
    const std::string name(scheme);
    std::cout << "  " << name << ": conv rate=" << conv_rate << ", error1=" << e1 << ", error2=" << e2 << "\n";
    Check(conv_rate >= check_ord, name + ": convergence rate >= " + std::to_string(check_ord));
}

void TestConvergenceRates()
{
    CheckTscheme("ERK_1s1o", 0.98, false);
    CheckTscheme("ERK_4s4o", 3.98, false);
    CheckTscheme("ERK_SSP_2s2o", 1.98, false);
    CheckTscheme("ERK_SSP_3s3o", 2.98, false);
    CheckTscheme("ERK_SSP_4s3o", 2.98, false);
    CheckTscheme("ERK_SSP_5s3o_2N2*", 2.98, false);
    CheckTscheme("ERK_SSP_10s4o_2N", 3.98, false);
    CheckTscheme("IMEX_ARK232", 1.98, true);
    CheckTscheme("IMEX_ARK324", 2.98, true);
}

// StoreVar0 before the first stage must not change the result of an IMEX scheme
// (StoreImplicit at the first stage then skips saving var0).
void TestStoreVar0Imex()
{
    for (const char* scheme : {"IMEX_ARK232", "IMEX_ARK324"}) {
        const auto e1 = RunOscillator(scheme, kDt1, kSaveErrorDstep1, true, false);
        const auto e2 = RunOscillator(scheme, kDt1, kSaveErrorDstep1, true, true);
        Check(MaxAbsDiff(e1, e2) == 0.0, std::string(scheme) + ": StoreVar0 + StoreImplicit gives the same result");
    }
}

// ---------------------------------------------------------------------------
// B. Shu-Osher -> Butcher conversion (check_ShuOsher2Butcher)
// ---------------------------------------------------------------------------

void CheckButcherMat(const std::string& label, const FElib::common::timeint_rk_butcher_tab::ButcherTable& table,
                    const std::vector<double>& a_ans, const std::vector<double>& b_ans)
{
    const int nstage = table.nstage;
    double a_err = 0.0;
    for (int i = 0; i < nstage; ++i) {
        for (int j = 0; j < nstage; ++j) {
            const double d = table.CoefAEx()(i, j) - a_ans[static_cast<size_t>(i) * nstage + j];
            a_err += d * d;
        }
    }
    Check(std::sqrt(a_err) <= 1.0e-14 * nstage * nstage, label + ": Butcher A matches Shu-Osher-derived A");

    double b_err = 0.0;
    for (int i = 0; i < nstage; ++i) {
        const double d = table.coef_b_ex[i] - b_ans[i];
        b_err += d * d;
    }
    Check(std::sqrt(b_err) <= 1.0e-14 * nstage, label + ": Butcher b matches Shu-Osher-derived b");
}

void TestShuOsherToButcher()
{
    using FElib::common::timeint_rk_butcher_tab::Get;
    // clang-format off
    CheckButcherMat("ERK_SSP_3s3o", Get("ERK_SSP_3s3o"),
                    {0.0, 0.0, 0.0,  1.0, 0.0, 0.0,  1.0/4.0, 1.0/4.0, 0.0},
                    {1.0/6.0, 1.0/6.0, 4.0/6.0});
    CheckButcherMat("ERK_SSP_4s3o", Get("ERK_SSP_4s3o"),
                    {0.0, 0.0, 0.0, 0.0,  1.0/2.0, 0.0, 0.0, 0.0,
                     1.0/2.0, 1.0/2.0, 0.0, 0.0,  1.0/6.0, 1.0/6.0, 1.0/6.0, 0.0},
                    {1.0/6.0, 1.0/6.0, 1.0/6.0, 3.0/6.0});
    // clang-format on
}

// ---------------------------------------------------------------------------
// C. Forms of the stage update planned in the constructor
// ---------------------------------------------------------------------------

std::vector<StageShape> Shapes(std::string_view scheme, bool weighted)
{
    TimeIntRK<1> tint(scheme, 0.1, 1, {1});
    std::vector<StageShape> s;
    for (int i = 0; i < tint.Nstage(); ++i) s.push_back(weighted ? tint.PlanWeighted(i).shape : tint.Plan(i).shape);
    return s;
}

void TestStagePlan()
{
    using S = StageShape;
    Check(Shapes("ERK_1s1o", false) == std::vector<S>{S::kErkOne}, "ERK_1s1o: ERK_ONE");
    Check(Shapes("ERK_4s4o", false) == std::vector<S>{S::kErkFirst, S::kErkTbs1, S::kErkTbs1, S::kErkLast},
          "ERK_4s4o: FIRST, TBS1, TBS1, LAST");
    Check(Shapes("IMEX_ARK324", false) == std::vector<S>{S::kImexFirst, S::kImexN2, S::kImexN3, S::kImexLast},
          "IMEX_ARK324: FIRST, N2, N3, LAST");
    Check(Shapes("ERK_SSP_3s3o", false) == std::vector<S>{S::kLsFirstTmp, S::kLsPlain, S::kLsLast},
          "ERK_SSP_3s3o: LS_FIRST_TMP, LS_PLAIN, LS_LAST");
    Check(Shapes("ERK_SSP_4s3o", false) == std::vector<S>{S::kLsFirst, S::kLsStep, S::kLsPlain, S::kLsLast},
          "ERK_SSP_4s3o: LS_FIRST, LS_STEP, LS_PLAIN, LS_LAST");
    const auto ls10 = Shapes("ERK_SSP_10s4o_2N", false);
    bool has_tmp = false, has_step = false;
    for (auto s : ls10) {
        has_tmp = has_tmp || s == S::kLsTmp || s == S::kLsFirstTmp;
        has_step = has_step || s == S::kLsStep;
    }
    Check(has_tmp && has_step, "ERK_SSP_10s4o_2N: uses the varTmp forms and LS_STEP");
    Check(Shapes("ERK_4s4o", true) == std::vector<S>{S::kWErkFirst, S::kWErkTbs1, S::kWErkTbs1, S::kWErkLast},
          "ERK_4s4o: weighted forms");
}

// ---------------------------------------------------------------------------
// D. Multi-point fields (Rank 1/2/3), sub-boxes, AdvanceVarlist
//
// The (undamped) oscillator is linear and has no spatial coupling, so with
// the initial condition u = amp(p), v = 0 every point evolves as amp(p) times
// the single-point solution. Points outside the box must not change.
// ---------------------------------------------------------------------------

double Amp(size_t p) { return 1.0 + 1.0e-3 * static_cast<double>(p % 1000); }

template <int Rank>
void CheckMultiPoint(std::string_view scheme, const std::array<size_t, Rank>& extents, const BoxRange<Rank>& box,
                     bool use_varlist, const std::string& label)
{
    const double dt = 0.05, omg = 2.0 * kPi;
    const int nstep = 20;

    // Reference: single point with amplitude 1
    double u_ref = 1.0;
    {
        TimeIntRK<1> t1(scheme, dt, 2, {1});
        Field<1> u({1}), v({1});
        u.H()[0] = 1.0;
        u.a.UpdateDevice();
        const auto du = u.D(), dv = v.D();
        for (int n = 0; n < nstep; ++n) {
            for (int s = 0; s < t1.Nstage(); ++s) {
                const int tb = t1.TendBufIndex(s);
                const auto tu = t1.TendBufEx(kIdU, tb), tv = t1.TendBufEx(kIdV, tb);
                ParallelFor(1, [=](size_t i) {
                    tu(i) = omg * dv(i);
                    tv(i) = -omg * du(i);
                });
                t1.Advance(s, du, kIdU, FullBox<1>({1}));
                t1.Advance(s, dv, kIdV, FullBox<1>({1}));
            }
        }
        u.a.UpdateHost();
        u_ref = u.H()[0];
    }

    TimeIntRK<Rank> tint(scheme, dt, 2, extents);
    Field<Rank> u(extents), v(extents);
    const size_t np = Product<Rank>(extents);
    for (size_t p = 0; p < np; ++p) u.H()[p] = Amp(p);
    u.a.UpdateDevice();
    const auto du = u.D(), dv = v.D();
    const auto fu = u.Flat(), fv = v.Flat();

    for (int n = 0; n < nstep; ++n) {
        for (int s = 0; s < tint.Nstage(); ++s) {
            const int tb = tint.TendBufIndex(s);
            const auto tu = Flat<Rank>(tint.TendBufEx(kIdU, tb)), tv = Flat<Rank>(tint.TendBufEx(kIdV, tb));
            ParallelFor(np, [=](size_t p) {
                tu(p) = omg * fv(p);
                tv(p) = -omg * fu(p);
            });
            if (use_varlist) {
                tint.AdvanceVarlist(s, {du, dv}, {kIdU, kIdV}, box);
            } else {
                tint.Advance(s, du, kIdU, box);
                tint.Advance(s, dv, kIdV, box);
            }
        }
    }
    u.a.UpdateHost();

    // Column-major flat index -> multi-index
    double max_err = 0.0;
    bool outside_unchanged = true;
    for (size_t p = 0; p < np; ++p) {
        size_t r = p;
        bool inside = true;
        for (int d = 0; d < Rank; ++d) {
            const size_t i = r % extents[d];
            r /= extents[d];
            inside = inside && box.lo[d] <= i && i < box.hi[d];
        }
        if (inside) {
            max_err = std::max(max_err, std::abs(u.H()[p] - Amp(p) * u_ref));
        } else {
            outside_unchanged = outside_unchanged && u.H()[p] == Amp(p);
        }
    }
    Check(max_err < 1.0e-12, std::string(scheme) + ", " + label + ": every point in the box matches the reference");
    Check(outside_unchanged, std::string(scheme) + ", " + label + ": points outside the box are unchanged");
}

void TestMultiPoint()
{
    for (const char* scheme : {"ERK_SSP_10s4o_2N", "ERK_4s4o", "ERK_1s1o"}) {
        CheckMultiPoint<1>(scheme, {7}, FullBox<1>({7}), false, "Rank=1");
        CheckMultiPoint<2>(scheme, {4, 3}, FullBox<2>({4, 3}), true, "Rank=2, varlist");
        BoxRange<3> sub;
        sub.lo = {1, 0, 2};
        sub.hi = {3, 2, 4};
        CheckMultiPoint<3>(scheme, {4, 3, 5}, sub, false, "Rank=3, sub-box");
        CheckMultiPoint<3>(scheme, {4, 3, 5}, sub, true, "Rank=3, sub-box, varlist");
    }
    // Many points: every OpenMP thread gets a share
    CheckMultiPoint<3>("ERK_SSP_3s3o", {16, 8, 100}, FullBox<3>({16, 8, 100}), true, "Rank=3, 12800 points");
}

//! AdvanceVarlist of nv variables (more than one kernel updates, 8) in a
//! sub-box, the variables listed in reverse order of their IDs, gives the same
//! values, bit for bit, as Advance of each variable.
void CheckVarlistManyVars(std::string_view scheme, int nv)
{
    const double dt = 0.05;
    const std::array<size_t, 2> ext = {5, 4};
    BoxRange<2> box;
    box.lo = {1, 0};
    box.hi = {4, 3};
    const size_t np = Product<2>(ext);
    TimeIntRK<2> ta(scheme, dt, nv, ext), tb(scheme, dt, nv, ext);
    std::vector<Field<2>> fa, fb;
    for (int v = 0; v < nv; ++v) {
        fa.emplace_back(ext);
        fb.emplace_back(ext);
    }
    for (int v = 0; v < nv; ++v) {
        for (size_t p = 0; p < np; ++p) fa[v].H()[p] = fb[v].H()[p] = 1.0 + 0.1 * v + 0.01 * static_cast<double>(p);
        fa[v].a.UpdateDevice();
        fb[v].a.UpdateDevice();
    }
    std::vector<View<double, 2, DeviceSpace>> vb;
    std::vector<int> ids;
    for (int v = nv - 1; v >= 0; --v) {
        vb.push_back(fb[v].D());
        ids.push_back(v);
    }
    for (int n = 0; n < 3; ++n) {
        for (int s = 0; s < ta.Nstage(); ++s) {
            const int slot = ta.TendBufIndex(s);
            for (int v = 0; v < nv; ++v) {
                const double k = 0.3 + 0.1 * v;
                const auto qa = fa[v].Flat(), qb = fb[v].Flat();
                const auto tea = Flat<2>(ta.TendBufEx(v, slot)), teb = Flat<2>(tb.TendBufEx(v, slot));
                ParallelFor(np, [=](size_t p) {
                    tea(p) = -k * qa(p) + 0.01 * s;
                    teb(p) = -k * qb(p) + 0.01 * s;
                });
                ta.Advance(s, fa[v].D(), v, box);
            }
            tb.AdvanceVarlist(s, vb, ids, box);
        }
    }
    Fence();
    bool same = true;
    for (int v = 0; v < nv; ++v) {
        fa[v].a.UpdateHost();
        fb[v].a.UpdateHost();
        for (size_t p = 0; p < np; ++p) same = same && (fa[v].H()[p] == fb[v].H()[p]);
    }
    Check(same, std::string(scheme) + ": AdvanceVarlist of " + std::to_string(nv) + " variables == Advance of each");
}

void TestVarlistManyVars()
{
    for (const char* scheme : {"ERK_SSP_3s3o", "ERK_SSP_4s3o", "ERK_4s4o", "ERK_SSP_10s4o_2N", "IMEX_ARK324"}) {
        CheckVarlistManyVars(scheme, 11);
    }
    CheckVarlistManyVars("ERK_4s4o", 16);
}

// ---------------------------------------------------------------------------
// E. AdvanceTracerVar
// ---------------------------------------------------------------------------

// With a constant weight w (dw == dw0), q*w must evolve exactly as the
// variable Q advanced by Advance with the same tendency (here dQ/dt = -k*Q).
void CheckTracerConstantWeight(std::string_view scheme)
{
    const size_t n = 6;
    const double dt = 0.1, k = 0.7;
    TimeIntRK<1> tint(scheme, dt, 2, {n});
    const BoxRange<1> box = FullBox<1>({n});
    constexpr int kIdQ = 0, kIdW = 1;

    Field<1> q({n}), Q({n}), w({n}), dw({n});
    for (size_t i = 0; i < n; ++i) {
        w.H()[i] = 1.0 + 0.1 * static_cast<double>(i);
        dw.H()[i] = 0.05 * static_cast<double>(i);  // dw == dw0: the weight is w + dw at any time
        q.H()[i] = 2.0 - 0.1 * static_cast<double>(i);
        Q.H()[i] = q.H()[i] * (w.H()[i] + dw.H()[i]);
    }
    q.a.UpdateDevice();
    Q.a.UpdateDevice();
    w.a.UpdateDevice();
    dw.a.UpdateDevice();
    const auto dq = q.D(), dQ = Q.D(), dwb = w.D(), ddw = dw.D();

    for (int step = 0; step < 5; ++step) {
        for (int s = 0; s < tint.Nstage(); ++s) {
            const int tb = tint.TendBufIndex(s);
            const auto tq = tint.TendBufEx(kIdQ, tb), tQ = tint.TendBufEx(kIdW, tb);
            ParallelFor(n, [=](size_t i) {
                tq(i) = -k * dq(i) * (dwb(i) + ddw(i));
                tQ(i) = -k * dQ(i);
            });
            tint.AdvanceTracerVar(s, dq, kIdQ, box, ddw, ddw, dwb);
            tint.Advance(s, dQ, kIdW, box);
        }
    }
    q.a.UpdateHost();
    Q.a.UpdateHost();
    double err = 0.0;
    for (size_t i = 0; i < n; ++i) err = std::max(err, std::abs(q.H()[i] * (w.H()[i] + dw.H()[i]) - Q.H()[i]));
    Check(err < 1.0e-13, std::string(scheme) + ": AdvanceTracerVar with a constant weight matches Advance of w*q");
}

// With a zero tendency, q_final*(w_base+dw) == q0*(w_base+dw0) exactly
// (up to rounding) for any scheme, whatever the time dependence of the weight.
template <int Rank>
void CheckTracerMassConservation(std::string_view scheme, const std::array<size_t, Rank>& extents)
{
    TimeIntRK<Rank> tint(scheme, 0.1, 1, extents);
    const size_t n = Product<Rank>(extents);

    Field<Rank> q(extents), wb(extents), dw0(extents), dw(extents);
    std::vector<double> mass0(n);
    for (size_t i = 0; i < n; ++i) {
        q.H()[i] = 1.0 + 0.1 * static_cast<double>(i);
        wb.H()[i] = 1.0;
        dw0.H()[i] = 0.05 * static_cast<double>(i);
        dw.H()[i] = 0.2 + 0.01 * static_cast<double>(i);
        mass0[i] = q.H()[i] * (wb.H()[i] + dw0.H()[i]);
    }
    for (auto* f : {&q, &wb, &dw0, &dw}) f->a.UpdateDevice();

    for (int s = 0; s < tint.Nstage(); ++s) {
        const auto t = Flat<Rank>(tint.TendBufEx(0, tint.TendBufIndex(s)));
        ParallelFor(n, [=](size_t i) { t(i) = 0.0; });
        tint.AdvanceTracerVar(s, q.D(), 0, FullBox<Rank>(extents), dw.D(), dw0.D(), wb.D());
    }
    q.a.UpdateHost();
    double err = 0.0;
    for (size_t i = 0; i < n; ++i) err = std::max(err, std::abs(q.H()[i] * (wb.H()[i] + dw.H()[i]) - mass0[i]));
    Check(err < 1.0e-12, std::string(scheme) + ": AdvanceTracerVar conserves the mass under a zero tendency");
}

void TestTracer()
{
    for (const char* scheme :
         {"ERK_1s1o", "ERK_4s4o", "ERK_SSP_2s2o", "ERK_SSP_3s3o", "ERK_SSP_5s3o_2N2*", "ERK_SSP_10s4o_2N"}) {
        CheckTracerConstantWeight(scheme);
    }
    CheckTracerMassConservation<1>("ERK_SSP_3s3o", {5});
    CheckTracerMassConservation<2>("ERK_4s4o", {2, 3});
    CheckTracerMassConservation<3>("ERK_SSP_10s4o_2N", {2, 2, 3});
    CheckTracerMassConservation<1>("ERK_1s1o", {4});

    TimeIntRK<1> imex("IMEX_ARK232", 0.1, 1, {2});
    Field<1> f({2});
    CheckThrows([&] { imex.AdvanceTracerVar(0, f.D(), 0, FullBox<1>({2}), f.D(), f.D(), f.D()); },
                "AdvanceTracerVar with an IMEX scheme");

    TimeIntRK<1> erk("ERK_SSP_3s3o", 0.1, 1, {2});
    Field<1> small({1});
    CheckThrows([&] { erk.AdvanceTracerVar(0, f.D(), 0, FullBox<1>({2}), small.D(), f.D(), f.D()); },
                "AdvanceTracerVar with dw of another shape");
    CheckThrows([&] { erk.AdvanceTracerVar(0, f.D(), 0, FullBox<1>({2}), f.D(), small.D(), f.D()); },
                "AdvanceTracerVar with dw0 of another shape");
    CheckThrows([&] { erk.AdvanceTracerVar(0, f.D(), 0, FullBox<1>({2}), f.D(), f.D(), small.D()); },
                "AdvanceTracerVar with w_base of another shape");
}

// ---------------------------------------------------------------------------
// F. Buffers and argument checks
// ---------------------------------------------------------------------------

void TestBuffersAndArgs()
{
    TimeIntRK<2> tint("IMEX_ARK324", 0.1, 3, {4, 5});
    const auto t00 = tint.TendBufEx(0, 0), t01 = tint.TendBufEx(0, 1), t10 = tint.TendBufEx(1, 0);
    Check(t00.extent(0) == 4 && t00.extent(1) == 5, "TendBufEx: a field of the shape given to the constructor");
    Check(t01.data() == t00.data() + 20 && t10.data() == t00.data() + 20 * tint.TendBufSize(),
          "tendency buffers are contiguous per variable: (size..., tend_buf_size, var_num)");
    Check(tint.TendBufIm(2, 3).data() != nullptr, "TendBufIm of an IMEX scheme");
    CheckThrows([&] { (void)tint.TendBufEx(3, 0); }, "TendBufEx with varID out of range");
    CheckThrows([&] { (void)tint.TendBufEx(0, 4); }, "TendBufEx with slot out of range");

    Field<2> wrong({5, 4});
    CheckThrows([&] { tint.Advance(0, wrong.D(), 0, FullBox<2>({4, 5})); }, "Advance with a field of another shape");
    Field<2> ok({4, 5});
    CheckThrows([&] { tint.Advance(0, ok.D(), 0, FullBox<2>({4, 6})); }, "Advance with a box outside the field");

    TimeIntRK<1> erk("ERK_4s4o", 0.1, 1, {2});
    CheckThrows([&] { (void)erk.TendBufIm(0, 0); }, "TendBufIm of an explicit scheme");
    CheckThrows([&] { TimeIntRK<1> t("NO_SUCH_SCHEME", 0.1, 1, {2}); }, "constructing with an unknown scheme");
}

}  // namespace

int main()
{
    return RunTestMain("test_timeint_rk_cpp", [] {
        TestConvergenceRates();
        TestStoreVar0Imex();
        TestShuOsherToButcher();
        TestStagePlan();
        TestMultiPoint();
        TestVarlistManyVars();
        TestTracer();
        TestBuffersAndArgs();
        Fence();
    });
}
