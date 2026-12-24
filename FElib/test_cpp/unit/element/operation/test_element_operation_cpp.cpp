// Unit test of scale_element_operation (TensorProd3DOp / General3DOp and the batched operations).
//
// References are the dense element matrices of HexahedralElement (checked in
// element_hex_cpp): Dx = Dx1 q, ..., Lift = Lift fq, LiftVertical = Lift with
// the lateral face values zeroed, VFilterPM1 = GenModalTruncationMat(p_h, p_v - 1) q.
// Both operators are run on the device (batched) and on the host (member
// functions), with compile-time extents (p_h == p_v <= 15) and run-time ones.
// The modal filter operators (tensor-product and general) are compared with
// the dense ModalFilter (checked in element_modalfilter_cpp). FusedDiv and
// FusedGrad are compared with the dense matrices for both operators.

#include <algorithm>
#include <cmath>
#include <string>
#include <type_traits>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::utility::DualArray;
using FElib::utility::Fence;
using FElib::utility::HostView;
namespace el = FElib::element;
using namespace FElib::test;

namespace {

constexpr double kTol = 1.0e-12;
constexpr std::size_t kNe = 5;

std::string Tag(int ph, int pv, bool lumped)
{
    return " (p_h=" + std::to_string(ph) + ", p_v=" + std::to_string(pv) + (lumped ? ", lumped)" : ")");
}

//! Deterministic pseudo-random values in [-1, 1).
void Fill(HostView<double, 2> a, unsigned seed)
{
    unsigned s = seed;
    for (std::size_t j = 0; j < a.extent(1); ++j)
        for (std::size_t i = 0; i < a.extent(0); ++i) {
            s = s * 1664525u + 1013904223u;
            a(i, j) = static_cast<double>(s >> 8) / static_cast<double>(1u << 24) * 2.0 - 1.0;
        }
}

//! out(:, e) = A in(:, e)
void DenseApply(HostView<const double, 2> A, HostView<const double, 2> in, std::vector<double>& out)
{
    const std::size_t m = A.extent(0), n = A.extent(1), ne = in.extent(1);
    out.assign(m * ne, 0.0);
    for (std::size_t e = 0; e < ne; ++e)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < m; ++i) out[i + e * m] += A(i, j) * in(j, e);
}

//! max |a - b| / max(max |b|, 1)
double RelDiff(HostView<const double, 2> a, const std::vector<double>& b)
{
    double d = 0.0, s = 1.0;
    for (std::size_t e = 0; e < a.extent(1); ++e)
        for (std::size_t i = 0; i < a.extent(0); ++i) {
            const double r = b[i + e * a.extent(0)];
            d = std::max(d, std::abs(a(i, e) - r));
            s = std::max(s, std::abs(r));
        }
    return d / s;
}

struct Refs {
    std::vector<double> dx, dy, dz, lift, liftv, vf, div;
};

//! Runs every batched operation of op (device) and compares with the references.
template <typename Op>
void CheckBatched(const Op& op, const DualArray<double>& q, const DualArray<double>& fq, const Refs& ref,
                  std::size_t np, std::size_t nfp, const std::string& what)
{
    const auto qd = q.DeviceView<2>(np, kNe);
    const auto fx = q.DeviceView<2>(np, kNe);  // Div: fx = fy = fz = q
    const auto fqd = fq.DeviceView<2>(nfp, kNe);
    DualArray<double> out(np * kNe);
    const auto od = out.DeviceView<2>(np, kNe);
    const auto oh = out.HostView<2>(np, kNe);

    auto run = [&](auto apply, const std::vector<double>& r, const std::string& name) {
        apply();
        Fence();
        out.UpdateHost();
        const double d = RelDiff(oh, r);
        Check(d < kTol, what + ": " + name + " (rel. diff " + std::to_string(d) + ")");
    };
    run([&] { el::ApplyDx(op, qd, od); }, ref.dx, "ApplyDx = Dx1 q");
    run([&] { el::ApplyDy(op, qd, od); }, ref.dy, "ApplyDy = Dx2 q");
    run([&] { el::ApplyDz(op, qd, od); }, ref.dz, "ApplyDz = Dx3 q");
    run([&] { el::ApplyLift(op, fqd, od); }, ref.lift, "ApplyLift = Lift fq");
    run([&] { el::ApplyLiftVertical(op, fqd, od); }, ref.liftv, "ApplyLiftVertical = Lift fq (lateral faces zeroed)");
    run([&] { el::ApplyVFilterPM1(op, qd, od); }, ref.vf, "ApplyVFilterPM1 = ModalTruncation(p_h, p_v-1) q");
    run([&] { el::Div(op, fx, fx, fx, fqd, od); }, ref.div, "Div = (Dx1 + Dx2 + Dx3) q + Lift fq");
}

//! Calls the member functions of a host operator element by element.
template <typename Op>
void CheckHostMembers(const Op& op, HostView<const double, 2> q, HostView<const double, 2> fq, const Refs& ref,
                      std::size_t nh, std::size_t nv, const std::string& what)
{
    const std::size_t np = nh * nh * nv;
    std::vector<double> dx(np * kNe), dz(np * kNe), lift(np * kNe), vf(np * kNe);
    for (std::size_t e = 0; e < kNe; ++e) {
        auto qe = [&](std::size_t n) { return q(n, e); };
        auto fqe = [&](std::size_t fp) { return fq(fp, e); };
        for (std::size_t k = 0; k < nv; ++k)
            for (std::size_t j = 0; j < nh; ++j)
                for (std::size_t i = 0; i < nh; ++i) {
                    const std::size_t n = i + j * nh + k * nh * nh + e * np;
                    dx[n] = op.Dx(qe, i, j, k);
                    dz[n] = op.Dz(qe, i, j, k);
                    lift[n] = op.Lift(fqe, i, j, k);
                    vf[n] = op.VFilterPM1(qe, i, j, k);
                }
    }
    auto diff = [&](const std::vector<double>& a, const std::vector<double>& b) {
        return RelDiff(HostView<const double, 2>(a.data(), np, kNe), b);
    };
    Check(diff(dx, ref.dx) < kTol && diff(dz, ref.dz) < kTol && diff(lift, ref.lift) < kTol && diff(vf, ref.vf) < kTol,
          what + ": host member functions Dx, Dz, Lift, VFilterPM1");
}

void TestAgainstDense(int ph, int pv, bool lumped)
{
    const std::string tag = Tag(ph, pv, lumped);
    HexahedralElement hex(ph, pv, lumped);
    const std::size_t nh = hex.Nnode_h1D(), nv = hex.Nnode_v();
    const std::size_t np = hex.Np(), nfp = hex.NfpTot();

    ElementOperationTensorProd3D tp(hex);
    ElementOperationGeneral gen(hex);

    DualArray<double> q(np * kNe), fq(nfp * kNe);
    Fill(q.HostView<2>(np, kNe), 12345u + 7u * ph + pv);
    Fill(fq.HostView<2>(nfp, kNe), 54321u + 11u * ph + pv);
    q.UpdateDevice();
    fq.UpdateDevice();
    const HostView<const double, 2> qh = q.HostView<2>(np, kNe);
    const HostView<const double, 2> fqh = fq.HostView<2>(nfp, kNe);

    Refs ref;
    DenseApply(hex.Dx1(), qh, ref.dx);
    DenseApply(hex.Dx2(), qh, ref.dy);
    DenseApply(hex.Dx3(), qh, ref.dz);
    DenseApply(hex.Lift(), fqh, ref.lift);
    {
        std::vector<double> fqv(nfp * kNe);
        const std::size_t is = 4 * nh * nv;
        for (std::size_t e = 0; e < kNe; ++e)
            for (std::size_t fp = 0; fp < nfp; ++fp) fqv[fp + e * nfp] = fp >= is ? fqh(fp, e) : 0.0;
        DenseApply(hex.Lift(), HostView<const double, 2>(fqv.data(), nfp, kNe), ref.liftv);
    }
    {
        std::vector<double> tr(np * np);
        hex.GenModalTruncationMat(ph, pv - 1, HostView<double, 2>(tr.data(), np, np));
        DenseApply(HostView<const double, 2>(tr.data(), np, np), qh, ref.vf);
    }
    ref.div.resize(np * kNe);
    for (std::size_t n = 0; n < np * kNe; ++n) ref.div[n] = ref.dx[n] + ref.dy[n] + ref.dz[n] + ref.lift[n];

    // Which extents the batched tensor-product operations use.
    bool fixed = false;
    el::DispatchExtents(tp.DeviceOp(), [&](const auto& o) {
        fixed = !std::is_same<std::decay_t<decltype(o.nh)>, std::size_t>::value;
    });
    const bool expect_fixed = ph == pv && ph <= el::kTensorProdMaxOrder;
    Check(fixed == expect_fixed, "DispatchExtents uses " + std::string(expect_fixed ? "compile-time" : "run-time") +
                                     " extents" + tag);

    CheckBatched(tp.DeviceOp(), q, fq, ref, np, nfp, "TensorProd3D" + tag);
    CheckBatched(gen.DeviceOp(), q, fq, ref, np, nfp, "General" + tag);
    CheckHostMembers(tp.HostOp(), qh, fqh, ref, nh, nv, "TensorProd3D" + tag);
    CheckHostMembers(gen.HostOp(), qh, fqh, ref, nh, nv, "General" + tag);
}

//! FusedDiv: out(n, v, e) = 2 div[v] - q(n, v, e) with
//! div[v] = (E11 Dx1 Fx_v + E22 Dx2 Fy_v + E33 Dx3 Fz_v + Lift fq_v) / Gsqrt and
//! F_d,v = (d + 1 + v) q(:, v, e) + 0.5 d, against the dense matrices, for both operators.
void TestFusedDiv(int ph, int pv)
{
    constexpr std::size_t kNVar = 3;
    const std::string tag = Tag(ph, pv, false);
    HexahedralElement hex(ph, pv, false);
    const std::size_t np = hex.Np(), nfp = hex.NfpTot();
    ElementOperationTensorProd3D tp(hex);
    ElementOperationGeneral gen(hex);

    DualArray<double> q(np * kNVar * kNe), fq(nfp * kNVar * kNe), met(np * 4 * kNe);
    Fill(q.HostView<2>(np * kNVar, kNe), 777u + 5u * ph + pv);
    Fill(fq.HostView<2>(nfp * kNVar, kNe), 888u + 5u * ph + pv);
    Fill(met.HostView<2>(np * 4, kNe), 999u + 5u * ph + pv);
    for (std::size_t i = 0; i < np * 4 * kNe; ++i) met.HostView()(i) = 1.0 + 0.5 * met.HostView()(i);  // [0.5, 1.5)
    q.UpdateDevice();
    fq.UpdateDevice();
    met.UpdateDevice();
    // metric: E11, E22, E33, Gsqrt = met(:, 0..3, e) -> separate (Np, Ne) arrays
    DualArray<double> e11(np * kNe), e22(np * kNe), e33(np * kNe), g(np * kNe);
    {
        DualArray<double>* m[4] = {&e11, &e22, &e33, &g};
        for (int c = 0; c < 4; ++c) {
            for (std::size_t e = 0; e < kNe; ++e)
                for (std::size_t n = 0; n < np; ++n) m[c]->HostView()(n + np * e) = met.HostView()(n + np * (c + 4 * e));
            m[c]->UpdateDevice();
        }
    }

    // reference
    const auto qh = q.HostView<3>(np, kNVar, kNe);
    const auto fqh = fq.HostView<3>(nfp, kNVar, kNe);
    std::vector<double> ref(np * kNVar * kNe);
    for (std::size_t v = 0; v < kNVar; ++v) {
        std::vector<double> fv[3], fqv(nfp * kNe), d[4];
        for (std::size_t dd = 0; dd < 3; ++dd) {
            fv[dd].resize(np * kNe);
            for (std::size_t e = 0; e < kNe; ++e)
                for (std::size_t n = 0; n < np; ++n) fv[dd][n + np * e] = (dd + 1.0 + v) * qh(n, v, e) + 0.5 * dd;
        }
        for (std::size_t e = 0; e < kNe; ++e)
            for (std::size_t fp = 0; fp < nfp; ++fp) fqv[fp + nfp * e] = fqh(fp, v, e);
        DenseApply(hex.Dx1(), HostView<const double, 2>(fv[0].data(), np, kNe), d[0]);
        DenseApply(hex.Dx2(), HostView<const double, 2>(fv[1].data(), np, kNe), d[1]);
        DenseApply(hex.Dx3(), HostView<const double, 2>(fv[2].data(), np, kNe), d[2]);
        DenseApply(hex.Lift(), HostView<const double, 2>(fqv.data(), nfp, kNe), d[3]);
        for (std::size_t e = 0; e < kNe; ++e)
            for (std::size_t n = 0; n < np; ++n) {
                const std::size_t i = n + np * e;
                const double div = (e11.HostView()(i) * d[0][i] + e22.HostView()(i) * d[1][i] +
                                    e33.HostView()(i) * d[2][i] + d[3][i]) /
                                   g.HostView()(i);
                ref[n + np * (v + kNVar * e)] = 2.0 * div - qh(n, v, e);
            }
    }

    DualArray<double> out(np * kNVar * kNe), work(np * 3 * kNVar * kNe);
    const auto qd = q.DeviceView<3>(np, kNVar, kNe);
    const auto od = out.DeviceView<3>(np, kNVar, kNe);
    const el::DivMetric metric{e11.DeviceView<2>(np, kNe), e22.DeviceView<2>(np, kNe), e33.DeviceView<2>(np, kNe),
                               g.DeviceView<2>(np, kNe)};
    const auto flux = [=](const auto&, const el::NodeIndex& nd, double(&f)[3][kNVar]) {
        for (std::size_t v = 0; v < kNVar; ++v)
            for (std::size_t d = 0; d < 3; ++d) f[d][v] = (d + 1.0 + v) * qd(nd.n, v, nd.ke) + 0.5 * d;
    };
    const auto tend = [=](const auto&, const el::NodeIndex& nd, const double(&div)[kNVar]) {
        for (std::size_t v = 0; v < kNVar; ++v) od(nd.n, v, nd.ke) = 2.0 * div[v] - qd(nd.n, v, nd.ke);
    };
    auto run = [&](const auto& op, FElib::utility::DeviceView<double, 4> wd, const std::string& name) {
        std::fill(out.HostView().data(), out.HostView().data() + np * kNVar * kNe, 0.0);
        out.UpdateDevice();
        el::FusedDiv<kNVar>(op, kNe, flux, fq.DeviceView<3>(nfp, kNVar, kNe), metric, tend, wd);
        Fence();
        out.UpdateHost();
        const double d = RelDiff(out.HostView<2>(np * kNVar, kNe), ref);
        Check(d < kTol, name + tag + " (rel. diff " + std::to_string(d) + ")");
    };
    const auto wd = work.DeviceView<4>(np, 3, kNVar, kNe);
    run(tp.DeviceOp(), wd, "FusedDiv (TensorProd3D)");
    run(gen.DeviceOp(), wd, "FusedDiv (General)");
#ifndef _OPENACC
    // the host implementation does not use work
    const FElib::utility::DeviceView<double, 4> no_work(nullptr, 0, 0, 0, 0);
    run(tp.DeviceOp(), no_work, "FusedDiv (TensorProd3D, host, without work)");
    run(gen.DeviceOp(), no_work, "FusedDiv (General, host, without work)");
#else
    CheckThrows([&] { el::FusedDiv<kNVar>(gen.DeviceOp(), kNe, flux, fq.DeviceView<3>(nfp, kNVar, kNe), metric, tend,
                                          FElib::utility::DeviceView<double, 4>(nullptr, 0, 0, 0, 0)); },
                "FusedDiv (General) without work" + tag);
#endif
    // errors
    CheckThrows([&] { el::FusedDiv<kNVar>(tp.DeviceOp(), kNe, flux, fq.DeviceView<3>(nfp, kNVar - 1, kNe), metric, tend, wd); },
                "FusedDiv with fq of a wrong shape" + tag);
}

//! FusedGrad: out(n, c, e) = 2 g[c] - (c + 1) q0 with g[0] = E11 Dx1 q0 + Lift fq_0,
//! g[1] = E22 Dx2 q0 + Lift fq_1, g[2] = E33 Dx3 q1 + Lift fq_2 (0 without the vertical part),
//! against the dense matrices, for both operators.
void TestFusedGrad(int ph, int pv)
{
    const std::string tag = Tag(ph, pv, false);
    HexahedralElement hex(ph, pv, false);
    const std::size_t np = hex.Np(), nfp = hex.NfpTot();
    ElementOperationTensorProd3D tp(hex);
    ElementOperationGeneral gen(hex);

    DualArray<double> q(np * 2 * kNe), fq(nfp * 3 * kNe), out(np * 3 * kNe), work(np * 2 * kNe);
    Fill(q.HostView<2>(np * 2, kNe), 1777u + 5u * ph + pv);
    Fill(fq.HostView<2>(nfp * 3, kNe), 1888u + 5u * ph + pv);
    q.UpdateDevice();
    fq.UpdateDevice();
    DualArray<double> met[3] = {DualArray<double>(np * kNe), DualArray<double>(np * kNe), DualArray<double>(np * kNe)};
    for (unsigned c = 0; c < 3; ++c) {
        Fill(met[c].HostView<2>(np, kNe), 1999u + 7u * c + ph);
        met[c].UpdateDevice();
    }

    const auto qh = q.HostView<3>(np, 2, kNe);
    const auto fqh = fq.HostView<3>(nfp, 3, kNe);
    const auto reference = [&](bool vertical) {
        std::vector<double> ref(np * 3 * kNe);
        for (std::size_t c = 0; c < 3; ++c) {
            std::vector<double> qc(np * kNe), fc(nfp * kNe), d, lift;
            for (std::size_t e = 0; e < kNe; ++e) {
                for (std::size_t n = 0; n < np; ++n) qc[n + np * e] = qh(n, c == 2 ? 1 : 0, e);
                for (std::size_t fp = 0; fp < nfp; ++fp) fc[fp + nfp * e] = fqh(fp, c, e);
            }
            DenseApply(c == 0 ? hex.Dx1() : (c == 1 ? hex.Dx2() : hex.Dx3()),
                       HostView<const double, 2>(qc.data(), np, kNe), d);
            DenseApply(hex.Lift(), HostView<const double, 2>(fc.data(), nfp, kNe), lift);
            for (std::size_t e = 0; e < kNe; ++e) {
                for (std::size_t n = 0; n < np; ++n) {
                    const std::size_t i = n + np * e;
                    const double g = c == 2 && !vertical ? 0.0 : met[c].HostView()(i) * d[i] + lift[i];
                    ref[n + np * (c + 3 * e)] = 2.0 * g - (c + 1.0) * qh(n, 0, e);
                }
            }
        }
        return ref;
    };

    const auto qd = q.DeviceView<3>(np, 2, kNe);
    const auto od = out.DeviceView<3>(np, 3, kNe);
    const auto fd = fq.DeviceView<3>(nfp, 3, kNe);
    const auto view = [&](int c) { return met[c].DeviceView<2>(np, kNe); };
    const el::DivMetric metric{view(0), view(1), view(2), {}};
    const auto val = [=](const auto&, const el::NodeIndex& nd, double(&v)[2]) {
        v[0] = qd(nd.n, 0, nd.ke);
        v[1] = qd(nd.n, 1, nd.ke);
    };
    const auto res = [=](const auto&, const el::NodeIndex& nd, const double(&g)[3]) {
        for (std::size_t c = 0; c < 3; ++c) od(nd.n, c, nd.ke) = 2.0 * g[c] - (c + 1.0) * qd(nd.n, 0, nd.ke);
    };
    const auto wd = work.DeviceView<3>(np, 2, kNe);
    const auto run = [&](const auto& op, bool vertical, const std::string& name) {
        std::fill(out.HostView().data(), out.HostView().data() + np * 3 * kNe, 0.0);
        out.UpdateDevice();
        el::FusedGrad(op, kNe, val, fd, metric, res, wd, vertical);
        Fence();
        out.UpdateHost();
        const double d = RelDiff(out.HostView<2>(np * 3, kNe), reference(vertical));
        Check(d < kTol, name + (vertical ? "" : ", without the vertical part") + tag + " (rel. diff " +
                            std::to_string(d) + ")");
    };
    for (const bool vertical : {true, false}) {
        run(tp.DeviceOp(), vertical, "FusedGrad (TensorProd3D)");
        run(gen.DeviceOp(), vertical, "FusedGrad (General)");
    }
    CheckThrows([&] { el::FusedGrad(tp.DeviceOp(), kNe, val, fq.DeviceView<3>(nfp * 3, 1, kNe), metric, res, wd); },
                "FusedGrad with fq of a wrong shape" + tag);
}

//! VFilterPM1 keeps polynomials of degree < p_v in z and removes the top vertical mode.
void TestVFilter()
{
    const int p = 4;
    HexahedralElement hex(p, p, false);
    ElementOperationTensorProd3D tp(hex);
    const auto op = tp.HostOp();
    const std::size_t nh = hex.Nnode_h1D(), nv = hex.Nnode_v();
    const auto x = hex.x1(), y = hex.x2(), z = hex.x3();

    double err_keep = 0.0, err_top = 0.0;
    // P_p(z) Legendre of degree 4: (35 z^4 - 30 z^2 + 3) / 8
    auto P4 = [](double t) { return (35.0 * t * t * t * t - 30.0 * t * t + 3.0) / 8.0; };
    for (std::size_t k = 0; k < nv; ++k)
        for (std::size_t j = 0; j < nh; ++j)
            for (std::size_t i = 0; i < nh; ++i) {
                const std::size_t n = i + j * nh + k * nh * nh;
                auto low = [&](std::size_t m) { return x(m) * x(m) * x(m) * x(m) * y(m) * z(m) * z(m) * z(m); };
                err_keep = std::max(err_keep, std::abs(op.VFilterPM1(low, i, j, k) - low(n)));
                auto top = [&](std::size_t m) { return x(m) * y(m) * P4(z(m)) + z(m); };
                err_top = std::max(err_top, std::abs(op.VFilterPM1(top, i, j, k) - z(n)));
            }
    Check(err_keep < kTol, "VFilterPM1 keeps x^4 y z^3 (p = 4)");
    Check(err_top < kTol, "VFilterPM1 removes x y P_4(z) and keeps z (p = 4)");
}

void TestModalFilter(int ph, int pv, bool tend)
{
    const std::string tag = " (p_h=" + std::to_string(ph) + ", p_v=" + std::to_string(pv) + ")" +
                            (tend ? " (tend_flag)" : "");
    const el::ModalFilterParams prm_h{0.5, 20.0, 4}, prm_v{0.25, 5.0, 2};
    const HexahedralElement hex(ph, pv, false);
    const std::size_t nh = hex.Nnode_h1D(), nv = hex.Nnode_v(), np = hex.Np();

    const el::ModalFilter dense(hex, prm_h, prm_v, tend);
    const el::ModalFilter3DTensorProd tp(hex, prm_h, prm_v, tend);
    const el::ModalFilter3DGeneral gen(hex, prm_h, prm_v, tend);

    DualArray<double> q(np * kNe), out(np * kNe), work(np * kNe);
    Fill(q.HostView<2>(np, kNe), 777u + 13u * ph + pv);
    q.UpdateDevice();
    const HostView<const double, 2> qh = q.HostView<2>(np, kNe);
    std::vector<double> ref;
    DenseApply(dense.FilterMat(), qh, ref);

    bool fixed = false;
    el::DispatchExtents(tp.DeviceOp(), [&](const auto& o) {
        fixed = !std::is_same<std::decay_t<decltype(o.nh)>, std::size_t>::value;
    });
    Check(fixed == (ph == pv), "ModalFilter3DTensorProd: dispatch to compile-time extents iff p_h == p_v" + tag);

    const auto qd = q.DeviceView<2>(np, kNe);
    const auto od = out.DeviceView<2>(np, kNe);
    const auto wd = work.DeviceView<2>(np, kNe);
    const auto oh = out.HostView<2>(np, kNe);
    el::ApplyModalFilter(tp.DeviceOp(), qd, od, wd);
    Fence();
    out.UpdateHost();
    Check(RelDiff(oh, ref) < kTol, "ApplyModalFilter (tensor-product, 3 passes) = FilterMat q" + tag);
    el::ApplyModalFilter(gen.DeviceOp(), qd, od, wd);
    Fence();
    out.UpdateHost();
    Check(RelDiff(oh, ref) < kTol, "ApplyModalFilter (general) = FilterMat q" + tag);

    // Host: the three passes by the member functions, and the general Filter.
    const auto top = tp.HostOp();
    const auto gop = gen.HostOp();
    std::vector<double> a(np * kNe), b(np * kNe), c(np * kNe), g(np * kNe);
    auto each = [&](auto f) {
        for (std::size_t e = 0; e < kNe; ++e)
            for (std::size_t k = 0; k < nv; ++k)
                for (std::size_t j = 0; j < nh; ++j)
                    for (std::size_t i = 0; i < nh; ++i) f(e, i, j, k, i + j * nh + k * nh * nh + e * np);
    };
    each([&](std::size_t e, std::size_t i, std::size_t j, std::size_t k, std::size_t n) {
        a[n] = top.FilterX([&](std::size_t m) { return qh(m, e); }, i, j, k);
        g[n] = gop.Filter([&](std::size_t m) { return qh(m, e); }, i, j, k);
    });
    each([&](std::size_t e, std::size_t i, std::size_t j, std::size_t k, std::size_t n) {
        b[n] = top.FilterY([&](std::size_t m) { return a[m + e * np]; }, i, j, k);
    });
    each([&](std::size_t e, std::size_t i, std::size_t j, std::size_t k, std::size_t n) {
        c[n] = top.FilterZ([&](std::size_t m) { return b[m + e * np]; }, i, j, k);
    });
    Check(RelDiff(HostView<const double, 2>(c.data(), np, kNe), ref) < kTol &&
              RelDiff(HostView<const double, 2>(g.data(), np, kNe), ref) < kTol,
          "host member functions: FilterZ(FilterY(FilterX q)) and Filter q = FilterMat q" + tag);
}

void TestModalFilterErrors()
{
    const HexahedralElement hex(2, 2, false);
    const el::ModalFilter3DTensorProd tp(hex, {0.5, 36.0, 16}, {0.5, 36.0, 16});
    const el::ModalFilter3DGeneral gen(hex, {0.5, 36.0, 16}, {0.5, 36.0, 16});
    const std::size_t np = hex.Np();
    DualArray<double> a(np * 2), b(np * 2), w(np * 2), c(np * 3);
    const auto ad = a.DeviceView<2>(np, 2), bd = b.DeviceView<2>(np, 2), wd = w.DeviceView<2>(np, 2);
    CheckThrows([&] { el::ApplyModalFilter(tp.DeviceOp(), ad, ad, wd); }, "ApplyModalFilter with out = q");
    CheckThrows([&] { el::ApplyModalFilter(gen.DeviceOp(), ad, ad, wd); }, "ApplyModalFilter (general) with out = q");
    CheckThrows([&] { el::ApplyModalFilter(tp.DeviceOp(), ad, bd, bd); }, "ApplyModalFilter with work = out");
    CheckThrows([&] { el::ApplyModalFilter(tp.DeviceOp(), ad, c.DeviceView<2>(np, 3), wd); },
                "ApplyModalFilter with a different number of elements");
    CheckThrows([&] { el::ApplyModalFilter(tp.DeviceOp(), ad, bd, c.DeviceView<2>(np, 3)); },
                "ApplyModalFilter with a work of a wrong shape");
}

void TestErrors()
{
    const HexahedralElement hex(2, 2, false);
    const ElementOperationTensorProd3D tp(hex);
    const std::size_t np = hex.Np(), nfp = hex.NfpTot();
    DualArray<double> a(np * 2), b(nfp * 2), c(np * 3);
    CheckThrows([&] { el::ApplyDx(tp.DeviceOp(), a.DeviceView<2>(np, 2), c.DeviceView<2>(np, 3)); },
                "ApplyDx with a different number of elements");
    CheckThrows([&] { el::ApplyLift(tp.DeviceOp(), a.DeviceView<2>(np, 2), a.DeviceView<2>(np, 2)); },
                "ApplyLift with an input of Np rows");
    CheckThrows([&] { el::ApplyDz(tp.DeviceOp(), b.DeviceView<2>(nfp, 2), a.DeviceView<2>(np, 2)); },
                "ApplyDz with an input of NfpTot rows");
}

}  // namespace

int main()
{
    return RunTestMain("test_element_operation_cpp", [] {
        const int orders[][2] = {{1, 1}, {3, 3}, {7, 7}, {3, 2}, {2, 4}, {8, 6}};
        for (const auto& o : orders) {
            TestAgainstDense(o[0], o[1], false);
            TestAgainstDense(o[0], o[1], true);
        }
        TestVFilter();
        TestErrors();
        const int dorders[][2] = {{1, 1}, {3, 3}, {7, 7}, {3, 2}, {2, 4}};
        for (const auto& o : dorders) TestFusedDiv(o[0], o[1]);
        for (const auto& o : dorders) TestFusedGrad(o[0], o[1]);
        const int forders[][2] = {{1, 1}, {3, 3}, {7, 7}, {3, 2}, {2, 4}};
        for (const auto& o : forders) TestModalFilter(o[0], o[1], false);
        TestModalFilter(3, 3, true);
        TestModalFilterErrors();
    });
}
