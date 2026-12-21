// Performance comparison of the element operations of the hexahedral element:
// C++ (scale_element_operation, TensorProd3DOp) versus Fortran
// (ElementOperationTensorProd3D_P* of FElib/src/element), on the same input.
//
//   OpenACC build: C++ kernels vs the Fortran GPU driver (ElementOperationGPU_*)
//   host build:    C++ kernels (OpenMP) vs the Fortran CPU path of the solvers
//                  (type-bound procedures applied element by element in an
//                  OpenMP loop)
//
// Operations (p_h = p_v = p):
//   DivVar5     div = (E11 Dx Fx + E22 Dy Fy + E33 Dz Fz + Lift ebnd) / Gsqrt for 5 variables
//               (Fortran GPU: ElementOperationGPU_DivVar5; CPU: Div_var5 + the weighting of
//               the HEVE solver)
//   VFilterPM1  out = VFilterPM1 q
//   ModalFilter out = FilterMat q for 5 variables (tensor-product, 3 passes)
//
// C++ variants (besides the library's ApplyVFilterPM1 / ApplyModalFilter):
//   fused             DivVar5 in one kernel (member functions of TensorProd3DOp)
//   fused, run-time nh  the same without the compile-time extents of DispatchExtents
//   3 kernels         DivVar5 split as the Fortran GPU driver (x, y, z + Lift)
//   flat / flat 1D    other loop mappings than the library's ForEachNode
//                     (gangs over (k, ke), vector over ij); see Map below
//
// Each C++ result is compared with the Fortran one (relative max difference).
// Times are the median over trials of the mean time of `iters` calls; GB/s is
// the minimum memory traffic (each input read and each output written once)
// divided by the time.
//
// Usage: bench_element_operation [orders (default 3,5,7)] [MiB per operation] [iters]
//   MiB per operation: the number of elements of each operation is chosen so
//   that its minimum traffic is about this size (default: 1024 with OpenACC,
//   256 on the host).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_modalfilter.hpp"
#include "element/scale_element_operation.hpp"
#include "scale_cbind_scalelib.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

extern "C" {
void felib_bench_f_init(int porder, double etac_h, double alpha_h, int ord_h, double etac_v, double alpha_v,
                        int ord_v, int* ok);
void felib_bench_f_final();
void felib_bench_f_wait();
#ifdef _OPENACC
void felib_bench_f_divvar5_gpu(int ne, const double* fx, const double* fy, const double* fz, const double* ebnd,
                               const double* e11, const double* e22, const double* e33, const double* gsqrt,
                               double* div);
void felib_bench_f_vfilterpm1_gpu(int ne, const double* in, double* out);
void felib_bench_f_modalfilter_var5_gpu(int ne, const double* in, double* work, double* out);
#else
// The Fortran GPU driver exists only in OpenACC builds; never called here (kDevice == false).
void felib_bench_f_divvar5_gpu(int, const double*, const double*, const double*, const double*, const double*,
                               const double*, const double*, const double*, double*) { std::abort(); }
void felib_bench_f_vfilterpm1_gpu(int, const double*, double*) { std::abort(); }
void felib_bench_f_modalfilter_var5_gpu(int, const double*, double*, double*) { std::abort(); }
#endif
void felib_bench_f_divvar5_cpu(int ne, const double* flux, const double* ebnd, const double* e11, const double* e22,
                               const double* e33, const double* gsqrt, double* div);
void felib_bench_f_vfilterpm1_cpu(int ne, const double* in, double* out);
void felib_bench_f_modalfilter_var5_cpu(int ne, const double* in, double* out);
}

namespace {

namespace el = FElib::element;
namespace ut = FElib::utility;
using Real = double;
using Arr = ut::DualArray<Real>;
using std::size_t;

constexpr double kTol = 1.0e-12;
const el::ModalFilterParams kFilterParams{0.5, 36.0, 16};

#ifdef _OPENACC
constexpr bool kDevice = true;
constexpr double kDefaultMiB = 1024.0;
#else
constexpr bool kDevice = false;
constexpr double kDefaultMiB = 256.0;
#endif

struct Options {
    std::vector<int> orders{3, 5, 7};
    double mib = kDefaultMiB;
    int iters = 20;
    int trials = 5;
};

int g_failures = 0;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

//! Deterministic pseudo-random values in [lo, hi).
void Fill(Arr& a, unsigned seed, double lo = -1.0, double hi = 1.0)
{
    auto h = a.HostView();
    unsigned s = seed;
    for (size_t i = 0; i < h.extent(0); ++i) {
        s = s * 1664525u + 1013904223u;
        h(i) = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
    }
}

const Real* H(const Arr& a) { return a.HostView().data(); }
Real* Hm(Arr& a) { return a.HostView().data(); }

void Sync()
{
    ut::FenceAll();
    felib_bench_f_wait();
}

//! Median over trials of the mean time [s] of iters calls of f (after two warm-up calls).
template <typename F>
double TimeIt(const Options& opt, F&& f)
{
    f();
    f();
    Sync();
    std::vector<double> t;
    for (int tr = 0; tr < opt.trials; ++tr) {
        const auto t0 = std::chrono::steady_clock::now();
        for (int it = 0; it < opt.iters; ++it) f();
        Sync();
        const auto t1 = std::chrono::steady_clock::now();
        t.push_back(std::chrono::duration<double>(t1 - t0).count() / opt.iters);
    }
    std::sort(t.begin(), t.end());
    return t[t.size() / 2];
}

//! max_i |a(map(i)) - ref(i)| / max(max |ref|, tiny); map: index of ref -> index of a
template <typename Map>
double RelDiff(const Arr& a, const Arr& ref, Map map)
{
    const Real* pa = H(a);
    const Real* pr = H(ref);
    const size_t n = ref.HostView().extent(0);
    double d = 0.0, s = 1.0e-300;
    for (size_t i = 0; i < n; ++i) {
        d = std::max(d, std::abs(pa[map(i)] - pr[i]));
        s = std::max(s, std::abs(pr[i]));
    }
    return d / s;
}
double RelDiff(const Arr& a, const Arr& ref)
{
    return RelDiff(a, ref, [](size_t i) { return i; });
}

void Report(int p, size_t ne, const char* op, const char* impl, double sec, double bytes, double reldiff,
            double t_ref)
{
    std::printf("%2d %8zu  %-12s %-26s %10.4f %9.1f %8.3f", p, ne, op, impl, sec * 1.0e3, bytes / sec * 1.0e-9,
                t_ref / sec);
    if (reldiff < 0.0) {
        std::printf("   (reference)\n");
    } else {
        const bool ok = reldiff <= kTol;
        if (!ok) ++g_failures;
        std::printf("   %.2e %s\n", reldiff, ok ? "ok" : "FAILED");
    }
    std::fflush(stdout);
}

size_t NeFor(const Options& opt, double bytes_per_elem)
{
    return std::max<size_t>(1, static_cast<size_t>(opt.mib * 1024.0 * 1024.0 / bytes_per_elem));
}

// ---------------------------------------------------------------------------
// C++ DivVar5 kernels. Layouts as the Fortran GPU driver:
//   fx, fy, fz, div: (nh*nh, 5, nv, Ne) = Fortran (nh, nh, 5, nv, Ne)
//   eb: (NfpTot, 5, Ne);  e11, e22, e33, g: (Np, Ne)
// ---------------------------------------------------------------------------

struct DivVar5Args {
    ut::DeviceView<const Real, 4> fx, fy, fz;
    ut::DeviceView<const Real, 3> eb;
    ut::DeviceView<const Real, 2> e11, e22, e33, g;
    ut::DeviceView<Real, 4> div;
};

//! The values of variable v of element ke of f (nh*nh, 5, nv, Ne) as a function of the node index m.
template <typename O>
auto Var(const O& o, const ut::DeviceView<const Real, 4>& f, size_t v, size_t ke)
{
    const size_t nh2 = o.nh * o.nh;
    const Real* p = f.data() + nh2 * (v + 5 * o.nv * ke);
    return [=](size_t m) { return p[m % nh2 + (m / nh2) * 5 * nh2]; };
}

//! The loop mapping over the nodes (ij, k) of the elements ke:
//!   GangVector: gangs over (k, ke), vector over ij (as the library's ForEachNode)
//!   Flat:       gang vector over all (ij, k, ke) (utility::ParallelFor, collapse(3))
//!   Flat1D:     one loop over n0*n1*n2, the indices computed in the body (divisions by
//!               n0 and n1, compile-time constants with Fixed extents, instead of the
//!               run-time divisions of the collapsed loop)
enum class Map { GangVector, Flat, Flat1D };

//! nh * nh, keeping a compile-time extent compile-time.
template <size_t N>
el::Fixed<N * N> Sq(el::Fixed<N>)
{
    return {};
}
inline size_t Sq(size_t n) { return n * n; }

template <Map M, typename N0, typename N1, typename F>
void Launch(N0 n0, N1 n1, size_t n2, F f)
{
    if constexpr (M == Map::Flat) {
        ut::ParallelFor(n0, n1, n2, f);
    } else if constexpr (M == Map::Flat1D) {
        ut::ParallelFor(n0 * n1 * n2, [=](size_t t) {
            const size_t i01 = t % (n0 * n1);
            f(i01 % n0, i01 / n0, t / (n0 * n1));
        });
    } else {
        ut::ParallelForGangVector(n0, n1, n2, f);
    }
}

//! One kernel: all four terms and the weighting for the five variables of a node.
template <Map M = Map::GangVector, typename O>
void DivVar5Fused(const O& op, const DivVar5Args& a, size_t ne)
{
    Launch<M>(Sq(op.nh), op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        const size_t i = ij % o.nh, j = ij / o.nh, n = ij + k * o.nh * o.nh;
        const Real e11 = a.e11(n, ke), e22 = a.e22(n, ke), e33 = a.e33(n, ke), rg = 1.0 / a.g(n, ke);
        for (size_t v = 0; v < 5; ++v) {
            const Real s = e11 * o.Dx(Var(o, a.fx, v, ke), i, j, k) + e22 * o.Dy(Var(o, a.fy, v, ke), i, j, k) +
                           e33 * o.Dz(Var(o, a.fz, v, ke), i, j, k) +
                           o.Lift([&](size_t fp) { return a.eb(fp, v, ke); }, i, j, k);
            a.div(ij, v, k, ke) = s * rg;
        }
    });
}

//! Three kernels as the Fortran GPU driver: x, y, then z + Lift + weighting.
template <typename O>
void DivVar5Split(const O& op, const DivVar5Args& a, size_t ne)
{
    const size_t nh2 = op.nh * op.nh;
    ut::ParallelForGangVector(nh2, op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        const size_t i = ij % o.nh, j = ij / o.nh;
        const Real e11 = a.e11(ij + k * o.nh * o.nh, ke);
        for (size_t v = 0; v < 5; ++v) a.div(ij, v, k, ke) = e11 * o.Dx(Var(o, a.fx, v, ke), i, j, k);
    });
    ut::ParallelForGangVector(nh2, op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        const size_t i = ij % o.nh, j = ij / o.nh;
        const Real e22 = a.e22(ij + k * o.nh * o.nh, ke);
        for (size_t v = 0; v < 5; ++v) a.div(ij, v, k, ke) += e22 * o.Dy(Var(o, a.fy, v, ke), i, j, k);
    });
    ut::ParallelForGangVector(nh2, op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        const size_t i = ij % o.nh, j = ij / o.nh, n = ij + k * o.nh * o.nh;
        const Real e33 = a.e33(n, ke), rg = 1.0 / a.g(n, ke);
        for (size_t v = 0; v < 5; ++v) {
            const Real s = a.div(ij, v, k, ke) + e33 * o.Dz(Var(o, a.fz, v, ke), i, j, k) +
                           o.Lift([&](size_t fp) { return a.eb(fp, v, ke); }, i, j, k);
            a.div(ij, v, k, ke) = s * rg;
        }
    });
}

//! out = VFilterPM1 q with the given mapping (the library's ApplyVFilterPM1 uses GangVector).
template <Map M, typename O>
void VFilterPM1Map(const O& op, ut::DeviceView<const Real, 2> q, ut::DeviceView<Real, 2> out, size_t ne)
{
    Launch<M>(Sq(op.nh), op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        out(ij + k * o.nh * o.nh, ke) = o.VFilterPM1([&](size_t n) { return q(n, ke); }, ij % o.nh, ij / o.nh, k);
    });
}

//! out = FilterMat q with the given mapping, three passes as the library's ApplyModalFilter.
template <Map M, typename O>
void ModalFilterMap(const O& op, ut::DeviceView<const Real, 2> q, ut::DeviceView<Real, 2> out,
                    ut::DeviceView<Real, 2> work, size_t ne)
{
    const ut::DeviceView<const Real, 2> outc = out, workc = work;
    const auto nh2 = Sq(op.nh);
    Launch<M>(nh2, op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        out(ij + k * o.nh * o.nh, ke) = o.FilterX([&](size_t n) { return q(n, ke); }, ij % o.nh, ij / o.nh, k);
    });
    Launch<M>(nh2, op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        work(ij + k * o.nh * o.nh, ke) = o.FilterY([&](size_t n) { return outc(n, ke); }, ij % o.nh, ij / o.nh, k);
    });
    Launch<M>(nh2, op.nv, ne, [=, o = op](size_t ij, size_t k, size_t ke) {
        out(ij + k * o.nh * o.nh, ke) = o.FilterZ([&](size_t n) { return workc(n, ke); }, ij % o.nh, ij / o.nh, k);
    });
}

// ---------------------------------------------------------------------------
// Benchmarks
// ---------------------------------------------------------------------------

void BenchDivVar5(const Options& opt, int p, const el::TensorProd3DOp<>& op)
{
    const size_t nh = op.nh, nv = op.nv, nh2 = nh * nh, np = op.Np(), nfp = op.NfpTot();
    const double bpe = 8.0 * (15 * np + 4 * np + 5 * nfp + 5 * np);
    const size_t ne = NeFor(opt, bpe);
    const double bytes = bpe * ne;

    Arr fx(np * 5 * ne), fy(np * 5 * ne), fz(np * 5 * ne), eb(nfp * 5 * ne);
    Arr e11(np * ne), e22(np * ne), e33(np * ne), g(np * ne);
    Arr div_c(np * 5 * ne), div_f(np * 5 * ne);
    Fill(fx, 1);
    Fill(fy, 2);
    Fill(fz, 3);
    Fill(eb, 4);
    Fill(e11, 5, 0.5, 1.5);
    Fill(e22, 6, 0.5, 1.5);
    Fill(e33, 7, 0.5, 1.5);
    Fill(g, 8, 1.0, 2.0);
    for (Arr* a : {&fx, &fy, &fz, &eb, &e11, &e22, &e33, &g}) a->UpdateDevice();

    const DivVar5Args args{fx.DeviceView<4>(nh2, 5, nv, ne), fy.DeviceView<4>(nh2, 5, nv, ne),
                           fz.DeviceView<4>(nh2, 5, nv, ne), eb.DeviceView<3>(nfp, 5, ne),
                           e11.DeviceView<2>(np, ne),        e22.DeviceView<2>(np, ne),
                           e33.DeviceView<2>(np, ne),        g.DeviceView<2>(np, ne),
                           div_c.DeviceView<4>(nh2, 5, nv, ne)};

    // Fortran
    double t_f = 0.0;
    std::function<double(const Arr&)> check;
    if (kDevice) {
        t_f = TimeIt(opt, [&] {
            felib_bench_f_divvar5_gpu(static_cast<int>(ne), H(fx), H(fy), H(fz), H(eb), H(e11), H(e22), H(e33), H(g),
                                      Hm(div_f));
        });
        div_f.UpdateHost();
        Report(p, ne, "DivVar5", "Fortran GPU driver", t_f, bytes, -1.0, t_f);
        check = [&](const Arr& c) { return RelDiff(c, div_f); };
    } else {
        // the CPU path takes flux(Np, 3, 5, Ne) and returns div(Np, Ne, 5)
        Arr flux(np * 15 * ne);
        {
            Real* pf = Hm(flux);
            const Real* src[3] = {H(fx), H(fy), H(fz)};
            for (size_t ke = 0; ke < ne; ++ke)
                for (size_t v = 0; v < 5; ++v)
                    for (size_t d = 0; d < 3; ++d)
                        for (size_t n = 0; n < np; ++n)
                            pf[n + np * (d + 3 * (v + 5 * ke))] = src[d][n % nh2 + nh2 * (v + 5 * (n / nh2 + nv * ke))];
        }
        t_f = TimeIt(opt, [&] {
            felib_bench_f_divvar5_cpu(static_cast<int>(ne), H(flux), H(eb), H(e11), H(e22), H(e33), H(g), Hm(div_f));
        });
        Report(p, ne, "DivVar5", "Fortran CPU (per element)", t_f, bytes, -1.0, t_f);
        // div_f(n, ke, v) <-> div_c(n % nh2, v, n / nh2, ke)
        check = [&, np, ne, nh2, nv](const Arr& c) {
            return RelDiff(c, div_f, [=](size_t idx) {
                const size_t n = idx % np, ke = (idx / np) % ne, v = idx / (np * ne);
                return n % nh2 + nh2 * (v + 5 * (n / nh2 + nv * ke));
            });
        };
    }

    // C++
    const auto run = [&](const char* name, auto&& launch) {
        const double t = TimeIt(opt, launch);
        div_c.UpdateHost();
        Report(p, ne, "DivVar5", name, t, bytes, check(div_c), t_f);
    };
    run("C++ fused", [&] { el::DispatchExtents(op, [&](const auto& o) { DivVar5Fused(o, args, ne); }); });
    run("C++ fused, run-time nh", [&] { DivVar5Fused(op, args, ne); });
    run("C++ fused, flat", [&] {
        el::DispatchExtents(op, [&](const auto& o) { DivVar5Fused<Map::Flat>(o, args, ne); });
    });
    run("C++ fused, flat 1D", [&] {
        el::DispatchExtents(op, [&](const auto& o) { DivVar5Fused<Map::Flat1D>(o, args, ne); });
    });
    run("C++ 3 kernels", [&] { el::DispatchExtents(op, [&](const auto& o) { DivVar5Split(o, args, ne); }); });
}

void BenchVFilterPM1(const Options& opt, int p, const el::TensorProd3DOp<>& op)
{
    const size_t np = op.Np();
    const double bpe = 8.0 * 2 * np;
    const size_t ne = NeFor(opt, bpe);
    const double bytes = bpe * ne;

    Arr q(np * ne), out_c(np * ne), out_f(np * ne);
    Fill(q, 11);
    q.UpdateDevice();

    const int ine = static_cast<int>(ne);
    const double t_f = kDevice ? TimeIt(opt, [&] { felib_bench_f_vfilterpm1_gpu(ine, H(q), Hm(out_f)); })
                               : TimeIt(opt, [&] { felib_bench_f_vfilterpm1_cpu(ine, H(q), Hm(out_f)); });
    out_f.UpdateHost();
    Report(p, ne, "VFilterPM1", kDevice ? "Fortran GPU driver" : "Fortran CPU (per element)", t_f, bytes, -1.0, t_f);

    const auto qd = q.DeviceView<2>(np, ne);
    const auto od = out_c.DeviceView<2>(np, ne);
    const double t = TimeIt(opt, [&] { el::ApplyVFilterPM1(op, qd, od); });
    out_c.UpdateHost();
    Report(p, ne, "VFilterPM1", "C++ ApplyVFilterPM1", t, bytes, RelDiff(out_c, out_f), t_f);

    const double t2 = TimeIt(opt, [&] {
        el::DispatchExtents(op, [&](const auto& o) { VFilterPM1Map<Map::Flat>(o, qd, od, ne); });
    });
    out_c.UpdateHost();
    Report(p, ne, "VFilterPM1", "C++ flat", t2, bytes, RelDiff(out_c, out_f), t_f);

    const double t3 = TimeIt(opt, [&] {
        el::DispatchExtents(op, [&](const auto& o) { VFilterPM1Map<Map::Flat1D>(o, qd, od, ne); });
    });
    out_c.UpdateHost();
    Report(p, ne, "VFilterPM1", "C++ flat 1D", t3, bytes, RelDiff(out_c, out_f), t_f);
}

void BenchModalFilter(const Options& opt, int p, const el::ModalFilter3DTensorProdOp<>& op)
{
    const size_t np = op.Np();
    const double bpe = 8.0 * 10 * np;
    const size_t ne = NeFor(opt, bpe);
    const double bytes = bpe * ne;

    Arr q(np * ne * 5), work(np * ne), out_c(np * ne * 5), out_f(np * ne * 5);
    Fill(q, 21);
    q.UpdateDevice();

    const int ine = static_cast<int>(ne);
    const double t_f = kDevice
                           ? TimeIt(opt, [&] { felib_bench_f_modalfilter_var5_gpu(ine, H(q), Hm(work), Hm(out_f)); })
                           : TimeIt(opt, [&] { felib_bench_f_modalfilter_var5_cpu(ine, H(q), Hm(out_f)); });
    out_f.UpdateHost();
    Report(p, ne, "ModalFilter", kDevice ? "Fortran GPU driver" : "Fortran CPU (per element)", t_f, bytes, -1.0, t_f);

    const Real* qd = q.DeviceView().data();
    Real* od = out_c.DeviceView().data();
    const auto wd = work.DeviceView<2>(np, ne);
    const double t = TimeIt(opt, [&] {
        for (size_t v = 0; v < 5; ++v) {
            el::ApplyModalFilter(op, ut::DeviceView<const Real, 2>(qd + v * np * ne, np, ne),
                                 ut::DeviceView<Real, 2>(od + v * np * ne, np, ne), wd);
        }
    });
    out_c.UpdateHost();
    Report(p, ne, "ModalFilter", "C++ ApplyModalFilter x5", t, bytes, RelDiff(out_c, out_f), t_f);

    const double t2 = TimeIt(opt, [&] {
        el::DispatchExtents(op, [&](const auto& o) {
            for (size_t v = 0; v < 5; ++v) {
                ModalFilterMap<Map::Flat>(o, ut::DeviceView<const Real, 2>(qd + v * np * ne, np, ne),
                                          ut::DeviceView<Real, 2>(od + v * np * ne, np, ne), wd, ne);
            }
        });
    });
    out_c.UpdateHost();
    Report(p, ne, "ModalFilter", "C++ flat x5", t2, bytes, RelDiff(out_c, out_f), t_f);

    const double t3 = TimeIt(opt, [&] {
        el::DispatchExtents(op, [&](const auto& o) {
            for (size_t v = 0; v < 5; ++v) {
                ModalFilterMap<Map::Flat1D>(o, ut::DeviceView<const Real, 2>(qd + v * np * ne, np, ne),
                                            ut::DeviceView<Real, 2>(od + v * np * ne, np, ne), wd, ne);
            }
        });
    });
    out_c.UpdateHost();
    Report(p, ne, "ModalFilter", "C++ flat 1D x5", t3, bytes, RelDiff(out_c, out_f), t_f);
}

Options ParseArgs(int argc, char** argv)
{
    Options opt;
    if (argc > 1) {
        opt.orders.clear();
        std::stringstream ss(argv[1]);
        std::string tok;
        while (std::getline(ss, tok, ',')) opt.orders.push_back(std::stoi(tok));
    }
    if (argc > 2) opt.mib = std::stod(argv[2]);
    if (argc > 3) opt.iters = std::stoi(argv[3]);
    return opt;
}

}  // namespace

int main(int argc, char** argv)
{
    const Options opt = ParseArgs(argc, argv);
    FElib::common::ScaleSetup("bench_element_operation");

#ifdef _OPENACC
    std::printf("# build: OpenACC (device)\n");
#elif defined(_OPENMP)
    std::printf("# build: host, OpenMP (%d threads)\n", omp_get_max_threads());
#else
    std::printf("# build: host, serial\n");
#endif
    std::printf("# %.0f MiB per operation, %d calls x %d trials (median), tolerance %.0e\n", opt.mib, opt.iters,
                opt.trials, kTol);
    std::printf("# p       Ne  operation    implementation               time[ms]      GB/s  speedup   rel.diff\n");

    for (const int p : opt.orders) {
        int ok = 0;
        felib_bench_f_init(p, kFilterParams.etac, kFilterParams.alpha, kFilterParams.order, kFilterParams.etac,
                           kFilterParams.alpha, kFilterParams.order, &ok);
        if (!ok) {
            std::printf("felib_bench_f_init failed (the Fortran side must be built with RP = double)\n");
            return 1;
        }
        {
            const el::HexahedralElement elem(p, p, false);
            const el::ElementOperationTensorProd3D eop(elem);
            const el::ModalFilter3DTensorProd mf(elem, kFilterParams, kFilterParams);
            BenchDivVar5(opt, p, eop.DeviceOp());
            BenchVFilterPM1(opt, p, eop.DeviceOp());
            BenchModalFilter(opt, p, mf.DeviceOp());
        }
        felib_bench_f_final();
    }

    if (g_failures > 0) std::printf("%d comparisons FAILED\n", g_failures);
    FElib::common::ScaleFinalize();
    return g_failures > 0 ? 1 : 0;
}
