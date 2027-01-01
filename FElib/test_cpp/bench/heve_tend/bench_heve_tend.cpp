// Prototype of the fused solver kernels: the volume (interior) terms of the HEVE
// tendency of the nonhydrostatic 3D dynamical core (Fortran:
// scale_atm_dyn_dgm_nonhydro3d_rhot_heve[_gpu]), C++ versus Fortran, on the
// hexahedral element with p_h = p_v.
//
// The solver part (the fluxes at a node and the tendencies at a node) is written
// once (HeveTend below) and handed to element::FusedDiv:
//
//   tend(o, node, div) with div = (E11 Dx Fx + E22 Dy Fy + E33 Dz Fz + Lift ebnd) / Gsqrt
//   for the five variables, F = flux(o, node)
//
// C++ variants:
//   FusedDiv   the library's choice: per node on the device, element by element
//              with vectorized 1D passes on the host
//   per node   (host builds) the per-node implementation forced on the host
//              (operation_detail::FusedDivPerNode), for comparison
//
// Fortran references (bench_heve_tend_f.F90, loops copied from the solvers):
//   OpenACC build: cal_tend_interior_gpu (flux kernel, ElementOperationGPU_DivVar5,
//                  ElementOperationGPU_VFilterPM1, tendency kernel)
//   host build:    the element loop of cal_tend (Div_var5 and VFilterPM1 element
//                  by element, OpenMP)
// The boundary flux del_flux (NfpTot, 5, Ne) is an input (its computation needs the
// mesh). Ne2D = Ne / 4 (ke2d = ke % Ne2D).
//
// Usage: bench_heve_tend [orders (default 3,5,7)] [MiB] [iters]
//   MiB: the number of elements is chosen so that the inputs and outputs (read and
//   written once) are about this size (default: 1024 with OpenACC, 256 on the host).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "scale_cbind_scalelib.hpp"
#include "scale_const.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

#define HEVE_F_PARAMS                                                                                               \
    int ne, int ne2d, double grav, double *dens_dt, double *momx_dt, double *momy_dt, double *momz_dt,              \
        double *rhot_dt, const double *ddens, const double *momx, const double *momy, const double *momz,           \
        const double *drhot, const double *dpres, const double *del_flux, const double *dens_hyd,                   \
        const double *therm_hyd, const double *coriolis, const double *dphyddx, const double *dphyddy,              \
        const double *dens_tp, const double *momx_tp, const double *momy_tp, const double *momz_tp,                 \
        const double *rhot_tp, const double *rhoh_p, const double *pres_hyd, const double *rtot, const double *cptot, \
        const double *gsqrt, const double *gsqrth, const double *g13, const double *g23, const double *e11,         \
        const double *e22, const double *e33

extern "C" {
void felib_heve_f_init(int porder, int* ok);
void felib_heve_f_final();
void felib_heve_f_wait();
void felib_heve_f_tend_cpu(HEVE_F_PARAMS);
#ifdef _OPENACC
void felib_heve_f_tend_gpu(HEVE_F_PARAMS, double* flux2d, double* fluxz, double* tend_tmp, double* drho);
#else
// exists only in OpenACC builds; never called here (kDevice == false)
void felib_heve_f_tend_gpu(...) { std::abort(); }
#endif
}

namespace {

namespace el = FElib::element;
namespace ut = FElib::utility;
using Real = double;
using Arr = ut::DualArray<Real>;
using std::size_t;
using V2 = ut::DeviceView<const Real, 2>;

constexpr double kTol = 1.0e-12;
constexpr size_t kNeZ = 4;  //< Ne / Ne2D

#ifdef _OPENACC
constexpr bool kDevice = true;
constexpr double kDefaultMiB = 1024.0;
#else
constexpr bool kDevice = false;
constexpr double kDefaultMiB = 256.0;
#endif

// ===========================================================================
// "Solver" part: written once for the host and the device
// ===========================================================================

enum : size_t { kDens = 0, kRhot = 1, kMomz = 2, kMomx = 3, kMomy = 4 };  // Fortran *_VID - 1

struct HeveIn {
    V2 ddens, momx, momy, momz, drhot, dpres;  //< (Np, Ne)
    V2 dens_hyd, therm_hyd, pres_hyd, rtot, cptot, dphyddx, dphyddy;
    V2 dens_tp, momx_tp, momy_tp, momz_tp, rhot_tp, rhoh_p;
    V2 gsqrt, g13, g23, e11, e22, e33;
    V2 gsqrth, coriolis;                       //< (nh*nh, Ne2D)
    ut::DeviceView<const Real, 3> del_flux;    //< (NfpTot, 5, Ne)
    size_t ne2d;
    Real grav;
};

struct HeveOut {
    ut::DeviceView<Real, 2> dens_dt, momx_dt, momy_dt, momz_dt, rhot_dt;  //< (Np, Ne)
};

//! kPerNode: force the per-node implementation (for comparison on the host).
template <bool kPerNode>
void HeveTend(const el::TensorProd3DOp<>& op, size_t ne, const HeveIn& in, const HeveOut& out,
              ut::DeviceView<Real, 4> work)
{
    // the fluxes at a node (cal_tend_interior_gpu, first kernel)
    const auto flux = [=](const auto&, const el::NodeIndex& nd, Real(&F)[3][5]) {
        const size_t n = nd.n, ke = nd.ke, ke2d = ke % in.ne2d;
        const Real g = in.gsqrt(n, ke);
        const Real rgsqrtv = 1.0 / (g / in.gsqrth(nd.ij, ke2d));
        const Real rdens = 1.0 / (in.ddens(n, ke) + in.dens_hyd(n, ke));
        const Real momx = in.momx(n, ke), momy = in.momy(n, ke), momz = in.momz(n, ke);

        const Real mx = g * momx, my = g * momy;
        const Real mz = g * (momz * rgsqrtv + in.g13(n, ke) * momx + in.g23(n, ke) * momy);
        F[0][kDens] = mx;
        F[1][kDens] = my;
        F[2][kDens] = mz;

        const Real pt = (in.therm_hyd(n, ke) + in.drhot(n, ke)) * rdens;
        F[0][kRhot] = mx * pt;
        F[1][kRhot] = my * pt;
        F[2][kRhot] = mz * pt;

        const Real gdpres = g * in.dpres(n, ke);
        const Real w_ = momz * rdens;
        F[0][kMomz] = mx * w_;
        F[1][kMomz] = my * w_;
        F[2][kMomz] = mz * w_ + gdpres * rgsqrtv;

        const Real u_ = momx * rdens;
        F[0][kMomx] = mx * u_ + gdpres;
        F[1][kMomx] = my * u_;
        F[2][kMomx] = mz * u_ + gdpres * in.g13(n, ke);

        const Real v_ = momy * rdens;
        F[0][kMomy] = mx * v_;
        F[1][kMomy] = my * v_ + gdpres;
        F[2][kMomy] = mz * v_ + gdpres * in.g23(n, ke);
    };

    // the tendencies at a node (cal_tend_interior_gpu, last kernel), div = tend_tmp
    const auto tend = [=](const auto& o, const el::NodeIndex& nd, const Real(&div)[5]) {
        const size_t n = nd.n, ke = nd.ke, ke2d = ke % in.ne2d;
        const Real* dd = &in.ddens(0, ke);
        const Real drho = o.VFilterPM1([&](size_t m) { return dd[m]; }, nd.ij % o.nh, nd.ij / o.nh, nd.k);

        out.dens_dt(n, ke) = -div[kDens] + in.dens_tp(n, ke);
        out.rhot_dt(n, ke) = -div[kRhot] + in.rhot_tp(n, ke) +
                             in.rhoh_p(n, ke) * in.rtot(n, ke) * (in.therm_hyd(n, ke) + in.drhot(n, ke)) /
                                 (in.cptot(n, ke) * (in.pres_hyd(n, ke) + in.dpres(n, ke)));
        out.momz_dt(n, ke) = -div[kMomz] - in.grav * drho + in.momz_tp(n, ke);

        const Real cor = in.coriolis(nd.ij, ke2d);
        out.momx_dt(n, ke) = -div[kMomx] - in.dphyddx(n, ke) + cor * in.momy(n, ke) + in.momx_tp(n, ke);
        out.momy_dt(n, ke) = -div[kMomy] - in.dphyddy(n, ke) - cor * in.momx(n, ke) + in.momy_tp(n, ke);
    };

    const el::DivMetric metric{in.e11, in.e22, in.e33, in.gsqrt};
    if constexpr (kPerNode) {
        el::DispatchExtents(op, [&](const auto& o) {
            el::operation_detail::FusedDivPerNode<5>(o, ne, flux, in.del_flux, metric, tend, work, ut::kQueueDefault);
        });
    } else {
        el::FusedDiv<5>(op, ne, flux, in.del_flux, metric, tend, work);
    }
}

// ===========================================================================
// Benchmark
// ===========================================================================

struct Options {
    std::vector<int> orders{3, 5, 7};
    double mib = kDefaultMiB;
    int iters = 20;
    int trials = 5;
};

int g_failures = 0;

//! Deterministic pseudo-random values in [lo, hi).
void Fill(Arr& a, unsigned seed, double lo, double hi)
{
    auto h = a.HostView();
    unsigned s = seed * 2654435761u + 12345u;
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
    felib_heve_f_wait();
}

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

//! max_i |a(i) - ref(i)| / max(max |ref|, tiny)
double RelDiff(const Arr& a, const Arr& ref)
{
    const Real* pa = H(a);
    const Real* pr = H(ref);
    const size_t n = ref.HostView().extent(0);
    double d = 0.0, s = 1.0e-300;
    for (size_t i = 0; i < n; ++i) {
        d = std::max(d, std::abs(pa[i] - pr[i]));
        s = std::max(s, std::abs(pr[i]));
    }
    return d / s;
}

void Report(int p, size_t ne, const char* impl, double sec, double bytes, double reldiff, double t_ref)
{
    std::printf("%2d %8zu  %-28s %10.4f %9.1f %8.3f", p, ne, impl, sec * 1.0e3, bytes / sec * 1.0e-9, t_ref / sec);
    if (reldiff < 0.0) {
        std::printf("   (reference)\n");
    } else {
        const bool ok = reldiff <= kTol;
        if (!ok) ++g_failures;
        std::printf("   %.2e %s\n", reldiff, ok ? "ok" : "FAILED");
    }
    std::fflush(stdout);
}

// The inputs, in the order of the Fortran arguments, with their value ranges.
enum In {
    DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DEL_FLUX, DENS_HYD, THERM_HYD, CORIOLIS, DPHYDDX, DPHYDDY,
    DENS_TP, MOMX_TP, MOMY_TP, MOMZ_TP, RHOT_TP, RHOH_P, PRES_HYD, RTOT, CPTOT, GSQRT, GSQRTH, G13, G23,
    E11, E22, E33, kNumIn
};
struct Range {
    double lo, hi;
};
const Range kRange[kNumIn] = {
    {-0.1, 0.1},     {-10.0, 10.0},   {-10.0, 10.0}, {-1.0, 1.0},   {-1.0, 1.0},   {-10.0, 10.0}, {-1.0, 1.0},
    {0.5, 1.2},      {300.0, 400.0},  {-1e-4, 1e-4}, {-1.0, 1.0},   {-1.0, 1.0},   {-1e-3, 1e-3}, {-1e-3, 1e-3},
    {-1e-3, 1e-3},   {-1e-3, 1e-3},   {-1e-3, 1e-3}, {-1.0, 1.0},   {5e4, 1e5},    {280.0, 290.0}, {1000.0, 1010.0},
    {1.0, 2.0},      {1.0, 2.0},      {-0.1, 0.1},   {-0.1, 0.1},   {0.5, 1.5},    {0.5, 1.5},    {0.5, 1.5}};

void Bench(const Options& opt, int p, const el::TensorProd3DOp<>& op)
{
    const size_t nh2 = op.nh * op.nh, np = op.Np(), nfp = op.NfpTot();
    const double bpe = 8.0 * (30 * np + 5 * nfp);  // 25 (Np) inputs + 5 outputs + del_flux
    const size_t ne = std::max<size_t>(
        kNeZ, static_cast<size_t>(opt.mib * 1024.0 * 1024.0 / bpe) / kNeZ * kNeZ);
    const size_t ne2d = ne / kNeZ;
    const double bytes = bpe * ne;

    std::vector<Arr> in;
    for (int f = 0; f < kNumIn; ++f) {
        const size_t n = f == DEL_FLUX ? nfp * 5 * ne : (f == CORIOLIS || f == GSQRTH) ? nh2 * ne2d : np * ne;
        in.emplace_back(n);
        Fill(in.back(), 100 + f, kRange[f].lo, kRange[f].hi);
        in.back().UpdateDevice();
    }
    std::vector<Arr> out_f, out_c;
    for (int v = 0; v < 5; ++v) {
        out_f.emplace_back(np * ne);
        out_c.emplace_back(np * ne);
    }
    const Real grav = FElib::common::Const().GRAV;

    // Fortran
    const auto call_f = [&](auto fn, auto... work) {
        fn(static_cast<int>(ne), static_cast<int>(ne2d), grav, Hm(out_f[0]), Hm(out_f[1]), Hm(out_f[2]),
           Hm(out_f[3]), Hm(out_f[4]), H(in[0]), H(in[1]), H(in[2]), H(in[3]), H(in[4]), H(in[5]), H(in[6]),
           H(in[7]), H(in[8]), H(in[9]), H(in[10]), H(in[11]), H(in[12]), H(in[13]), H(in[14]), H(in[15]),
           H(in[16]), H(in[17]), H(in[18]), H(in[19]), H(in[20]), H(in[21]), H(in[22]), H(in[23]), H(in[24]),
           H(in[25]), H(in[26]), H(in[27]), work...);
    };
    double t_f = 0.0;
    if (kDevice) {
        Arr flux2d(np * 5 * ne * 2), fluxz(np * 5 * ne), tend_tmp(np * 5 * ne), drho(np * ne);
        t_f = TimeIt(opt, [&] {
            call_f(felib_heve_f_tend_gpu, Hm(flux2d), Hm(fluxz), Hm(tend_tmp), Hm(drho));
        });
        for (auto& a : out_f) a.UpdateHost();
        Report(p, ne, "Fortran GPU (interior_gpu)", t_f, bytes, -1.0, t_f);
    } else {
        t_f = TimeIt(opt, [&] { call_f(felib_heve_f_tend_cpu); });
        Report(p, ne, "Fortran CPU (cal_tend)", t_f, bytes, -1.0, t_f);
    }

    // C++
    const auto d2 = [&](int f, size_t n0) { return V2(in[f].DeviceView<2>(n0, f == CORIOLIS || f == GSQRTH ? ne2d : ne)); };
    const HeveIn hin{d2(DDENS, np),    d2(MOMX, np),     d2(MOMY, np),     d2(MOMZ, np),     d2(DRHOT, np),
                     d2(DPRES, np),    d2(DENS_HYD, np), d2(THERM_HYD, np), d2(PRES_HYD, np), d2(RTOT, np),
                     d2(CPTOT, np),    d2(DPHYDDX, np),  d2(DPHYDDY, np),  d2(DENS_TP, np),  d2(MOMX_TP, np),
                     d2(MOMY_TP, np),  d2(MOMZ_TP, np),  d2(RHOT_TP, np),  d2(RHOH_P, np),   d2(GSQRT, np),
                     d2(G13, np),      d2(G23, np),      d2(E11, np),      d2(E22, np),      d2(E33, np),
                     d2(GSQRTH, nh2),  d2(CORIOLIS, nh2),
                     in[DEL_FLUX].DeviceView<3>(nfp, 5, ne), ne2d, grav};
    // outputs in the order of the Fortran arguments: DENS, MOMX, MOMY, MOMZ, RHOT
    const HeveOut hout{out_c[0].DeviceView<2>(np, ne), out_c[1].DeviceView<2>(np, ne),
                       out_c[2].DeviceView<2>(np, ne), out_c[3].DeviceView<2>(np, ne),
                       out_c[4].DeviceView<2>(np, ne)};
    Arr work_arr(np * 3 * 5 * ne);
    const auto work = work_arr.DeviceView<4>(np, 3, 5, ne);

    const auto run = [&](const char* name, auto&& launch) {
        for (auto& a : out_c) std::fill(Hm(a), Hm(a) + np * ne, 0.0), a.UpdateDevice();
        const double t = TimeIt(opt, launch);
        double d = 0.0;
        for (int v = 0; v < 5; ++v) {
            out_c[v].UpdateHost();
            d = std::max(d, RelDiff(out_c[v], out_f[v]));
        }
        Report(p, ne, name, t, bytes, d, t_f);
    };
    run("C++ FusedDiv", [&] { HeveTend<false>(op, ne, hin, hout, work); });
    if (!kDevice) run("C++ per node", [&] { HeveTend<true>(op, ne, hin, hout, work); });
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
    FElib::common::ScaleSetup("bench_heve_tend");

#ifdef _OPENACC
    std::printf("# build: OpenACC (device)\n");
#elif defined(_OPENMP)
    std::printf("# build: host, OpenMP (%d threads)\n", omp_get_max_threads());
#else
    std::printf("# build: host, serial\n");
#endif
    std::printf("# HEVE volume terms; %.0f MiB, %d calls x %d trials (median), tolerance %.0e\n", opt.mib, opt.iters,
                opt.trials, kTol);
    std::printf("# p       Ne  implementation                 time[ms]      GB/s  speedup   rel.diff\n");

    for (const int p : opt.orders) {
        int ok = 0;
        felib_heve_f_init(p, &ok);
        if (!ok) {
            std::printf("felib_heve_f_init failed (the Fortran side must be built with RP = double)\n");
            return 1;
        }
        {
            const el::HexahedralElement elem(p, p, false);
            const el::ElementOperationTensorProd3D eop(elem);
            Bench(opt, p, eop.DeviceOp());
        }
        felib_heve_f_final();
    }

    if (g_failures > 0) std::printf("%d comparisons FAILED\n", g_failures);
    FElib::common::ScaleFinalize();
    return g_failures > 0 ? 1 : 0;
}
