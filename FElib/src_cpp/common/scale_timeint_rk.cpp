#include "scale_timeint_rk.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <tuple>

#include "scale_const.hpp"
#include "scale_timeint_rk_butcher_tab.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace common {

using timeint_rk_detail::kMaxCoef;
using timeint_rk_detail::StagePlan;
using timeint_rk_detail::StageShape;
using utility::DeviceSpace;
using utility::Queue;
using utility::View;

namespace {

template <typename T, std::size_t N>
View<T, static_cast<int>(N), DeviceSpace> MakeDeviceView(T* p, const std::array<std::size_t, N>& n)
{
    return std::apply([&](auto... e) { return View<T, static_cast<int>(N), DeviceSpace>(p, e...); }, n);
}

template <std::size_t N>
std::array<std::size_t, N + 1> Append(const std::array<std::size_t, N>& a, std::size_t x)
{
    std::array<std::size_t, N + 1> r{};
    for (std::size_t d = 0; d < N; ++d) r[d] = a[d];
    r[N] = x;
    return r;
}

// Runs f(i0[, i1[, i2]]) over every point of box (first index fastest) on queue q.
template <int Rank, typename F>
void LaunchBox(const BoxRange<Rank>& box, Queue q, F f)
{
    using utility::ParallelFor;
    std::size_t n[Rank];
    for (int d = 0; d < Rank; ++d) {
        if (box.hi[d] <= box.lo[d]) return;
        n[d] = box.hi[d] - box.lo[d];
    }
    const std::size_t l0 = box.lo[0];
    if constexpr (Rank == 1) {
        ParallelFor(n[0], [=](std::size_t i) { f(i + l0); }, q);
    } else if constexpr (Rank == 2) {
        const std::size_t l1 = box.lo[1];
        ParallelFor(n[0], n[1], [=](std::size_t i, std::size_t j) { f(i + l0, j + l1); }, q);
    } else {
        const std::size_t l1 = box.lo[1], l2 = box.lo[2];
        ParallelFor(
            n[0], n[1], n[2], [=](std::size_t i, std::size_t j, std::size_t k) { f(i + l0, j + l1, k + l2); }, q);
    }
}

// Runs f(m, i0[, i1[, i2]]) for m in [0, nvar) over every point of box on queue q.
// Device: one kernel, every thread updates all the variables at its point (the
// launches bound the time of small meshes). Host: one parallel region, in which
// the variables are updated one after another, each loop vectorized over i0 (with
// all the variables at a point, the loops streamed 4-5 arrays per variable at
// once and were slower; one parallel region per variable was slower for small meshes).
template <int Rank, typename F>
void LaunchBoxVars(const BoxRange<Rank>& box, int nvar, Queue q, F f)
{
#ifdef _OPENACC
    LaunchBox(box, q, [=](auto... i) {
        for (int m = 0; m < nvar; ++m) f(m, i...);
    });
#else
    (void)q;
    std::size_t n[Rank], l[Rank];
    for (int d = 0; d < Rank; ++d) {
        if (box.hi[d] <= box.lo[d]) return;
        n[d] = box.hi[d] - box.lo[d];
        l[d] = box.lo[d];
    }
    FELIB_OMP(omp parallel)
    {
        const F fl = f;  // per-thread copy (see utility/parallel_for.hpp)
        for (int m = 0; m < nvar; ++m) {
            // nowait: the variables are independent
            if constexpr (Rank == 1) {
                FELIB_OMP_SIMD(omp for simd nowait)
                for (std::size_t i = 0; i < n[0]; ++i) fl(m, i + l[0]);
            } else if constexpr (Rank == 2) {
                FELIB_OMP(omp for nowait)
                for (std::size_t j = 0; j < n[1]; ++j) {
                    FELIB_OMP_SIMD(omp simd)
                    for (std::size_t i = 0; i < n[0]; ++i) fl(m, i + l[0], j + l[1]);
                }
            } else {
                FELIB_OMP(omp for collapse(2) nowait)
                for (std::size_t k = 0; k < n[2]; ++k) {
                    for (std::size_t j = 0; j < n[1]; ++j) {
                        FELIB_OMP_SIMD(omp simd)
                        for (std::size_t i = 0; i < n[0]; ++i) fl(m, i + l[0], j + l[1], k + l[2]);
                    }
                }
            }
        }
    }
#endif
}

}  // namespace

// ---------------------------------------------------------------------------
// Constructor / accessors
// ---------------------------------------------------------------------------

template <int Rank>
TimeIntRK<Rank>::TimeIntRK(std::string_view rk_scheme_name, Real dt, int var_num,
                          const std::array<std::size_t, Rank>& size_each_var, Queue queue)
{
    if (var_num <= 0) throw std::invalid_argument("TimeIntRK: var_num must be positive");

    dt_ = dt;
    var_num_ = var_num;
    extents_ = size_each_var;
    queue_ = queue;

    const auto info = timeint_rk_butcher_tab::GetInfo(rk_scheme_name);
    nstage_ = info.nstage;
    tend_buf_size_ = info.tend_buf_size;
    low_storage_flag_ = info.low_storage_flag;
    imex_flag_ = info.imex_flag;
    if (2 + 2 * nstage_ > kMaxCoef) throw std::invalid_argument("TimeIntRK: too many stages");

    const auto table = timeint_rk_butcher_tab::Get(rk_scheme_name);
    coef_a_ex_ = table.coef_a_ex;
    coef_b_ex_ = table.coef_b_ex;
    coef_c_ex_ = table.coef_c_ex;
    coef_sig_ex_ = table.coef_sig_ex;
    coef_gam_ex_ = table.coef_gam_ex;
    coef_a_im_ = table.coef_a_im;
    coef_b_im_ = table.coef_b_im;
    coef_c_im_ = table.coef_c_im;
    tend_buf_indmap_ = table.tend_buf_indmap;

    std::size_t field_size = 1;
    for (auto e : extents_) field_size *= e;
    const std::size_t nv = static_cast<std::size_t>(var_num_);
    const std::size_t tbs = static_cast<std::size_t>(tend_buf_size_);
    var0_ = utility::DualArray<Real>(field_size * nv);
    var_tmp_ = utility::DualArray<Real>(field_size * nv);
    tend_ex_ = utility::DualArray<Real>(field_size * tbs * nv);
    tend_im_ = imex_flag_ ? utility::DualArray<Real>(field_size * tbs * nv) : utility::DualArray<Real>();
    var0_stored_.assign(nv, false);

    BuildStagePlan();
}

template <int Rank>
typename TimeIntRK<Rank>::FieldView TimeIntRK<Rank>::Var0(int varID) const
{
    return MakeDeviceView(var0_.DeviceData(), Append(extents_, var_num_)).SliceLast(varID);
}

template <int Rank>
typename TimeIntRK<Rank>::FieldView TimeIntRK<Rank>::VarTmp(int varID) const
{
    return MakeDeviceView(var_tmp_.DeviceData(), Append(extents_, var_num_)).SliceLast(varID);
}

template <int Rank>
View<double, Rank + 1, DeviceSpace> TimeIntRK<Rank>::TendEx(int varID) const
{
    return MakeDeviceView(tend_ex_.DeviceData(), Append(Append(extents_, tend_buf_size_), var_num_))
        .SliceLast(varID);
}

template <int Rank>
View<double, Rank + 1, DeviceSpace> TimeIntRK<Rank>::TendIm(int varID) const
{
    return MakeDeviceView(tend_im_.DeviceData(), Append(Append(extents_, tend_buf_size_), var_num_))
        .SliceLast(varID);
}

template <int Rank>
typename TimeIntRK<Rank>::FieldView TimeIntRK<Rank>::TendBufEx(int varID, int slot) const
{
    if (varID < 0 || varID >= var_num_) throw std::out_of_range("TimeIntRK::TendBufEx: varID out of range");
    if (slot < 0 || slot >= tend_buf_size_) throw std::out_of_range("TimeIntRK::TendBufEx: slot out of range");
    return TendEx(varID).SliceLast(slot);
}

template <int Rank>
typename TimeIntRK<Rank>::FieldView TimeIntRK<Rank>::TendBufIm(int varID, int slot) const
{
    if (!imex_flag_) throw std::logic_error("TimeIntRK::TendBufIm: not an IMEX scheme");
    if (varID < 0 || varID >= var_num_) throw std::out_of_range("TimeIntRK::TendBufIm: varID out of range");
    if (slot < 0 || slot >= tend_buf_size_) throw std::out_of_range("TimeIntRK::TendBufIm: slot out of range");
    return TendIm(varID).SliceLast(slot);
}

template <int Rank>
void TimeIntRK<Rank>::CheckArgs(const char* where, FieldView q, int varID, const Box& box) const
{
    if (varID < 0 || varID >= var_num_) throw std::out_of_range(std::string(where) + ": varID out of range");
    for (int d = 0; d < Rank; ++d) {
        if (q.extent(d) != extents_[d]) throw std::invalid_argument(std::string(where) + ": field shape mismatch");
        if (box.hi[d] > extents_[d]) throw std::out_of_range(std::string(where) + ": box out of the field");
    }
}

// ---------------------------------------------------------------------------
// Plan of the stage update (cf. rk_build_stage_plan in the Fortran source).
// All indices are 0-based: stage s = 0..nstage-1.
// ---------------------------------------------------------------------------

template <int Rank>
void TimeIntRK<Rank>::BuildStagePlan()
{
    const int S = nstage_;
    const auto a_ex = CoefNxN(coef_a_ex_);
    const auto a_im = CoefNxN(coef_a_im_);
    const auto sig = CoefN1xN(coef_sig_ex_);
    const auto gam = CoefN1xN(coef_gam_ex_);

    plan_.assign(S, StagePlan{});
    for (int s = 0; s < S; ++s) {
        StagePlan& p = plan_[s];
        if (low_storage_flag_) {
            const Real sig_ss = sig(s + 1, s);
            const Real sig_Ns = sig(S, s);
            const Real one_minus_sig_ss = 1.0 - sig_ss;
            const Real gam_ss = dt_ * gam(s + 1, s);
            const Real gam_Ns = dt_ * gam(S, s);
            // As in Fortran (EPS => CONST_EPS): skip the update of varTmp
            // when both coefficients are negligible.
            const Real eps = Const().EPS;
            const bool do_tmp = std::abs(sig_Ns) > eps || std::abs(gam_Ns) > eps;
            p.c[0] = one_minus_sig_ss;
            p.c[1] = sig_ss;
            p.c[2] = gam_ss;
            p.c[3] = sig_Ns;
            p.c[4] = gam_Ns;
            p.kt[0] = 0;
            if (s == S - 1) {
                p.shape = StageShape::kLsLast;
            } else if (s == 0) {
                p.shape = do_tmp ? StageShape::kLsFirstTmp : StageShape::kLsFirst;
            } else if (do_tmp) {
                p.shape = StageShape::kLsTmp;
            } else if (one_minus_sig_ss == 0.0) {
                p.shape = StageShape::kLsStep;
            } else {
                p.shape = StageShape::kLsPlain;
            }
        } else if (imex_flag_) {
            p.c[0] = dt_ * coef_b_ex_[s];
            p.c[1] = dt_ * coef_b_im_[s];
            p.kt[0] = tend_buf_indmap_[s];
            if (s < S - 1) {
                for (int m = 0; m <= s; ++m) {
                    p.c[2 * m + 2] = dt_ * a_im(s + 1, m);
                    p.c[2 * m + 3] = dt_ * a_ex(s + 1, m);
                    p.kt[1 + m] = m;
                }
            }
            if (s == S - 1) {
                p.shape = StageShape::kImexLast;
            } else if (s == 0) {
                p.shape = StageShape::kImexFirst;
            } else if (s == 1) {
                p.shape = StageShape::kImexN2;
            } else if (s == 2) {
                p.shape = StageShape::kImexN3;
            } else {
                p.shape = StageShape::kImexNg;
            }
            p.nt = s + 1;
        } else {
            p.c[0] = dt_ * coef_b_ex_[s];
            p.kt[0] = tend_buf_indmap_[s];
            if (s == S - 1) {
                p.shape = (S == 1) ? StageShape::kErkOne : StageShape::kErkLast;
            } else if (s == 0) {
                p.shape = StageShape::kErkFirst;
                p.c[1] = dt_ * a_ex(1, 0);
                p.kt[1] = 0;
            } else if (tend_buf_size_ == 1) {
                p.shape = StageShape::kErkTbs1;
                p.c[1] = dt_ * a_ex(s + 1, s);
                p.kt[1] = 0;
            } else {
                for (int m = 0; m <= s; ++m) {
                    p.c[1 + m] = dt_ * a_ex(s + 1, m);
                    p.kt[1 + m] = m;
                }
                p.shape = (s == 1) ? StageShape::kErkN2 : (s == 2) ? StageShape::kErkN3 : StageShape::kErkNg;
                p.nt = s + 1;
            }
        }
    }

    // Weighted variables (AdvanceTracerVar; not for IMEX schemes): the forms
    // correspond to those above and use the same c[] and kt[].
    wplan_.assign(S, StagePlan{});
    if (imex_flag_) return;
    for (int s = 0; s < S; ++s) {
        StagePlan& w = wplan_[s];
        w = plan_[s];
        if (low_storage_flag_) {
            w.cw[0] = coef_c_ex_[s];
            if (s < S - 1) w.cw[1] = coef_c_ex_[s + 1];
            switch (plan_[s].shape) {
            case StageShape::kLsLast: w.shape = StageShape::kWLsLast; break;
            case StageShape::kLsFirst: w.shape = StageShape::kWLsFirst; break;
            case StageShape::kLsFirstTmp: w.shape = StageShape::kWLsFirstTmp; break;
            case StageShape::kLsTmp: w.shape = StageShape::kWLsTmp; break;
            default: w.shape = StageShape::kWLsPlain; break;  // LS_STEP, LS_PLAIN
            }
        } else {
            switch (plan_[s].shape) {
            case StageShape::kErkOne: w.shape = StageShape::kWErkOne; break;
            case StageShape::kErkLast: w.shape = StageShape::kWErkLast; break;
            case StageShape::kErkFirst:
                w.shape = StageShape::kWErkFirst;
                w.cw[1] = (tend_buf_size_ == 1) ? a_ex(s + 1, s) : coef_c_ex_[s + 1];
                break;
            case StageShape::kErkTbs1:
                w.shape = StageShape::kWErkTbs1;
                w.cw[1] = a_ex(s + 1, s);
                break;
            default:  // ERK_N2, ERK_N3, ERK_NG
                w.shape = StageShape::kWErkNg;
                w.cw[1] = coef_c_ex_[s + 1];
                w.nt = s + 1;
                break;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Kernels of the stage update (one kernel per form)
// ---------------------------------------------------------------------------

namespace {

//! Maximum number of variables updated by one kernel in AdvanceVarlist.
constexpr int kMaxFusedVars = 8;

//! Views of one variable at a stage update: the variable and its buffers.
template <typename FV, typename TV>
struct StageVars {
    FV q, v0, vt;  //!< variable, var0, var_tmp
    TV te, ti;     //!< tendency buffers (explicit, implicit)
};

//! Several variables updated by one kernel. Trivially copyable: captured by value.
template <typename SV>
struct StageVarList {
    SV v[kMaxFusedVars];
    int n = 0;
};

//! The stage update of plan: launch(body) runs body(s, i...) at every point i of
//! the box, for the variables s it was made for (one kernel per call).
template <typename Launch>
void RunStageForms(const StagePlan& plan, Launch launch)
{
    const StagePlan p = plan;

    switch (p.shape) {
    // -- Low-storage schemes
    case StageShape::kLsStep:
        launch([=](const auto& s, auto... i) { s.q(i...) = s.q(i...) + p.c[2] * s.te(i..., p.kt[0]); });
        break;
    case StageShape::kLsPlain:
        launch([=](const auto& s, auto... i) {
            s.q(i...) = p.c[0] * s.v0(i...) + p.c[1] * s.q(i...) + p.c[2] * s.te(i..., p.kt[0]);
        });
        break;
    case StageShape::kLsTmp:
        launch([=](const auto& s, auto... i) {
            const double q_ = s.q(i...);
            const double t = s.te(i..., p.kt[0]);
            s.vt(i...) = s.vt(i...) + p.c[3] * q_ + p.c[4] * t;
            s.q(i...) = p.c[0] * s.v0(i...) + p.c[1] * q_ + p.c[2] * t;
        });
        break;
    case StageShape::kLsFirst:
        launch([=](const auto& s, auto... i) {
            const double q_ = s.q(i...);
            s.v0(i...) = q_;
            s.vt(i...) = 0.0;
            s.q(i...) = p.c[0] * q_ + p.c[1] * q_ + p.c[2] * s.te(i..., p.kt[0]);
        });
        break;
    case StageShape::kLsFirstTmp:
        launch([=](const auto& s, auto... i) {
            const double q_ = s.q(i...);
            const double t = s.te(i..., p.kt[0]);
            s.v0(i...) = q_;
            s.vt(i...) = p.c[3] * q_ + p.c[4] * t;
            s.q(i...) = p.c[0] * q_ + p.c[1] * q_ + p.c[2] * t;
        });
        break;
    case StageShape::kLsLast:
        launch([=](const auto& s, auto... i) {
            s.q(i...) = s.vt(i...) + p.c[1] * s.q(i...) + p.c[2] * s.te(i..., p.kt[0]);
        });
        break;
    // -- StoreVar0 / StoreImplicit
    case StageShape::kSave:
        launch([=](const auto& s, auto... i) { s.v0(i...) = s.q(i...); });
        break;
    case StageShape::kImpl:
        launch([=](const auto& s, auto... i) { s.q(i...) = s.q(i...) + p.c[0] * s.ti(i..., p.kt[0]); });
        break;
    case StageShape::kSaveImpl:
        launch([=](const auto& s, auto... i) {
            const double q_ = s.q(i...);
            s.v0(i...) = q_;
            s.q(i...) = q_ + p.c[0] * s.ti(i..., p.kt[0]);
        });
        break;
    // -- Explicit RK schemes
    case StageShape::kErkOne:
        launch([=](const auto& s, auto... i) {
            const double q_ = s.q(i...);
            s.v0(i...) = q_;
            s.q(i...) = q_ + p.c[0] * s.te(i..., p.kt[0]);
        });
        break;
    case StageShape::kErkLast:
        launch([=](const auto& s, auto... i) { s.q(i...) = s.vt(i...) + p.c[0] * s.te(i..., p.kt[0]); });
        break;
    case StageShape::kErkFirst:
        launch([=](const auto& s, auto... i) {
            const double q_ = s.q(i...);
            s.v0(i...) = q_;
            s.vt(i...) = q_ + p.c[0] * s.te(i..., p.kt[0]);
            s.q(i...) = q_ + p.c[1] * s.te(i..., p.kt[1]);
        });
        break;
    case StageShape::kErkTbs1:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + p.c[0] * s.te(i..., p.kt[0]);
            s.q(i...) = s.v0(i...) + p.c[1] * s.te(i..., p.kt[1]);
        });
        break;
    case StageShape::kErkN2:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + p.c[0] * s.te(i..., p.kt[0]);
            const double acc = s.v0(i...) + p.c[1] * s.te(i..., p.kt[1]);
            s.q(i...) = acc + p.c[2] * s.te(i..., p.kt[2]);
        });
        break;
    case StageShape::kErkN3:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + p.c[0] * s.te(i..., p.kt[0]);
            double acc = s.v0(i...) + p.c[1] * s.te(i..., p.kt[1]);
            acc = acc + p.c[2] * s.te(i..., p.kt[2]);
            s.q(i...) = acc + p.c[3] * s.te(i..., p.kt[3]);
        });
        break;
    case StageShape::kErkNg:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + p.c[0] * s.te(i..., p.kt[0]);
            double acc = s.v0(i...);
            for (int m = 1; m <= p.nt; ++m) acc = acc + p.c[m] * s.te(i..., p.kt[m]);
            s.q(i...) = acc;
        });
        break;
    // -- IMEX schemes
    case StageShape::kImexLast:
        launch([=](const auto& s, auto... i) {
            s.q(i...) = s.vt(i...) + p.c[0] * s.te(i..., p.kt[0]) + p.c[1] * s.ti(i..., p.kt[0]);
        });
        break;
    case StageShape::kImexFirst:
        launch([=](const auto& s, auto... i) {
            const double v0_ = s.v0(i...);
            s.vt(i...) = v0_ + (p.c[1] * s.ti(i..., p.kt[0]) + p.c[0] * s.te(i..., p.kt[0]));
            s.q(i...) = v0_ + (p.c[2] * s.ti(i..., p.kt[1]) + p.c[3] * s.te(i..., p.kt[1]));
        });
        break;
    case StageShape::kImexN2:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + (p.c[1] * s.ti(i..., p.kt[0]) + p.c[0] * s.te(i..., p.kt[0]));
            const double acc = s.v0(i...) + (p.c[2] * s.ti(i..., p.kt[1]) + p.c[3] * s.te(i..., p.kt[1]));
            s.q(i...) = acc + (p.c[4] * s.ti(i..., p.kt[2]) + p.c[5] * s.te(i..., p.kt[2]));
        });
        break;
    case StageShape::kImexN3:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + (p.c[1] * s.ti(i..., p.kt[0]) + p.c[0] * s.te(i..., p.kt[0]));
            double acc = s.v0(i...) + (p.c[2] * s.ti(i..., p.kt[1]) + p.c[3] * s.te(i..., p.kt[1]));
            acc = acc + (p.c[4] * s.ti(i..., p.kt[2]) + p.c[5] * s.te(i..., p.kt[2]));
            s.q(i...) = acc + (p.c[6] * s.ti(i..., p.kt[3]) + p.c[7] * s.te(i..., p.kt[3]));
        });
        break;
    case StageShape::kImexNg:
        launch([=](const auto& s, auto... i) {
            s.vt(i...) = s.vt(i...) + (p.c[1] * s.ti(i..., p.kt[0]) + p.c[0] * s.te(i..., p.kt[0]));
            double acc = s.v0(i...);
            for (int m = 1; m <= p.nt; ++m) {
                acc = acc + (p.c[2 * m] * s.ti(i..., p.kt[m]) + p.c[2 * m + 1] * s.te(i..., p.kt[m]));
            }
            s.q(i...) = acc;
        });
        break;
    default:
        throw std::logic_error("TimeIntRK: unexpected form of the stage update");
    }
}


}  // namespace

template <int Rank>
void TimeIntRK<Rank>::RunStage(const StagePlan& plan, FieldView q, int varID, const Box& box)
{
    const auto te = TendEx(varID);
    const auto ti = imex_flag_ ? TendIm(varID) : te;  // not referenced for non-IMEX schemes
    const StageVars<FieldView, decltype(te)> sv{q, Var0(varID), VarTmp(varID), te, ti};
    const Queue qu = queue_;
    RunStageForms(plan, [&](auto body) { LaunchBox(box, qu, [=](auto... i) { body(sv, i...); }); });
}

template <int Rank>
void TimeIntRK<Rank>::RunStageList(const StagePlan& plan, const FieldView* qs, const int* varIDs, int n,
                                   const Box& box)
{
    using TV = decltype(TendEx(0));
    StageVarList<StageVars<FieldView, TV>> l;
    l.n = n;
    for (int m = 0; m < n; ++m) {
        const TV te = TendEx(varIDs[m]);
        l.v[m] = {qs[m], Var0(varIDs[m]), VarTmp(varIDs[m]), te, imex_flag_ ? TendIm(varIDs[m]) : te};
    }
    const Queue qu = queue_;
    RunStageForms(plan, [&](auto body) {
        LaunchBoxVars(box, l.n, qu, [=](int m, auto... i) { body(l.v[m], i...); });
    });
}

template <int Rank>
void TimeIntRK<Rank>::RunStageWeighted(const StagePlan& plan, FieldView q, int varID, const Box& box,
                                      ConstFieldView dw, ConstFieldView dw0, ConstFieldView wb)
{
    const StagePlan p = plan;
    const FieldView v0 = Var0(varID);
    const FieldView vt = VarTmp(varID);
    const auto te = TendEx(varID);
    const Queue qu = queue_;

    // ds: weight at the start of the stage, dn: weight at its end
    switch (p.shape) {
    case StageShape::kWLsPlain:
        LaunchBox(box, qu, [=](auto... i) {
            const double ds = wb(i...) + dw0(i...) + p.cw[0] * (dw(i...) - dw0(i...));
            const double dn = wb(i...) + dw0(i...) + p.cw[1] * (dw(i...) - dw0(i...));
            q(i...) = (p.c[0] * v0(i...) + p.c[1] * q(i...) * ds + p.c[2] * te(i..., p.kt[0])) / dn;
        });
        break;
    case StageShape::kWLsTmp:
        LaunchBox(box, qu, [=](auto... i) {
            const double ds = wb(i...) + dw0(i...) + p.cw[0] * (dw(i...) - dw0(i...));
            const double dn = wb(i...) + dw0(i...) + p.cw[1] * (dw(i...) - dw0(i...));
            const double q_ = q(i...);
            const double t = te(i..., p.kt[0]);
            vt(i...) = vt(i...) + p.c[3] * q_ * ds + p.c[4] * t;
            q(i...) = (p.c[0] * v0(i...) + p.c[1] * q_ * ds + p.c[2] * t) / dn;
        });
        break;
    case StageShape::kWLsFirst:
        LaunchBox(box, qu, [=](auto... i) {
            const double q_ = q(i...);
            const double acc = q_ * (wb(i...) + dw0(i...));
            v0(i...) = acc;
            vt(i...) = 0.0;
            const double ds = wb(i...) + dw0(i...) + p.cw[0] * (dw(i...) - dw0(i...));
            const double dn = wb(i...) + dw0(i...) + p.cw[1] * (dw(i...) - dw0(i...));
            q(i...) = (p.c[0] * acc + p.c[1] * q_ * ds + p.c[2] * te(i..., p.kt[0])) / dn;
        });
        break;
    case StageShape::kWLsFirstTmp:
        LaunchBox(box, qu, [=](auto... i) {
            const double q_ = q(i...);
            const double acc = q_ * (wb(i...) + dw0(i...));
            const double t = te(i..., p.kt[0]);
            const double ds = wb(i...) + dw0(i...) + p.cw[0] * (dw(i...) - dw0(i...));
            const double dn = wb(i...) + dw0(i...) + p.cw[1] * (dw(i...) - dw0(i...));
            v0(i...) = acc;
            vt(i...) = p.c[3] * q_ * ds + p.c[4] * t;
            q(i...) = (p.c[0] * acc + p.c[1] * q_ * ds + p.c[2] * t) / dn;
        });
        break;
    case StageShape::kWLsLast:
        LaunchBox(box, qu, [=](auto... i) {
            const double ds = wb(i...) + dw0(i...) + p.cw[0] * (dw(i...) - dw0(i...));
            q(i...) = (vt(i...) + p.c[1] * q(i...) * ds + p.c[2] * te(i..., p.kt[0])) / (wb(i...) + dw(i...));
        });
        break;
    case StageShape::kWErkOne:
        LaunchBox(box, qu, [=](auto... i) {
            const double acc = q(i...) * (wb(i...) + dw0(i...));
            vt(i...) = acc;
            q(i...) = (acc + p.c[0] * te(i..., p.kt[0])) / (wb(i...) + dw(i...));
        });
        break;
    case StageShape::kWErkLast:
        LaunchBox(box, qu, [=](auto... i) {
            q(i...) = (vt(i...) + p.c[0] * te(i..., p.kt[0])) / (wb(i...) + dw(i...));
        });
        break;
    case StageShape::kWErkFirst:
        LaunchBox(box, qu, [=](auto... i) {
            const double acc = q(i...) * (wb(i...) + dw0(i...));
            v0(i...) = acc;
            vt(i...) = acc + p.c[0] * te(i..., p.kt[0]);
            const double dn = (wb(i...) + dw0(i...)) + p.cw[1] * (dw(i...) - dw0(i...));
            q(i...) = (acc + p.c[1] * te(i..., p.kt[1])) / dn;
        });
        break;
    case StageShape::kWErkTbs1:
        LaunchBox(box, qu, [=](auto... i) {
            vt(i...) = vt(i...) + p.c[0] * te(i..., p.kt[0]);
            const double dn = (wb(i...) + dw0(i...)) + p.cw[1] * (dw(i...) - dw0(i...));
            q(i...) = (v0(i...) + p.c[1] * te(i..., p.kt[1])) / dn;
        });
        break;
    case StageShape::kWErkNg:
        LaunchBox(box, qu, [=](auto... i) {
            vt(i...) = vt(i...) + p.c[0] * te(i..., p.kt[0]);
            double acc = v0(i...);
            for (int m = 1; m <= p.nt; ++m) acc = acc + p.c[m] * te(i..., p.kt[m]);
            const double dn = wb(i...) + dw0(i...) + p.cw[1] * (dw(i...) - dw0(i...));
            q(i...) = acc / dn;
        });
        break;
    default:
        throw std::logic_error("TimeIntRK: unexpected form of the stage update (weighted)");
    }
}

// ---------------------------------------------------------------------------
// Public operations
// ---------------------------------------------------------------------------

template <int Rank>
void TimeIntRK<Rank>::Advance(int nowstage, FieldView q, int varID, const Box& box)
{
    CheckArgs("TimeIntRK::Advance", q, varID, box);
    RunStage(plan_.at(nowstage), q, varID, box);
}

template <int Rank>
void TimeIntRK<Rank>::AdvanceVarlist(int nowstage, const std::vector<FieldView>& vars,
                                    const std::vector<int>& varIDs, const Box& box)
{
    if (vars.size() != varIDs.size()) {
        throw std::invalid_argument("TimeIntRK::AdvanceVarlist: vars and varIDs differ in size");
    }
    for (std::size_t i = 0; i < vars.size(); ++i) CheckArgs("TimeIntRK::AdvanceVarlist", vars[i], varIDs[i], box);
    // Up to kMaxFusedVars variables in one launch (LaunchBoxVars).
    const StagePlan& plan = plan_.at(nowstage);
    for (std::size_t i0 = 0; i0 < vars.size(); i0 += kMaxFusedVars) {
        const int n = static_cast<int>(std::min<std::size_t>(kMaxFusedVars, vars.size() - i0));
        RunStageList(plan, vars.data() + i0, varIDs.data() + i0, n, box);
    }
}

template <int Rank>
void TimeIntRK<Rank>::AdvanceTracerVar(int nowstage, FieldView q, int varID, const Box& box, ConstFieldView dw,
                                      ConstFieldView dw0, ConstFieldView w_base)
{
    if (imex_flag_) throw std::logic_error("TimeIntRK::AdvanceTracerVar: IMEX schemes are not supported");
    CheckArgs("TimeIntRK::AdvanceTracerVar", q, varID, box);
    for (int d = 0; d < Rank; ++d) {
        if (dw.extent(d) != extents_[d] || dw0.extent(d) != extents_[d] || w_base.extent(d) != extents_[d]) {
            throw std::invalid_argument("TimeIntRK::AdvanceTracerVar: weight shape mismatch");
        }
    }
    RunStageWeighted(wplan_.at(nowstage), q, varID, box, dw, dw0, w_base);
}

template <int Rank>
void TimeIntRK<Rank>::StoreVar0(FieldView q, int varID, const Box& box)
{
    CheckArgs("TimeIntRK::StoreVar0", q, varID, box);
    StagePlan p;
    p.shape = StageShape::kSave;
    RunStage(p, q, varID, box);
    var0_stored_[varID] = true;
}

template <int Rank>
void TimeIntRK<Rank>::StoreImplicit(int nowstage, FieldView q, int varID, const Box& box)
{
    if (!imex_flag_) return;
    CheckArgs("TimeIntRK::StoreImplicit", q, varID, box);

    StagePlan p;
    p.c[0] = dt_ * CoefNxN(coef_a_im_)(nowstage, nowstage);
    p.kt[0] = tend_buf_indmap_.at(nowstage);

    bool save_var0 = false;
    if (nowstage == 0) {
        save_var0 = !var0_stored_[varID];
        var0_stored_[varID] = false;
    }
    const bool impl = (p.c[0] != 0.0);
    if (save_var0 && impl) {
        p.shape = StageShape::kSaveImpl;
    } else if (save_var0) {
        p.shape = StageShape::kSave;
    } else if (impl) {
        p.shape = StageShape::kImpl;
    } else {
        return;
    }
    RunStage(p, q, varID, box);
}

// ---------------------------------------------------------------------------
// Explicit instantiation for 1D/2D/3D fields
// ---------------------------------------------------------------------------

template class TimeIntRK<1>;
template class TimeIntRK<2>;
template class TimeIntRK<3>;

}  // namespace common
}  // namespace FElib
