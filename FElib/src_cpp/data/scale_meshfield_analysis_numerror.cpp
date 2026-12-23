#include "scale_meshfield_analysis_numerror.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "utility/parallel_for.hpp"

namespace FElib {
namespace data {

namespace {

//! Fortran A25: right-justified in 25 columns, or the first 25 characters.
std::string FormatA25(const std::string& s)
{
    return s.size() >= 25 ? s.substr(0, 25) : std::string(25 - s.size(), ' ') + s;
}

constexpr int kNumErrSums = 5;   // l1, l2, linf, mean_num, mean_exact
constexpr int kNumCovSums = 3;   // num_num, num_exact, exact_exact

}  // namespace

// ---------------------------------------------------------------------------
// MeshFieldAnalysisNumerrorBase
// ---------------------------------------------------------------------------

std::string MeshFieldAnalysisNumerrorBase::FormatES18_8(Real v)
{
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.8E", v);
    std::string s(buf);
    // C writes at least 2 digits of the exponent, as Fortran; Fortran drops the 'E' for 3 digits.
    const std::size_t e = s.find('E');
    if (e != std::string::npos && s.size() - e - 2 > 2) s.erase(e, 1);
    return s.size() >= 18 ? s : std::string(18 - s.size(), ' ') + s;
}

MeshFieldAnalysisNumerrorBase::MeshFieldAnalysisNumerrorBase(MPI_Comm comm, int porder_error_check, int intrp_np,
                                                             const std::string& log_basename, int log_step_interval,
                                                             int nstep)
    : comm_(comm),
      porder_error_check_(porder_error_check),
      intrp_np_(intrp_np),
      log_step_interval_(log_step_interval),
      log_rstep_(log_step_interval),
      nstep_(nstep)
{
    if (porder_error_check < 1) {
        throw std::invalid_argument("MeshFieldAnalysisNumerror: PolyOrderErrorCheck must be >= 1");
    }
    if (log_step_interval < 1) {
        throw std::invalid_argument("MeshFieldAnalysisNumerror: log_step_interval must be >= 1");
    }
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    ismaster_ = (rank == 0);
    if (ismaster_) {
        const std::string fname = log_basename + ".peall";
        log_.open(fname);
        if (!log_) throw std::runtime_error("MeshFieldAnalysisNumerror: cannot open " + fname);
    }
}

MeshFieldAnalysisNumerrorBase::~MeshFieldAnalysisNumerrorBase() = default;

int MeshFieldAnalysisNumerrorBase::Regist(const std::string& varname, const std::string& /*unit*/)
{
    if (evaluated_) throw std::logic_error("MeshFieldAnalysisNumerror::Regist: called after Evaluate");
    if (ismaster_) {
        for (const char* h : {"L1_error   (", "L2_error   (", "Linf_error (", "Ediss      (", "Edisp      ("}) {
            log_ << FormatA25(h + varname + ")");
        }
    }
    return var_num_++;
}

bool MeshFieldAnalysisNumerrorBase::DoStep(int tstep)
{
    if (tstep == 1 || nstep_ < tstep) return true;
    if (--log_rstep_ == 0) {
        log_rstep_ = log_step_interval_;
        return true;
    }
    return false;
}

void MeshFieldAnalysisNumerrorBase::EvaluateBase(
    int tstep, Real tsec, Real dom_vol, const std::function<ErrorSums(Real)>& error,
    const std::function<Covariances(Real, const std::vector<Real>&, const std::vector<Real>&)>& covariance)
{
    if (var_num_ == 0) return;
    evaluated_ = true;
    if (output_error_first_) {
        if (ismaster_) log_ << '\n';  // ends the header
        output_error_first_ = false;
    }
    if (!DoStep(tstep)) return;

    const std::size_t nv = static_cast<std::size_t>(var_num_);
    const ErrorSums lc = error(tsec);
    // l1, l2, mean_num, mean_exact are summed; linf is the maximum.
    std::vector<Real> sum_lc(nv * 4), sum(nv * 4), linf(nv);
    for (std::size_t v = 0; v < nv; ++v) {
        sum_lc[v] = lc.l1[v];
        sum_lc[v + nv] = lc.l2[v];
        sum_lc[v + 2 * nv] = lc.mean_num[v];
        sum_lc[v + 3 * nv] = lc.mean_exact[v];
    }
    MPI_Allreduce(sum_lc.data(), sum.data(), static_cast<int>(nv * 4), MPI_DOUBLE, MPI_SUM, comm_);
    MPI_Allreduce(lc.linf.data(), linf.data(), static_cast<int>(nv), MPI_DOUBLE, MPI_MAX, comm_);

    std::vector<Real> mean_num(nv), mean_exact(nv);
    for (std::size_t v = 0; v < nv; ++v) {
        mean_num[v] = sum[v + 2 * nv] / dom_vol;
        mean_exact[v] = sum[v + 3 * nv] / dom_vol;
    }
    const Covariances clc = covariance(tsec, mean_num, mean_exact);
    std::vector<Real> cov_lc(nv * 3), cov(nv * 3);
    for (std::size_t v = 0; v < nv; ++v) {
        cov_lc[v] = clc.num_num[v];
        cov_lc[v + nv] = clc.num_exact[v];
        cov_lc[v + 2 * nv] = clc.exact_exact[v];
    }
    MPI_Allreduce(cov_lc.data(), cov.data(), static_cast<int>(nv * 3), MPI_DOUBLE, MPI_SUM, comm_);

    if (!ismaster_) return;
    log_ << "tsec=" << FormatES18_8(tsec);
    for (std::size_t v = 0; v < nv; ++v) {
        const Real c_nn = cov[v], c_ne = cov[v + nv], c_ee = cov[v + 2 * nv];
        const Real dm = mean_num[v] - mean_exact[v];
        const Real ds = std::sqrt(c_nn / dom_vol) - std::sqrt(c_ee / dom_vol);
        const Real ediss = ds * ds + dm * dm;
        const Real edisp = 2.0 * (std::sqrt(c_nn * c_ee) - c_ne) / dom_vol;
        log_ << ' ' << FormatES18_8(sum[v] / dom_vol) << ' ' << FormatES18_8(std::sqrt(sum[v + nv] / dom_vol)) << ' '
             << FormatES18_8(linf[v]) << ' ' << FormatES18_8(ediss) << ' ' << FormatES18_8(edisp);
    }
    log_ << '\n';
    log_.flush();
}

// ---------------------------------------------------------------------------
// MeshFieldAnalysisNumerror<NDim>
// ---------------------------------------------------------------------------

namespace {

//! The coordinates of the Gauss-Legendre points of an element, (IntrpNp, NDim).
std::vector<Real> IntrpPoints(const element::LineElement::IntrpResult& r) { return r.points; }
std::vector<Real> IntrpPoints(const element::QuadrilateralElement::IntrpResult& r)
{
    std::vector<Real> e(r.x);
    e.insert(e.end(), r.y.begin(), r.y.end());
    return e;
}
std::vector<Real> IntrpPoints(const element::HexahedralElement::IntrpResult& r)
{
    std::vector<Real> e(r.x);
    e.insert(e.end(), r.y.begin(), r.y.end());
    e.insert(e.end(), r.z.begin(), r.z.end());
    return e;
}

}  // namespace

//! Buffers of one local mesh: the data of the callback and the partial sums per element.
template <int NDim>
struct MeshFieldAnalysisNumerror<NDim>::LocalBuffers {
    utility::DualArray<Real> q, qexact, qexact_intrp;
    utility::DualArray<Real> err;  //< (Ne, kNumErrSums, VarNum)
    utility::DualArray<Real> cov;  //< (Ne, kNumCovSums, VarNum)
};

template <int NDim>
MeshFieldAnalysisNumerror<NDim>::MeshFieldAnalysisNumerror(MPI_Comm comm, const Mesh& mesh, const Elem& refElem,
                                                           int porder_error_check, const std::string& log_basename,
                                                           int log_step_interval, int nstep, SetData set_data)
    : MeshFieldAnalysisNumerrorBase(comm, porder_error_check,
                                    static_cast<int>(std::pow(porder_error_check, NDim) + 0.5), log_basename,
                                    log_step_interval, nstep),
      mesh_(&mesh),
      refElem_(&refElem),
      set_data_(std::move(set_data))
{
    const auto r = refElem.GenIntGaussLegendreIntrpMat(porder_error_check);
    const std::vector<Real> epos = IntrpPoints(r);
    intrp_mat_ = utility::DualArray<Real>(r.matrix.size());
    intw_intrp_ = utility::DualArray<Real>(r.weights.size());
    epos_intrp_ = utility::DualArray<Real>(epos.size());
    std::copy(r.matrix.begin(), r.matrix.end(), intrp_mat_.HostData());
    std::copy(r.weights.begin(), r.weights.end(), intw_intrp_.HostData());
    std::copy(epos.begin(), epos.end(), epos_intrp_.HostData());
    intrp_mat_.UpdateDevice();
    intw_intrp_.UpdateDevice();
    epos_intrp_.UpdateDevice();
}

template <int NDim>
MeshFieldAnalysisNumerror<NDim>::~MeshFieldAnalysisNumerror() = default;

template <int NDim>
void MeshFieldAnalysisNumerror<NDim>::PrepareBuffers()
{
    if (!buf_.empty()) return;
    const std::size_t np = static_cast<std::size_t>(refElem_->Np());
    const std::size_t ni = static_cast<std::size_t>(intrp_np_), nv = static_cast<std::size_t>(var_num_);
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const std::size_t ne = mesh_->LocalMesh(n).Ne();
        auto b = std::make_unique<LocalBuffers>();
        b->q = utility::DualArray<Real>(np * ne * nv);
        b->qexact = utility::DualArray<Real>(np * ne * nv);
        b->qexact_intrp = utility::DualArray<Real>(ni * ne * nv);
        b->err = utility::DualArray<Real>(ne * kNumErrSums * nv);
        b->cov = utility::DualArray<Real>(ne * kNumCovSums * nv);
        buf_.push_back(std::move(b));
    }
}

template <int NDim>
void MeshFieldAnalysisNumerror<NDim>::FillData(Real tsec)
{
    const std::size_t np = static_cast<std::size_t>(refElem_->Np());
    const std::size_t ni = static_cast<std::size_t>(intrp_np_), nv = static_cast<std::size_t>(var_num_);
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lc = mesh_->LocalMesh(n);
        const std::size_t ne = lc.Ne();
        LocalBuffers& b = *buf_[static_cast<std::size_t>(n)];
        const NumerrorData d{b.q.template DeviceView<3>(np, ne, nv), b.qexact.template DeviceView<3>(np, ne, nv),
                             b.qexact_intrp.template DeviceView<3>(ni, ne, nv),
                             epos_intrp_.DeviceView<2>(ni, static_cast<std::size_t>(NDim))};
        set_data_(n, lc, tsec, d);
    }
}

template <int NDim>
void MeshFieldAnalysisNumerror<NDim>::Evaluate(int tstep, Real tsec)
{
    PrepareBuffers();
    const std::size_t np = static_cast<std::size_t>(refElem_->Np());
    const std::size_t ni = static_cast<std::size_t>(intrp_np_), nv = static_cast<std::size_t>(var_num_);

    // The data are filled once, at the first call of error (only at the steps of the analysis).
    const auto error = [&](Real t) {
        FillData(t);
        ErrorSums s{std::vector<Real>(nv, 0.0), std::vector<Real>(nv, 0.0), std::vector<Real>(nv, 0.0),
                    std::vector<Real>(nv, 0.0), std::vector<Real>(nv, 0.0)};
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            const auto m = mesh_->LocalMesh(n).DeviceData();
            const std::size_t ne = m.Ne;
            LocalBuffers& b = *buf_[static_cast<std::size_t>(n)];
            const utility::View<const Real, 3, utility::DeviceSpace> q = b.q.template DeviceView<3>(np, ne, nv);
            const utility::View<const Real, 3, utility::DeviceSpace> qe = b.qexact.template DeviceView<3>(np, ne, nv);
            const utility::View<const Real, 3, utility::DeviceSpace> qei = b.qexact_intrp.template DeviceView<3>(ni, ne, nv);
            const utility::View<const Real, 2, utility::DeviceSpace> M = intrp_mat_.DeviceView<2>(ni, np);
            const utility::View<const Real, 1, utility::DeviceSpace> w = intw_intrp_.DeviceView<1>(ni);
            const auto err = b.err.template DeviceView<3>(ne, std::size_t(kNumErrSums), nv);
            utility::ParallelFor(ne, [=](std::size_t ke) {
                for (std::size_t v = 0; v < nv; ++v) {
                    Real l1 = 0.0, l2 = 0.0, linf = 0.0, mn = 0.0, me = 0.0;
                    for (std::size_t i = 0; i < ni; ++i) {
                        Real qi = 0.0, jw = 0.0;
                        for (std::size_t p = 0; p < np; ++p) {
                            qi += M(i, p) * q(p, ke, v);
                            jw += M(i, p) * (m.J(p, ke) * m.Gsqrt(p, ke));
                        }
                        jw *= w(i);
                        const Real dq = qi - qei(i, ke, v);
                        l1 += jw * std::fabs(dq);
                        l2 += jw * (dq * dq);
                        mn += jw * qi;
                        me += jw * qei(i, ke, v);
                    }
                    for (std::size_t p = 0; p < np; ++p) linf = std::fmax(linf, std::fabs(q(p, ke, v) - qe(p, ke, v)));
                    err(ke, 0, v) = l1;
                    err(ke, 1, v) = l2;
                    err(ke, 2, v) = linf;
                    err(ke, 3, v) = mn;
                    err(ke, 4, v) = me;
                }
            });
            utility::Fence();
            b.err.UpdateHost();
            const auto eh = b.err.template HostView<3>(ne, std::size_t(kNumErrSums), nv);
            for (std::size_t v = 0; v < nv; ++v) {
                for (std::size_t ke = 0; ke < ne; ++ke) {
                    s.l1[v] += eh(ke, 0, v);
                    s.l2[v] += eh(ke, 1, v);
                    s.linf[v] = std::max(s.linf[v], eh(ke, 2, v));
                    s.mean_num[v] += eh(ke, 3, v);
                    s.mean_exact[v] += eh(ke, 4, v);
                }
            }
        }
        return s;
    };

    const auto covariance = [&](Real, const std::vector<Real>& mean_num, const std::vector<Real>& mean_exact) {
        Covariances c{std::vector<Real>(nv, 0.0), std::vector<Real>(nv, 0.0), std::vector<Real>(nv, 0.0)};
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            const auto m = mesh_->LocalMesh(n).DeviceData();
            const std::size_t ne = m.Ne;
            LocalBuffers& b = *buf_[static_cast<std::size_t>(n)];
            const utility::View<const Real, 3, utility::DeviceSpace> q = b.q.template DeviceView<3>(np, ne, nv);
            const utility::View<const Real, 3, utility::DeviceSpace> qei = b.qexact_intrp.template DeviceView<3>(ni, ne, nv);
            const utility::View<const Real, 2, utility::DeviceSpace> M = intrp_mat_.DeviceView<2>(ni, np);
            const utility::View<const Real, 1, utility::DeviceSpace> w = intw_intrp_.DeviceView<1>(ni);
            const auto cov = b.cov.template DeviceView<3>(ne, std::size_t(kNumCovSums), nv);
            // At most a few variables: the means are passed in a fixed-size array.
            constexpr std::size_t kMaxVars = 16;
            if (nv > kMaxVars) throw std::logic_error("MeshFieldAnalysisNumerror: too many variables");
            struct Means {
                Real num[kMaxVars], exact[kMaxVars];
            } mean{};
            for (std::size_t v = 0; v < nv; ++v) {
                mean.num[v] = mean_num[v];
                mean.exact[v] = mean_exact[v];
            }
            utility::ParallelFor(ne, [=](std::size_t ke) {
                for (std::size_t v = 0; v < nv; ++v) {
                    Real c_nn = 0.0, c_ne = 0.0, c_ee = 0.0;
                    for (std::size_t i = 0; i < ni; ++i) {
                        Real qi = 0.0, jw = 0.0;
                        for (std::size_t p = 0; p < np; ++p) {
                            qi += M(i, p) * q(p, ke, v);
                            jw += M(i, p) * (m.J(p, ke) * m.Gsqrt(p, ke));
                        }
                        jw *= w(i);
                        const Real dq = qi - mean.num[v];
                        const Real dqe = qei(i, ke, v) - mean.exact[v];
                        c_nn += jw * dq * dq;
                        c_ne += jw * dq * dqe;
                        c_ee += jw * dqe * dqe;
                    }
                    cov(ke, 0, v) = c_nn;
                    cov(ke, 1, v) = c_ne;
                    cov(ke, 2, v) = c_ee;
                }
            });
            utility::Fence();
            b.cov.UpdateHost();
            const auto ch = b.cov.template HostView<3>(ne, std::size_t(kNumCovSums), nv);
            for (std::size_t v = 0; v < nv; ++v) {
                for (std::size_t ke = 0; ke < ne; ++ke) {
                    c.num_num[v] += ch(ke, 0, v);
                    c.num_exact[v] += ch(ke, 1, v);
                    c.exact_exact[v] += ch(ke, 2, v);
                }
            }
        }
        return c;
    };

    EvaluateBase(tstep, tsec, mesh_->DomVol(), error, covariance);
}

template class MeshFieldAnalysisNumerror<1>;
template class MeshFieldAnalysisNumerror<2>;
template class MeshFieldAnalysisNumerror<3>;

}  // namespace data
}  // namespace FElib
