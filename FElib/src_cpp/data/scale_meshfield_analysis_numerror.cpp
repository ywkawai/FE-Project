#include "scale_meshfield_analysis_numerror.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "utility/parallel_for.hpp"

namespace FElib {
namespace data {

using std::size_t;
using utility::DeviceView;

namespace {

//! Fortran A25: right-justified in 25 columns, or the first 25 characters.
std::string FormatA25(const std::string& s)
{
    return s.size() >= 25 ? s.substr(0, 25) : std::string(25 - s.size(), ' ') + s;
}

constexpr int kNumErrSums = 5;  // l1, l2, linf, numsol, exactsol
constexpr int kNumCovSums = 3;  // numsol_numsol, numsol_exactsol, exactsol_exactsol
constexpr int kMaxVars = 16;    // for the means in the kernel of the covariances

//! The means of the variables. Trivially copyable: captured by value.
struct Means {
    Real numsol[kMaxVars], exactsol[kMaxVars];
};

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

std::vector<Real> MeshFieldAnalysisNumerrorBase::AllReduce(const std::vector<Real>& lc, MPI_Op op) const
{
    std::vector<Real> v(lc.size());
    MPI_Allreduce(lc.data(), v.data(), static_cast<int>(lc.size()), MPI_DOUBLE, op, comm_);
    return v;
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

    //- The sums of the errors and of the solutions
    const int nv = var_num_;
    const ErrorSums lc = error(tsec);
    const std::vector<Real> num_error_l1 = AllReduce(lc.l1, MPI_SUM), num_error_l2 = AllReduce(lc.l2, MPI_SUM);
    const std::vector<Real> num_error_linf = AllReduce(lc.linf, MPI_MAX);
    std::vector<Real> numsol_mean = AllReduce(lc.numsol, MPI_SUM), exactsol_mean = AllReduce(lc.exactsol, MPI_SUM);
    for (int iv = 0; iv < nv; ++iv) {
        numsol_mean[iv] /= dom_vol;
        exactsol_mean[iv] /= dom_vol;
    }

    //- The covariances, which need the means of the whole domain
    const Covariances cov_lc = covariance(tsec, numsol_mean, exactsol_mean);
    const std::vector<Real> cov_numsol_numsol = AllReduce(cov_lc.numsol_numsol, MPI_SUM);
    const std::vector<Real> cov_numsol_exactsol = AllReduce(cov_lc.numsol_exactsol, MPI_SUM);
    const std::vector<Real> cov_exactsol_exactsol = AllReduce(cov_lc.exactsol_exactsol, MPI_SUM);

    if (!ismaster_) return;
    log_ << "tsec=" << FormatES18_8(tsec);
    for (int iv = 0; iv < nv; ++iv) {
        const Real cov_nn = cov_numsol_numsol[iv], cov_ne = cov_numsol_exactsol[iv], cov_ee = cov_exactsol_exactsol[iv];
        const Real dmean = numsol_mean[iv] - exactsol_mean[iv];
        const Real dstd = std::sqrt(cov_nn / dom_vol) - std::sqrt(cov_ee / dom_vol);
        const Real Ediss = dstd * dstd + dmean * dmean;
        const Real Edisp = 2.0 * (std::sqrt(cov_nn * cov_ee) - cov_ne) / dom_vol;
        for (const Real v : {num_error_l1[iv] / dom_vol, std::sqrt(num_error_l2[iv] / dom_vol), num_error_linf[iv],
                             Ediss, Edisp}) {
            log_ << ' ' << FormatES18_8(v);
        }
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
    utility::DualArray<Real> err;  //!< (Ne, kNumErrSums, VarNum)
    utility::DualArray<Real> cov;  //!< (Ne, kNumCovSums, VarNum)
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
    const size_t Np = refElem_->Np(), nv = var_num_;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t Ne = mesh_->LocalMesh(n).Ne();
        auto b = std::make_unique<LocalBuffers>();
        b->q = utility::DualArray<Real>(Np * Ne * nv);
        b->qexact = utility::DualArray<Real>(Np * Ne * nv);
        b->qexact_intrp = utility::DualArray<Real>(intrp_np_ * Ne * nv);
        b->err = utility::DualArray<Real>(Ne * kNumErrSums * nv);
        b->cov = utility::DualArray<Real>(Ne * kNumCovSums * nv);
        buf_.push_back(std::move(b));
    }
}

template <int NDim>
NumerrorData MeshFieldAnalysisNumerror<NDim>::Data(int n) const
{
    const int Np = refElem_->Np(), Ne = mesh_->LocalMesh(n).Ne();
    const LocalBuffers& b = *buf_[n];
    return {b.q.template DeviceView<3>(Np, Ne, var_num_), b.qexact.template DeviceView<3>(Np, Ne, var_num_),
            b.qexact_intrp.template DeviceView<3>(intrp_np_, Ne, var_num_),
            epos_intrp_.DeviceView<2>(intrp_np_, NDim)};
}

template <int NDim>
void MeshFieldAnalysisNumerror<NDim>::EvaluateErrorLocal(int n, ErrorSums& sums)
{
    const auto lcmesh = mesh_->LocalMesh(n).DeviceData();
    const NumerrorData d = Data(n);
    const DeviceView<const Real, 3> q = d.q, qexact = d.qexact, qexact_intrp = d.qexact_intrp;
    const size_t Np = refElem_->Np(), Ne = lcmesh.Ne, nv = var_num_, intrp_np = intrp_np_;
    const DeviceView<const Real, 2> IntrpMat = intrp_mat_.DeviceView<2>(intrp_np, Np);
    const DeviceView<const Real, 1> intw_intrp = intw_intrp_.DeviceView<1>(intrp_np);
    const auto err = buf_[n]->err.template DeviceView<3>(Ne, kNumErrSums, nv);
    utility::ParallelFor(Ne, [=](size_t ke) {
        for (size_t iv = 0; iv < nv; ++iv) {
            Real l1 = 0.0, l2 = 0.0, linf = 0.0, numsol = 0.0, exactsol = 0.0;
            for (size_t i = 0; i < intrp_np; ++i) {
                Real q_intrp = 0.0, JGsqrtxIntw = 0.0;
                for (size_t p = 0; p < Np; ++p) {
                    q_intrp += IntrpMat(i, p) * q(p, ke, iv);
                    JGsqrtxIntw += IntrpMat(i, p) * (lcmesh.J(p, ke) * lcmesh.Gsqrt(p, ke));
                }
                JGsqrtxIntw *= intw_intrp(i);
                const Real dq = q_intrp - qexact_intrp(i, ke, iv);
                l1 += JGsqrtxIntw * std::fabs(dq);
                l2 += JGsqrtxIntw * (dq * dq);
                numsol += JGsqrtxIntw * q_intrp;
                exactsol += JGsqrtxIntw * qexact_intrp(i, ke, iv);
            }
            for (size_t p = 0; p < Np; ++p) linf = std::fmax(linf, std::fabs(q(p, ke, iv) - qexact(p, ke, iv)));
            err(ke, 0, iv) = l1;
            err(ke, 1, iv) = l2;
            err(ke, 2, iv) = linf;
            err(ke, 3, iv) = numsol;
            err(ke, 4, iv) = exactsol;
        }
    });
    utility::Fence();

    buf_[n]->err.UpdateHost();
    const auto err_h = buf_[n]->err.template HostView<3>(Ne, kNumErrSums, nv);
    for (size_t iv = 0; iv < nv; ++iv) {
        for (size_t ke = 0; ke < Ne; ++ke) {
            sums.l1[iv] += err_h(ke, 0, iv);
            sums.l2[iv] += err_h(ke, 1, iv);
            sums.linf[iv] = std::max(sums.linf[iv], err_h(ke, 2, iv));
            sums.numsol[iv] += err_h(ke, 3, iv);
            sums.exactsol[iv] += err_h(ke, 4, iv);
        }
    }
}

template <int NDim>
void MeshFieldAnalysisNumerror<NDim>::EvaluateCovarianceLocal(int n, const std::vector<Real>& numsol_mean,
                                                              const std::vector<Real>& exactsol_mean,
                                                              Covariances& sums)
{
    const auto lcmesh = mesh_->LocalMesh(n).DeviceData();
    const NumerrorData d = Data(n);
    const DeviceView<const Real, 3> q = d.q, qexact_intrp = d.qexact_intrp;
    const size_t Np = refElem_->Np(), Ne = lcmesh.Ne, nv = var_num_, intrp_np = intrp_np_;
    const DeviceView<const Real, 2> IntrpMat = intrp_mat_.DeviceView<2>(intrp_np, Np);
    const DeviceView<const Real, 1> intw_intrp = intw_intrp_.DeviceView<1>(intrp_np);
    const auto cov = buf_[n]->cov.template DeviceView<3>(Ne, kNumCovSums, nv);
    Means mean{};
    std::copy(numsol_mean.begin(), numsol_mean.end(), mean.numsol);
    std::copy(exactsol_mean.begin(), exactsol_mean.end(), mean.exactsol);
    utility::ParallelFor(Ne, [=](size_t ke) {
        for (size_t iv = 0; iv < nv; ++iv) {
            Real cov_nn = 0.0, cov_ne = 0.0, cov_ee = 0.0;
            for (size_t i = 0; i < intrp_np; ++i) {
                Real q_intrp = 0.0, JGsqrtxIntw = 0.0;
                for (size_t p = 0; p < Np; ++p) {
                    q_intrp += IntrpMat(i, p) * q(p, ke, iv);
                    JGsqrtxIntw += IntrpMat(i, p) * (lcmesh.J(p, ke) * lcmesh.Gsqrt(p, ke));
                }
                JGsqrtxIntw *= intw_intrp(i);
                const Real dq = q_intrp - mean.numsol[iv];
                const Real dq_exact = qexact_intrp(i, ke, iv) - mean.exactsol[iv];
                cov_nn += JGsqrtxIntw * dq * dq;
                cov_ne += JGsqrtxIntw * dq * dq_exact;
                cov_ee += JGsqrtxIntw * dq_exact * dq_exact;
            }
            cov(ke, 0, iv) = cov_nn;
            cov(ke, 1, iv) = cov_ne;
            cov(ke, 2, iv) = cov_ee;
        }
    });
    utility::Fence();

    buf_[n]->cov.UpdateHost();
    const auto cov_h = buf_[n]->cov.template HostView<3>(Ne, kNumCovSums, nv);
    for (size_t iv = 0; iv < nv; ++iv) {
        for (size_t ke = 0; ke < Ne; ++ke) {
            sums.numsol_numsol[iv] += cov_h(ke, 0, iv);
            sums.numsol_exactsol[iv] += cov_h(ke, 1, iv);
            sums.exactsol_exactsol[iv] += cov_h(ke, 2, iv);
        }
    }
}

template <int NDim>
void MeshFieldAnalysisNumerror<NDim>::Evaluate(int tstep, Real tsec)
{
    PrepareBuffers();
    const std::vector<Real> zero(var_num_, 0.0);

    // EvaluateBase calls these only at the steps of the analysis; the data are set in the first one.
    const auto error = [&](Real t) {
        ErrorSums sums{zero, zero, zero, zero, zero};
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            set_data_(n, mesh_->LocalMesh(n), t, Data(n));
            EvaluateErrorLocal(n, sums);
        }
        return sums;
    };
    const auto covariance = [&](Real, const std::vector<Real>& numsol_mean, const std::vector<Real>& exactsol_mean) {
        if (var_num_ > kMaxVars) throw std::logic_error("MeshFieldAnalysisNumerror: too many variables");
        Covariances sums{zero, zero, zero};
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            EvaluateCovarianceLocal(n, numsol_mean, exactsol_mean, sums);
        }
        return sums;
    };
    EvaluateBase(tstep, tsec, mesh_->DomVol(), error, covariance);
}

template class MeshFieldAnalysisNumerror<1>;
template class MeshFieldAnalysisNumerror<2>;
template class MeshFieldAnalysisNumerror<3>;

}  // namespace data
}  // namespace FElib
