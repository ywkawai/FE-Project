#include "scale_atm_dyn_dgm_nonhydro3d_numdiff.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "common/scale_prof.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

namespace {

using common::ProfScope;
using utility::DeviceView;

constexpr const char* kWho = "AtmDynNumdiff";

[[noreturn]] void Invalid(const std::string& msg) { throw std::invalid_argument(std::string(kWho) + ": " + msg); }

Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }

//! View of the shape ext on the first elements of a work array, which is as large as the largest use of it.
template <typename... Ext>
DeviceView<Real, sizeof...(Ext)> Head(const utility::DualArray<Real>& a, Ext... ext)
{
    if ((static_cast<std::size_t>(ext) * ...) > a.size()) throw std::logic_error("AtmDynNumdiff: work array too small");
    return DeviceView<Real, sizeof...(Ext)>(a.DeviceView().data(), static_cast<std::size_t>(ext)...);
}

//! 0 where flag, 1 elsewhere.
utility::DualArray<Real> InnerFactor(const std::vector<bool>& flag)
{
    utility::DualArray<Real> a(flag.size());
    for (std::size_t i = 0; i < flag.size(); ++i) a.HostView()(i) = flag[i] ? 0.0 : 1.0;
    a.UpdateDevice();
    return a;
}

}  // namespace

AtmDynNumdiff::AtmDynNumdiff(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh, ElemOpRef op,
                             const AtmDynBnd& bnd, const NumdiffParams& params, const std::vector<TracerSpec>& tracers)
    : proc_(proc),
      mesh_(&mesh),
      op_(op),
      bnd_(&bnd),
      params_(params),
      tracer_num_(tracers.size()),
      calc_v_(params.coef_v != 0.0)
{
    using namespace nonhydro3d;
    if (!(params_.dt > 0.0)) Invalid("dt must be positive");
    if (params_.laplacian_num < 1) Invalid("ND_LAPLACIAN_NUM must be >= 1");
    if (params_.nsubstep < 1) Invalid("ND_NSUBSTEP must be >= 1");
    if (params_.therm_type != "DRHOT" && params_.therm_type != "PT") {
        Invalid("ND_THERM_TYPE must be DRHOT or PT, not " + params_.therm_type);
    }
    if (proc_.comm == MPI_COMM_NULL || proc_.nprocs != mesh.PrcNum() || proc_.myrank != mesh.PrcMyrank()) {
        Invalid("the process context does not match the mesh (nprocs, myrank)");
    }
    const std::size_t np = static_cast<std::size_t>(mesh.RefElem3D().Np());
    const std::size_t nfptot = static_cast<std::size_t>(mesh.RefElem3D().NfpTot());
    std::visit(
        [&](const auto* o) {
            if (o == nullptr) Invalid("the element operation is null");
            const auto d = o->DeviceOp();
            if (d.Np() != np || d.NfpTot() != nfptot) Invalid("the element operation does not match the element");
        },
        op_);

    // The diffused quantities in the order of the update (Fortran setup_targets). Their tendencies are
    // independent of each other except for DDENS, which is updated last.
    if (params_.therm_type == "PT") {
        targets_.push_back({Target::kPT, kPrgVarTHERM, kPrgVarTHERM, false, true, true});
    } else {
        targets_.push_back({Target::kProg, kPrgVarTHERM, kPrgVarTHERM, true, false, true});
    }
    for (const int v : {kPrgVarMOMZ, kPrgVarMOMX, kPrgVarMOMY}) {
        targets_.push_back({Target::kProg, v, v, true, false, true});
    }
    if (params_.diffuse_qtrc) {
        for (std::size_t iq = 0; iq < tracers.size(); ++iq) {
            // kPrgVarTHERM: the boundary conditions of a scalar with zero normal gradient
            if (tracers[iq].advc) {
                targets_.push_back({Target::kQtrc, static_cast<int>(iq), kPrgVarTHERM, false, true, true});
            }
        }
    }
    if (params_.diffuse_dens) {
        targets_.push_back({Target::kProg, kPrgVarDDENS, kPrgVarDDENS, false, false, false});
    }

    batch_ = targets_.size();
    if (params_.batch_size > 0) batch_ = std::min(batch_, static_cast<std::size_t>(params_.batch_size));
    std::size_t nscalar = 0;
    for (std::size_t is = 0; is < targets_.size(); is += batch_) {
        std::size_t ns = 0;
        for (std::size_t i = is; i < std::min(is + batch_, targets_.size()); ++i) {
            if (targets_[i].kind != Target::kProg) ++ns;
        }
        nscalar = std::max(nscalar, ns);
    }

    // Work fields: (gx, gy(, gz)) and (h(, v)) of each quantity of a batch
    const bool hyper = params_.laplacian_num > 1;
    const std::size_t nflx = calc_v_ ? 3 : 2, nlap = hyper ? (calc_v_ ? 2 : 1) : 0;
    const auto add = [&](std::vector<MeshField3D>& f, std::size_t num, const std::string& name) {
        f.reserve(num);
        for (std::size_t i = 0; i < num; ++i) f.emplace_back(name + std::to_string(i), "", mesh);
    };
    add(flux_, nflx * batch_, "NUMDIFF_FLX_");
    add(lap_, nlap * batch_, "NUMDIFF_LAP_");
    add(scalar_, nscalar, "NUMDIFF_WORK_");
    if (!calc_v_) zero_ = std::make_unique<MeshField3D>("NUMDIFF_ZERO", "", mesh);  // zero-filled
    for (std::size_t j = 0; j < batch_; ++j) {
        MeshField3D* const f = &flux_[nflx * j];
        MeshField3D* const l = hyper ? &lap_[nlap * j] : nullptr;
        work_.push_back({f, f + 1, calc_v_ ? f + 2 : zero_.get(), l, calc_v_ ? (hyper ? l + 1 : nullptr) : zero_.get()});
    }

    std::size_t ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        inner_even_.push_back(InnerFactor(bnd.InquireBoundFlag(n)));
        inner_odd_.push_back(InnerFactor(bnd.InquireNumdiffOddFlag(n)));
        ne_max = std::max(ne_max, static_cast<std::size_t>(mesh.LocalMesh(n).Ne()));
    }
    face_ = utility::DualArray<Real>(nfptot * 3 * ne_max);
    // FusedGrad (Np, 2, Ne) and FusedDiv (Np, 3, NVar <= 2, Ne) use the work array on the device only.
    if (utility::kHasDevice) node_ = utility::DualArray<Real>(np * 3 * (hyper ? 2 : 1) * ne_max);

    // Halo exchange (collective; the same order on every process).
    const auto make_comm = [&](std::size_t nscal, int nhvec) {
        return std::make_unique<data::MeshFieldCommCubeDom3D>(proc_.comm, static_cast<int>(nscal), nhvec, 0, mesh);
    };
    comm_prg_ = make_comm(3, 1);
    comm_flux_ = make_comm(flux_.size(), 0);
    if (!lap_.empty()) comm_lap_ = make_comm(lap_.size(), 0);
    if (!scalar_.empty()) comm_scalar_ = make_comm(scalar_.size(), 0);
}

AtmDynNumdiff::~AtmDynNumdiff() = default;

void AtmDynNumdiff::CheckOnMesh(const MeshField3D* f) const
{
    if (f == nullptr || &f->Mesh() != mesh_) {
        throw std::invalid_argument(std::string(kWho) + "::Apply: field " + (f ? f->VarName() : "(null)") +
                                    " is not on the mesh");
    }
}

void AtmDynNumdiff::Exchange(data::MeshFieldCommCubeDom3D& comm, const std::vector<MeshField3D*>& f)
{
    ProfScope prof("ND_comm", 3);
    comm.Put(std::vector<const data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<data::MeshFieldBase*>(f.begin(), f.end()), 0);
}

element::DivMetric AtmDynNumdiff::Metric(int n) const
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const std::size_t np = m.Escale.extent(0), ne = m.Ne;
    using CV2 = DeviceView<const Real, 2>;
    return {CV2(&m.Escale(0, 0, 0, 0), np, ne), CV2(&m.Escale(0, 0, 1, 1), np, ne), CV2(&m.Escale(0, 0, 2, 2), np, ne),
            CV2(m.Gsqrt.data(), np, ne)};
}

void AtmDynNumdiff::Apply(PrgVars& prg, AuxVars& aux, const std::vector<MeshField3D*>& qtrc)
{
    for (const MeshField3D* f : {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &prg.THERM, &aux.DENS_hyd,
                                 &aux.THERM_hyd}) {
        CheckOnMesh(f);
    }
    if (params_.diffuse_qtrc) {
        if (qtrc.size() != tracer_num_) {
            throw std::invalid_argument(std::string(kWho) + "::Apply: the number of the fields is not that of the tracers");
        }
        for (const auto* f : qtrc) CheckOnMesh(f);
    }
    std::visit(
        [&](const auto* o) {
            for (int isub = 0; isub < params_.nsubstep; ++isub) {
                Exchange(*comm_prg_, {&prg.DDENS, &prg.THERM, &prg.MOMZ, &prg.MOMX, &prg.MOMY});
                for (std::size_t is = 0; is < targets_.size(); is += batch_) {
                    ApplyBatch(*o, is, std::min(is + batch_, targets_.size()), prg, aux, qtrc);
                }
            }
        },
        op_);
    utility::Fence();
}

template <typename ElemOp>
void AtmDynNumdiff::ApplyBatch(const ElemOp& op, std::size_t is, std::size_t ie, PrgVars& prg, AuxVars& aux,
                               const std::vector<MeshField3D*>& qtrc)
{
    using namespace nonhydro3d;
    const int nlocal = mesh_->LocalMeshNum();
    const std::size_t num = ie - is;
    const auto prg_field = [&](int id) -> MeshField3D* {
        switch (id) {
            case kPrgVarDDENS: return &prg.DDENS;
            case kPrgVarMOMX: return &prg.MOMX;
            case kPrgVarMOMY: return &prg.MOMY;
            case kPrgVarMOMZ: return &prg.MOMZ;
            default: return &prg.THERM;
        }
    };

    // The diffused quantities q and the variables to be updated
    std::vector<MeshField3D*> q, upd, scalars;
    for (std::size_t j = 0; j < num; ++j) {
        const Target& t = targets_[is + j];
        upd.push_back(t.kind == Target::kQtrc ? qtrc[static_cast<std::size_t>(t.id)] : prg_field(t.id));
        if (t.kind == Target::kProg) {
            q.push_back(upd.back());
            continue;
        }
        ProfScope prof("ND_prep_update", 3);
        MeshField3D& s = scalar_[scalars.size()];
        scalars.push_back(&s);
        q.push_back(&s);
        for (int n = 0; n < nlocal; ++n) {
            const std::size_t len = static_cast<std::size_t>(mesh_->RefElem3D().Np()) *
                                    static_cast<std::size_t>(mesh_->LocalMesh(n).Ne());
            Real* const out = Val(s, n);
            const Real* const var = Val(*upd.back(), n);
            if (t.kind == Target::kPT) {
                const Real *const rhot_hyd = Val(aux.THERM_hyd, n), *const dens_hyd = Val(aux.DENS_hyd, n);
                const Real* const ddens = Val(prg.DDENS, n);
                utility::ParallelFor(len, [=](std::size_t i) {
                    out[i] = (rhot_hyd[i] + var[i]) / (dens_hyd[i] + ddens[i]) - rhot_hyd[i] / dens_hyd[i];
                });
            } else {
                utility::ParallelFor(len, [=](std::size_t i) { out[i] = var[i]; });
            }
        }
    }
    if (!scalars.empty()) Exchange(*comm_scalar_, scalars);

    std::vector<MeshField3D*> flux, lap;
    for (std::size_t j = 0; j < num; ++j) {
        const Work& w = work_[j];
        flux.insert(flux.end(), {w.gx, w.gy});
        if (calc_v_) flux.push_back(w.gz);
        if (w.lap_h != nullptr) lap.push_back(w.lap_h);
        if (w.lap_h != nullptr && calc_v_) lap.push_back(w.lap_v);
    }

    // grad q
    for (std::size_t j = 0; j < num; ++j) {
        const Target& t = targets_[is + j];
        for (int n = 0; n < nlocal; ++n) {
            {
                ProfScope prof("ND_bc", 3);
                bnd_->ApplyBCNumdiffEven(n, q[j]->Local(n), t.bc_id);
                if (t.wall_copy) bnd_->CopyToWallHalo(n, q[j]->Local(n));
            }
            CalGrad(op, n, work_[j], *q[j], *q[j], prg.DDENS, aux.DENS_hyd, t.divide_dens);
        }
    }
    Exchange(*comm_flux_, flux);

    const auto apply_bc_odd = [&](const Work& w, const Target& t, int n) {
        ProfScope prof("ND_bc", 3);
        bnd_->ApplyBCNumdiffOdd(n, w.gx->Local(n), w.gy->Local(n), w.gz->Local(n), t.bc_id);
    };
    for (int itr = 1; itr < params_.laplacian_num; ++itr) {
        for (std::size_t j = 0; j < num; ++j) {
            for (int n = 0; n < nlocal; ++n) {
                apply_bc_odd(work_[j], targets_[is + j], n);
                CalLaplacian(op, n, work_[j]);
            }
        }
        Exchange(*comm_lap_, lap);
        for (std::size_t j = 0; j < num; ++j) {
            const Target& t = targets_[is + j];
            Work& w = work_[j];
            for (int n = 0; n < nlocal; ++n) {
                {
                    ProfScope prof("ND_bc", 3);
                    bnd_->ApplyBCNumdiffEven(n, w.lap_h->Local(n), t.bc_id);
                    if (calc_v_) bnd_->ApplyBCNumdiffEven(n, w.lap_v->Local(n), t.bc_id);
                    if (t.wall_copy) {
                        bnd_->CopyToWallHalo(n, w.lap_h->Local(n));
                        bnd_->CopyToWallHalo(n, w.lap_v->Local(n));
                    }
                }
                CalGrad(op, n, w, *w.lap_h, *w.lap_v, prg.DDENS, aux.DENS_hyd, false);
            }
        }
        Exchange(*comm_flux_, flux);
    }

    // The tendencies and the update (DDENS last)
    for (std::size_t j = 0; j < num; ++j) {
        const Target& t = targets_[is + j];
        for (int n = 0; n < nlocal; ++n) {
            apply_bc_odd(work_[j], t, n);
            UpdateVar(op, n, work_[j], t, *upd[j], prg.DDENS, aux.DENS_hyd);
        }
    }
}

template <typename ElemOp>
void AtmDynNumdiff::CalGrad(const ElemOp& op, int n, Work& w, const MeshField3D& varh, const MeshField3D& varv,
                            const MeshField3D& DDENS, const MeshField3D& DENS_hyd, bool divide_dens)
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const vh = Val(varh, n), *const vv = Val(varv, n);
    const Real *const ddens = Val(DDENS, n), *const dens_hyd = Val(DENS_hyd, n);
    // The divisor c1 * DENS + c0: DENS if divide_dens, otherwise 1.
    const Real c1 = divide_dens ? 1.0 : 0.0, c0 = divide_dens ? 0.0 : 1.0;
    const auto del = Head(face_, nfptot, 3, ne);
    {
        // Fortran cal_del_gradDiffVar, multiplied by Fscale
        ProfScope prof("ND_grad_face", 3);
        const auto inner = inner_even_[static_cast<std::size_t>(n)].DeviceView<2>(nfptot, ne);
        utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke)), iP = static_cast<std::size_t>(m.VMapP(fp, ke));
            const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
            const Real wM = 1.0 / (c1 * (ddens[iM] + dens_hyd[iM]) + c0), wP = 1.0 / (c1 * (ddens[iP] + dens_hyd[iP]) + c0);
            const Real b = inner(fp, ke), hf = 0.5 * m.Fscale(fp, ke);
            const Real dh = hf * (vh[iP] * wP - vh[iM] * wM), dv = hf * (vv[iP] * wP - vv[iM] * wM);
            del(fp, 0, ke) = (1.0 - b * std::copysign(1.0, nx)) * dh * nx;
            del(fp, 1, ke) = (1.0 - b * std::copysign(1.0, ny)) * dh * ny;
            del(fp, 2, ke) = (1.0 - b * std::copysign(1.0, nz)) * dv * nz;
        });
    }
    ProfScope prof("ND_grad_mat", 3);
    Real *const gx = Val(*w.gx, n), *const gy = Val(*w.gy, n), *const gz = Val(*w.gz, n);
    const auto val = [=](const auto&, const element::NodeIndex& nd, Real(&q)[2]) {
        const std::size_t i = nd.n + np * nd.ke;
        const Real r = c1 * (ddens[i] + dens_hyd[i]) + c0;
        q[0] = vh[i] / r;
        q[1] = vv[i] / r;
    };
    const auto out = [=](const auto&, const element::NodeIndex& nd, const Real(&g)[3]) {
        const std::size_t i = nd.n + np * nd.ke;
        gx[i] = g[0];
        gy[i] = g[1];
        gz[i] = g[2];
    };
    const auto work = utility::kHasDevice ? Head(node_, np, 2, ne) : DeviceView<Real, 3>();
    element::FusedGrad(o, ne, val, del, Metric(n), out, work, calc_v_);
}

template <typename ElemOp>
void AtmDynNumdiff::CalLaplacian(const ElemOp& op, int n, Work& w)
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const gx = Val(*w.gx, n), *const gy = Val(*w.gy, n), *const gz = Val(*w.gz, n);
    const auto del = Head(face_, nfptot, 2, ne);
    {
        // Fortran cal_del_flux_lap, multiplied by Fscale
        ProfScope prof("ND_lap_face", 3);
        const auto inner = inner_odd_[static_cast<std::size_t>(n)].DeviceView<2>(nfptot, ne);
        utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke)), iP = static_cast<std::size_t>(m.VMapP(fp, ke));
            const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
            const Real b = inner(fp, ke), hf = 0.5 * m.Fscale(fp, ke);
            del(fp, 0, ke) = hf * ((1.0 + b * std::copysign(1.0, nx)) * (gx[iP] - gx[iM]) * nx +
                                   (1.0 + b * std::copysign(1.0, ny)) * (gy[iP] - gy[iM]) * ny);
            del(fp, 1, ke) = hf * (1.0 + b * std::copysign(1.0, nz)) * (gz[iP] - gz[iM]) * nz;
        });
    }
    ProfScope prof("ND_lap_mat", 3);
    Real *const lh = Val(*w.lap_h, n), *const lv = Val(*w.lap_v, n);
    const Real* const gsqrt = m.Gsqrt.data();
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][2]) {
        const std::size_t i = nd.n + np * nd.ke;
        F[0][0] = gx[i];
        F[1][0] = gy[i];
        F[2][0] = 0.0;
        F[0][1] = 0.0;
        F[1][1] = 0.0;
        F[2][1] = gz[i];
    };
    const auto tend = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[2]) {
        const std::size_t i = nd.n + np * nd.ke;
        lh[i] = div[0] * gsqrt[i];
        lv[i] = div[1] * gsqrt[i];
    };
    const auto work = utility::kHasDevice ? Head(node_, np, 3, 2, ne) : DeviceView<Real, 4>();
    element::FusedDiv<2>(o, ne, flux, del, Metric(n), tend, work);
}

template <typename ElemOp>
void AtmDynNumdiff::UpdateVar(const ElemOp& op, int n, const Work& w, const Target& t, MeshField3D& upd,
                              const MeshField3D& DDENS, const MeshField3D& DENS_hyd)
{
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto o = op.DeviceOp();
    const std::size_t np = o.Np(), nfptot = o.NfpTot(), ne = m.Ne;
    if (ne == 0) return;
    const Real *const gx = Val(*w.gx, n), *const gy = Val(*w.gy, n), *const gz = Val(*w.gz, n);
    const Real *const ddens = Val(DDENS, n), *const dens_hyd = Val(DENS_hyd, n);
    const Real sign = params_.laplacian_num % 2 == 1 ? 1.0 : -1.0;
    const Real coef_h = sign * params_.coef_h, coef_v = sign * params_.coef_v;
    // The factor of the flux, c1 * DENS + c0: DENS if mul_dens, otherwise 1.
    const Real c1 = t.mul_dens ? 1.0 : 0.0, c0 = t.mul_dens ? 0.0 : 1.0;
    const auto del = Head(face_, nfptot, 1, ne);
    {
        // Fortran cal_del_flux_lap_with_coef, multiplied by Fscale
        ProfScope prof("ND_tend_face", 3);
        const auto inner = inner_odd_[static_cast<std::size_t>(n)].DeviceView<2>(nfptot, ne);
        utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke)), iP = static_cast<std::size_t>(m.VMapP(fp, ke));
            const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
            const Real b = inner(fp, ke), hf = 0.5 * m.Fscale(fp, ke);
            const Real wM = c1 * (dens_hyd[iM] + ddens[iM]) + c0, wP = c1 * (dens_hyd[iP] + ddens[iP]) + c0;
            del(fp, 0, ke) =
                hf * ((1.0 + b * std::copysign(1.0, nx)) * coef_h * (wP * gx[iP] - wM * gx[iM]) * nx +
                      (1.0 + b * std::copysign(1.0, ny)) * coef_h * (wP * gy[iP] - wM * gy[iM]) * ny +
                      (1.0 + b * std::copysign(1.0, nz)) * coef_v * (wP * gz[iP] - wM * gz[iM]) * nz);
        });
    }
    ProfScope prof("ND_tend_mat", 3);
    Real* const v = Val(upd, n);
    const Real* const gsqrt = m.Gsqrt.data();
    const Real dt = params_.dt / static_cast<Real>(params_.nsubstep);
    // The mixing ratio of a tracer is updated: r1 * DENS + r0 is DENS for a tracer, otherwise 1.
    const bool is_qtrc = t.kind == Target::kQtrc;
    const Real r1 = is_qtrc ? 1.0 : 0.0, r0 = is_qtrc ? 0.0 : 1.0;
    // For DDENS (= v), DENS is multiplied by 0 here, so the order of flux and tend does not matter.
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][1]) {
        const std::size_t i = nd.n + np * nd.ke;
        const Real r = c1 * (dens_hyd[i] + ddens[i]) + c0;
        F[0][0] = coef_h * r * gx[i];
        F[1][0] = coef_h * r * gy[i];
        F[2][0] = coef_v * r * gz[i];
    };
    const auto tend = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[1]) {
        const std::size_t i = nd.n + np * nd.ke;
        v[i] += dt * (div[0] * gsqrt[i]) / (r1 * (dens_hyd[i] + ddens[i]) + r0);
    };
    const auto work = utility::kHasDevice ? Head(node_, np, 3, 1, ne) : DeviceView<Real, 4>();
    element::FusedDiv<1>(o, ne, flux, del, Metric(n), tend, work);
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
