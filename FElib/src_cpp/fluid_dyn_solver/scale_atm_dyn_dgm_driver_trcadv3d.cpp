#include "scale_atm_dyn_dgm_driver_trcadv3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <type_traits>

#include "common/scale_prof.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

namespace {

using common::ProfScope;

constexpr const char* kWho = "AtmDynDGMDriverTrcAdv3D";

//! The modal filter that matches an element operation.
template <typename ElemOp>
using FilterOf = std::conditional_t<std::is_same_v<ElemOp, element::ElementOperationTensorProd3D>,
                                    element::ModalFilter3DTensorProd, element::ModalFilter3DGeneral>;

[[noreturn]] void Invalid(const std::string& msg) { throw std::invalid_argument(std::string(kWho) + ": " + msg); }

Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
trcadvect3d::BndView Face(const MeshField3D& f, int n) { return f.Local(n).DeviceData().face_val; }

std::size_t InteriorSize(const mesh::LocalMesh3D& lc)
{
    return static_cast<std::size_t>(lc.RefElem3D().Np()) * static_cast<std::size_t>(lc.Ne());
}

void Copy(MeshField3D& dst, const MeshField3D& src, int n)
{
    Real* const d = Val(dst, n);
    const Real* const s = Val(src, n);
    utility::ParallelFor(InteriorSize(src.Mesh().LocalMesh(n)), [=](std::size_t i) { d[i] = s[i]; });
}

void Exchange(data::MeshFieldCommBase& comm, std::vector<MeshField3D>& f)
{
    std::vector<const data::MeshFieldBase*> in;
    std::vector<data::MeshFieldBase*> out;
    for (auto& x : f) {
        in.push_back(&x);
        out.push_back(&x);
    }
    comm.Put(in, 0);
    comm.Exchange();
    comm.Get(out, 0);
}

constexpr auto kFace = data::LocalMeshFieldType::kNodesFaceVal;

}  // namespace

AtmDynDGMDriverTrcAdv3D::AtmDynDGMDriverTrcAdv3D(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh,
                                                 ElemOpRef op, const AtmDynBnd& bnd,
                                                 const DriverTrcAdv3DParams& params,
                                                 const std::vector<TracerSpec>& tracers)
    : AtmDynDGMDriverTrcAdv3D(proc, mesh, op, bnd, params, tracers, [&](int ns, int nhv) {
          return std::make_unique<data::MeshFieldCommCubeDom3D>(proc.comm, ns, nhv, 0, mesh);
      })
{
}

AtmDynDGMDriverTrcAdv3D::AtmDynDGMDriverTrcAdv3D(const common::ProcContext& proc,
                                                 const mesh::MeshCubedSphereDom3D& mesh, ElemOpRef op,
                                                 const AtmDynBnd& bnd, const DriverTrcAdv3DParams& params,
                                                 const std::vector<TracerSpec>& tracers)
    : AtmDynDGMDriverTrcAdv3D(proc, mesh, op, bnd, params, tracers, [&](int ns, int nhv) {
          return std::make_unique<data::MeshFieldCommCubedSphereDom3D>(proc.comm, ns, nhv, 0, mesh);
      })
{
}

AtmDynDGMDriverTrcAdv3D::AtmDynDGMDriverTrcAdv3D(const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                                                 ElemOpRef op, const AtmDynBnd& bnd,
                                                 const DriverTrcAdv3DParams& params,
                                                 const std::vector<TracerSpec>& tracers, const CommFactory& make_comm)
    : proc_(proc),
      mesh_(&mesh),
      op_(op),
      bnd_(&bnd),
      params_(params),
      tracers_(tracers),
      scheme_(mesh),
      ddens_trc_("DDENS_TRC", "kg/m3", mesh),
      ddens0_trc_("DDENS0_TRC", "kg/m3", mesh),
      mflx_x_("MASSFLX_X", "kg/s/m2", mesh),
      mflx_y_("MASSFLX_Y", "kg/s/m2", mesh),
      mflx_z_("MASSFLX_Z", "kg/s/m2", mesh),
      alph_dens_M_("alphaDensM", "kg/m3.m/s", mesh, kFace),
      alph_dens_P_("alphaDensP", "kg/m3.m/s", mesh, kFace),
      momflx_M_("bnd_momflx_M", "", mesh, kFace),
      momflx_P_("bnd_momflx_P", "", mesh, kFace),
      JFscale_("bnd_JFscale", "", mesh, kFace),
      cflx_x_("CFLX_x", "", mesh),
      cflx_y_("CFLX_y", "", mesh),
      cflx_z_("CFLX_z", "", mesh),
      qtrc_tmp_("QTRC_tmp", "1", mesh)
{
    if (!(params_.dt > 0.0)) Invalid("dt must be positive");
    if (proc_.comm == MPI_COMM_NULL || proc_.nprocs != mesh.PrcNum() || proc_.myrank != mesh.PrcMyrank()) {
        Invalid("the process context does not match the mesh (nprocs, myrank)");
    }
    const std::size_t np = static_cast<std::size_t>(mesh.RefElem3D().Np());
    std::visit(
        [&](const auto* o) {
            if (o == nullptr) Invalid("the element operation is null");
            const auto d = o->DeviceOp();
            if (d.Np() != np || d.NfpTot() != static_cast<std::size_t>(mesh.RefElem3D().NfpTot())) {
                Invalid("the element operation does not match the element");
            }
            if (params_.modal_filter_flag) {
                filter_.template emplace<FilterOf<std::decay_t<decltype(*o)>>>(mesh.RefElem3D(), params_.mf_h,
                                                                               params_.mf_v);
            }
        },
        op_);
    for (std::size_t iq = 0; iq < tracers_.size(); ++iq) {
        if (tracers_[iq].advc) adv_list_.push_back(static_cast<int>(iq));
    }

    std::vector<atmosphere::TracerThermo> thermo;
    for (const auto& t : tracers_) thermo.push_back(t.thermo);
    if (std::any_of(thermo.begin(), thermo.end(), [](const auto& t) { return !t.IsPassive(); })) {
        moist_.emplace(Moist_t{thermo, {"QDRY", "kg/kg", mesh}, {"DPRES", "Pa", mesh}, {mesh, thermo}});
    }

    // The variable index of the RK schemes is that of the tracer, as in Fortran.
    for (int n = 0; n < mesh.LocalMeshNum() && !tracers_.empty(); ++n) {
        tint_.emplace_back(params_.tint_type, params_.dt, TracerNum(),
                           std::array<std::size_t, 2>{np, static_cast<std::size_t>(mesh.LocalMesh(n).NeA())});
    }
    if (!tint_.empty()) {
        const auto& t = tint_.front();
        if (t.ImexFlag()) Invalid("TINTEG_TYPE_TRACER must be an explicit scheme, not " + params_.tint_type);
        for (int s = 0; s < t.Nstage() && !params_.disable_limiter; ++s) {
            const Real r = t.EulerStepRatio(s);
            if (!(std::isfinite(r) && r > 0.0)) {
                Invalid("the limiter cannot be used with TINTEG_TYPE_TRACER " + params_.tint_type +
                        " (not in the Shu-Osher form)");
            }
        }
    }

    const int qadv = AdvectedTracerNum();
    for (const int iq : adv_list_) {
        const std::string& name = tracers_[static_cast<std::size_t>(iq)].name;
        qtrc_adv_.emplace_back("TRCADV_" + name, "1", mesh);
        fct_coef_.emplace_back("FCTCOEF_" + name, "1", mesh);
        numflux_.emplace_back("bnd_numflux", "", mesh, kFace);
        upw_sign_.emplace_back("bnd_upw_sign", "", mesh, kFace);
    }

    // Halo exchange (collective; the same order on every process).
    comm_mflx_ = make_comm(params_.only_traceradv ? 2 : 1, 1);
    if (qadv > 0) {
        comm_qtrc_ = make_comm(qadv, 0);
        comm_fct_ = make_comm(qadv, 0);
    }
}

AtmDynDGMDriverTrcAdv3D::~AtmDynDGMDriverTrcAdv3D() = default;

TracerMassFlux AtmDynDGMDriverTrcAdv3D::MassFlux()
{
    dyn_mflx_given_ = true;
    return {ddens_trc_, ddens0_trc_, mflx_x_, mflx_y_, mflx_z_, alph_dens_M_, alph_dens_P_};
}

trcadvect3d::MassFluxViews AtmDynDGMDriverTrcAdv3D::MflxViews(int n) const
{
    return {Face(momflx_M_, n),
            Face(momflx_P_, n),
            Face(JFscale_, n),
            cflx_x_.Local(n).DeviceData().val,
            cflx_y_.Local(n).DeviceData().val,
            cflx_z_.Local(n).DeviceData().val};
}

void AtmDynDGMDriverTrcAdv3D::CheckOnMesh(const MeshField3D* f) const
{
    if (f == nullptr || &f->Mesh() != mesh_) {
        throw std::invalid_argument(std::string(kWho) + "::Update: field " + (f ? f->VarName() : "(null)") +
                                    " is not on the mesh of the driver");
    }
}

void AtmDynDGMDriverTrcAdv3D::Update(const std::vector<MeshField3D*>& qtrc,
                                     const std::vector<const MeshField3D*>& rhoq_tp, PrgVars& prg, AuxVars& aux)
{
    if (qtrc.size() != tracers_.size() || rhoq_tp.size() != tracers_.size()) {
        throw std::invalid_argument(std::string(kWho) + "::Update: the number of the fields is not that of the tracers");
    }
    for (const auto* f : qtrc) CheckOnMesh(f);
    for (const auto* f : rhoq_tp) CheckOnMesh(f);
    for (const MeshField3D* f : {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &aux.DENS_hyd}) CheckOnMesh(f);
    if (moist_) {
        for (const MeshField3D* f : {&prg.THERM, &aux.PRES_hyd, &aux.THERM_hyd, &aux.PRES, &aux.Rtot, &aux.CVtot,
                                     &aux.CPtot}) {
            CheckOnMesh(f);
        }
    }
    if (!params_.only_traceradv && !dyn_mflx_given_) {
        throw std::logic_error(std::string(kWho) + "::Update: the mass flux of the dynamical core has not been set");
    }
    if (tracers_.empty()) return;

    PrepareMassFlux(prg, aux);

    ProfScope prof("ATM_DYN_trc_update");
    std::visit(
        [&](const auto* o) {
            UpdateImpl(*o, std::get_if<FilterOf<std::decay_t<decltype(*o)>>>(&filter_), qtrc, rhoq_tp, prg, aux);
        },
        op_);
    if (moist_) UpdateMoist(qtrc, prg, aux);
}

void AtmDynDGMDriverTrcAdv3D::UpdateMoist(const std::vector<MeshField3D*>& qtrc, PrgVars& prg, AuxVars& aux)
{
    atmosphere::CalcSpecificHeat(moist_->qdry, aux.Rtot, aux.CVtot, aux.CPtot, {qtrc.begin(), qtrc.end()},
                                 moist_->thermo);
    nonhydro3d::CalcPressure(aux.PRES, moist_->dpres, prg.DDENS, prg.MOMX, prg.MOMY, prg.MOMZ, prg.THERM, aux.PRES_hyd,
                             aux.DENS_hyd, aux.THERM_hyd, aux.Rtot, aux.CVtot, aux.CPtot, false);
    if (params_.disable_limiter || params_.only_traceradv) return;
    ProfScope prof("ATM_DYN_trc_negative_fixer");
    moist_->fixer.Apply(qtrc, prg.DDENS, aux.PRES, aux.Rtot, aux.CVtot, aux.CPtot, moist_->qdry, &prg.THERM,
                        aux.DENS_hyd, aux.THERM_hyd);
}

void AtmDynDGMDriverTrcAdv3D::PrepareMassFlux(PrgVars& prg, AuxVars& aux)
{
    ProfScope prof("ATM_DYN_trc_update_pre");
    const int nlocal = mesh_->LocalMeshNum();
    if (params_.only_traceradv) {
        for (int n = 0; n < nlocal; ++n) {
            Copy(ddens0_trc_, prg.DDENS, n);
            Copy(ddens_trc_, prg.DDENS, n);
            Copy(mflx_x_, prg.MOMX, n);
            Copy(mflx_y_, prg.MOMY, n);
            Copy(mflx_z_, prg.MOMZ, n);
        }
    }
    {
        ProfScope prof_c("ATM_DYN_exchange_mflx", 3);
        std::vector<const data::MeshFieldBase*> in = {&mflx_z_, &mflx_x_, &mflx_y_};
        std::vector<data::MeshFieldBase*> out = {&mflx_z_, &mflx_x_, &mflx_y_};
        if (params_.only_traceradv) {  // read in the halo by CalAlphDensAdvtest
            in.insert(in.begin(), &ddens_trc_);
            out.insert(out.begin(), &ddens_trc_);
        }
        comm_mflx_->Put(in, 0);
        comm_mflx_->Exchange();
        comm_mflx_->Get(out, 0);
    }
    for (int n = 0; n < nlocal; ++n) {
        if (params_.only_traceradv) {  // before the boundary conditions, as in Fortran
            trcadvect3d::CalAlphDensAdvtest({Face(alph_dens_M_, n), Face(alph_dens_P_, n)}, ddens_trc_.Local(n),
                                            mflx_x_.Local(n), mflx_y_.Local(n), mflx_z_.Local(n),
                                            aux.DENS_hyd.Local(n));
        }
        {
            ProfScope prof_b("ATM_DYN_applyBC_mflux", 3);
            bnd_->ApplyBCPrgVars(n, mflx_x_.Local(n), mflx_y_.Local(n), mflx_z_.Local(n));
        }
        trcadvect3d::PrepMassFlux(MflxViews(n), mflx_x_.Local(n), mflx_y_.Local(n), mflx_z_.Local(n));
    }
}

template <typename ElemOp, typename Filter>
void AtmDynDGMDriverTrcAdv3D::UpdateImpl(const ElemOp& op, const Filter* filter, const std::vector<MeshField3D*>& qtrc,
                                         const std::vector<const MeshField3D*>& rhoq_tp, PrgVars& prg, AuxVars& aux)
{
    const int nlocal = mesh_->LocalMeshNum();
    const int nstage = tint_.empty() ? 0 : tint_.front().Nstage();
    const std::size_t np = static_cast<std::size_t>(mesh_->RefElem3D().Np());
    const std::size_t qadv = adv_list_.size();
    const bool tmar = !params_.disable_limiter && (params_.only_traceradv || !moist_);  // otherwise the negative fixer

    const auto advance = [&](int s, MeshField3D& q, int iq, int n) {
        ProfScope prof("ATM_DYN_update_advance_trc", 3);
        const common::BoxRange<2> interior{{0, 0}, {np, static_cast<std::size_t>(mesh_->LocalMesh(n).Ne())}};
        tint_[static_cast<std::size_t>(n)].AdvanceTracerVar(s, q.Local(n).DeviceData().val, iq, interior,
                                                            ddens_trc_.Local(n).DeviceData().val,
                                                            ddens0_trc_.Local(n).DeviceData().val,
                                                            aux.DENS_hyd.Local(n).DeviceData().val);
    };
    const auto apply_filter = [&](MeshField3D& q, int n) {
        const bool adjust = params_.dyn_modal_filter_flag && !params_.only_traceradv;
        if (filter == nullptr && !adjust) return;
        ProfScope prof("ATM_DYN_update_qtrc_modalfilter", 3);
        const auto &dens_hyd = aux.DENS_hyd.Local(n), &ddens = prg.DDENS.Local(n);
        if (filter != nullptr) {
            filter_apply_.ApplyTracer(q.Local(n), dens_hyd, ddens_trc_.Local(n), ddens, *filter);
        } else {
            filter_apply_.AdjustTracer(q.Local(n), dens_hyd, ddens_trc_.Local(n), ddens);
        }
    };
    // The mixing ratio to the density after the modal filter of the dynamical core.
    const auto finish = [&](MeshField3D& out, const MeshField3D& in, int n) {
        Real* const q = Val(out, n);
        const Real *const a = Val(in, n), *const dens_hyd = Val(aux.DENS_hyd, n);
        const Real *const ddens_trc = Val(ddens_trc_, n), *const ddens = Val(prg.DDENS, n);
        utility::ParallelFor(InteriorSize(mesh_->LocalMesh(n)), [=](std::size_t i) {
            q[i] = (dens_hyd[i] + ddens_trc[i]) / (dens_hyd[i] + ddens[i]) * a[i];
        });
    };

    // --- Advected tracers -------------------------------------------------------------
    for (std::size_t a = 0; a < qadv; ++a) {
        for (int n = 0; n < nlocal; ++n) Copy(qtrc_adv_[a], *qtrc[static_cast<std::size_t>(adv_list_[a])], n);
    }
    for (int s = 0; s < nstage && qadv > 0; ++s) {
        const bool last = (s == nstage - 1);
        {
            ProfScope prof("ATM_DYN_exchange_trc", 3);
            Exchange(*comm_qtrc_, qtrc_adv_);
        }
        {
            ProfScope prof("cal_trcadv_fct_coef", 3);
            for (std::size_t a = 0; a < qadv; ++a) {
                const auto& tp = *rhoq_tp[static_cast<std::size_t>(adv_list_[a])];
                for (int n = 0; n < nlocal; ++n) {
                    const auto& tint = tint_[static_cast<std::size_t>(n)];
                    // the ratio is used only with the limiter
                    const Real dt = params_.disable_limiter ? params_.dt : params_.dt * tint.EulerStepRatio(s);
                    scheme_.CalcFctCoef(fct_coef_[a].Local(n), {Face(numflux_[a], n), Face(upw_sign_[a], n)},
                                        qtrc_adv_[a].Local(n), MflxViews(n),
                                        {Face(alph_dens_M_, n), Face(alph_dens_P_, n)}, tp.Local(n),
                                        {aux.DENS_hyd.Local(n), ddens_trc_.Local(n), ddens0_trc_.Local(n)},
                                        tint.CoefCEx(s), dt, params_.disable_limiter);
                }
            }
        }
        {
            ProfScope prof("ATM_DYN_exchange_trc", 3);
            Exchange(*comm_fct_, fct_coef_);
        }
        for (std::size_t a = 0; a < qadv; ++a) {
            const int iq = adv_list_[a];
            for (int n = 0; n < nlocal; ++n) {
                auto& tint = tint_[static_cast<std::size_t>(n)];
                {
                    ProfScope prof("ATM_DYN_update_caltend_ex_trc", 3);
                    scheme_.CalTend(tint.TendBufEx(iq, tint.TendBufIndex(s)), qtrc_adv_[a].Local(n), MflxViews(n),
                                    {Face(numflux_[a], n), Face(upw_sign_[a], n)}, fct_coef_[a].Local(n),
                                    rhoq_tp[static_cast<std::size_t>(iq)]->Local(n), op);
                }
                advance(s, qtrc_adv_[a], iq, n);
                if (last) {
                    apply_filter(qtrc_adv_[a], n);
                    if (tmar) {
                        ProfScope prof("ATM_DYN_update_trc_TMAR", 3);
                        trcadvect3d::Tmar(qtrc_adv_[a].Local(n), aux.DENS_hyd.Local(n), ddens_trc_.Local(n));
                    }
                }
            }
        }
    }
    for (std::size_t a = 0; a < qadv; ++a) {
        for (int n = 0; n < nlocal; ++n) finish(*qtrc[static_cast<std::size_t>(adv_list_[a])], qtrc_adv_[a], n);
    }

    // --- Tracers which are not advected -------------------------------------------------
    for (std::size_t iq = 0; iq < tracers_.size(); ++iq) {
        if (tracers_[iq].advc) continue;
        for (int n = 0; n < nlocal; ++n) {
            auto& tint = tint_[static_cast<std::size_t>(n)];
            const std::size_t len = InteriorSize(mesh_->LocalMesh(n));
            const Real* const tp = Val(*rhoq_tp[iq], n);
            Copy(qtrc_tmp_, *qtrc[iq], n);
            for (int s = 0; s < nstage; ++s) {
                Real* const dt = tint.TendBufEx(static_cast<int>(iq), tint.TendBufIndex(s)).data();
                utility::ParallelFor(len, [=](std::size_t i) { dt[i] = tp[i]; });
                advance(s, qtrc_tmp_, static_cast<int>(iq), n);
            }
            apply_filter(qtrc_tmp_, n);
            finish(*qtrc[iq], qtrc_tmp_, n);
        }
    }
    utility::Fence();
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
