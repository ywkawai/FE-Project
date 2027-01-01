#include "scale_atm_dyn_dgm_driver_trcadv3d.hpp"

#include <algorithm>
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

using std::size_t;

namespace {

using common::ProfScope;

const std::string kClassName = "AtmDynDGMDriverTrcAdv3D";
constexpr auto kFace = data::LocalMeshFieldType::kNodesFaceVal;

[[noreturn]] void Invalid(const std::string& msg) { throw std::invalid_argument(kClassName + ": " + msg); }

trcadvect3d::BndView FaceVal(const MeshField3D& f, int n) { return f.Local(n).DeviceData().face_val; }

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
      DDENS_TRC_("DDENS_TRC", "kg/m3", mesh),
      DDENS0_TRC_("DDENS0_TRC", "kg/m3", mesh),
      MFLX_x_tavg_("MASSFLX_X", "kg/s/m2", mesh),
      MFLX_y_tavg_("MASSFLX_Y", "kg/s/m2", mesh),
      MFLX_z_tavg_("MASSFLX_Z", "kg/s/m2", mesh),
      alphaDensM_("alphaDensM", "kg/m3.m/s", mesh, kFace),
      alphaDensP_("alphaDensP", "kg/m3.m/s", mesh, kFace),
      bnd_momflx_M_("bnd_momflx_M", "", mesh, kFace),
      bnd_momflx_P_("bnd_momflx_P", "", mesh, kFace),
      bnd_JFscale_("bnd_JFscale", "", mesh, kFace),
      CFLX_x_("CFLX_x", "", mesh),
      CFLX_y_("CFLX_y", "", mesh),
      CFLX_z_("CFLX_z", "", mesh),
      QTRC_tmp_("QTRC_tmp", "1", mesh)
{
    CheckDriverArgs(kClassName, proc_, mesh, op_, params_.dt);

    if (params_.modal_filter_flag) SetupModalFilter(filter_, op_, mesh, params_.mf_h, params_.mf_v);

    std::vector<atmosphere::TracerThermo> thermo;
    for (int iq = 0; iq < TracerNum(); ++iq) {
        const TracerSpec& trc = tracers_[iq];
        thermo.push_back(trc.thermo);
        if (!trc.advc) continue;
        advected_.push_back({iq,
                             {"TRCADV_" + trc.name, "1", mesh},
                             {"FCTCOEF_" + trc.name, "1", mesh},
                             {"bnd_numflux", "", mesh, kFace},
                             {"bnd_upw_sign", "", mesh, kFace}});
    }
    if (std::any_of(thermo.begin(), thermo.end(), [](const auto& t) { return !t.IsPassive(); })) {
        moist_.emplace(MoistWork{thermo, {"QDRY", "kg/kg", mesh}, {"DPRES", "Pa", mesh}, {mesh, thermo}});
    }

    // The variable index of the RK schemes is that of the tracer, as in Fortran.
    if (!tracers_.empty()) tint_ = MakeTimeInt(params_.tint_type, params_.dt, TracerNum(), mesh);
    CheckTimeIntScheme();

    // Halo exchange (collective; the same order on every process).
    comm_mflx_ = make_comm(params_.only_traceradv ? 2 : 1, 1);
    if (!advected_.empty()) {
        comm_qtrc_ = make_comm(AdvectedTracerNum(), 0);
        comm_fct_ = make_comm(AdvectedTracerNum(), 0);
    }
}

AtmDynDGMDriverTrcAdv3D::~AtmDynDGMDriverTrcAdv3D() = default;

void AtmDynDGMDriverTrcAdv3D::CheckTimeIntScheme() const
{
    if (tint_.empty()) return;
    const common::TimeIntRK<2>& tint = tint_.front();
    if (tint.ImexFlag()) Invalid("TINTEG_TYPE_TRACER must be an explicit scheme, not " + params_.tint_type);
    if (params_.disable_limiter) return;
    for (int rkstage = 0; rkstage < tint.Nstage(); ++rkstage) {
        const Real ratio = tint.EulerStepRatio(rkstage);
        if (!(std::isfinite(ratio) && ratio > 0.0)) {
            Invalid("the limiter cannot be used with TINTEG_TYPE_TRACER " + params_.tint_type +
                    " (not in the Shu-Osher form)");
        }
    }
}

void AtmDynDGMDriverTrcAdv3D::CheckOnMesh(const MeshField3D* f) const
{
    if (f == nullptr || &f->Mesh() != mesh_) {
        throw std::invalid_argument(kClassName + "::Update: field " + (f ? f->VarName() : "(null)") +
                                    " is not on the mesh of the driver");
    }
}

TracerMassFlux AtmDynDGMDriverTrcAdv3D::MassFlux()
{
    dyn_mflx_given_ = true;
    return {DDENS_TRC_, DDENS0_TRC_, MFLX_x_tavg_, MFLX_y_tavg_, MFLX_z_tavg_, alphaDensM_, alphaDensP_};
}

trcadvect3d::MassFluxViews AtmDynDGMDriverTrcAdv3D::GetMassFluxViews(int n) const
{
    return {FaceVal(bnd_momflx_M_, n),    FaceVal(bnd_momflx_P_, n),    FaceVal(bnd_JFscale_, n),
            CFLX_x_.Local(n).DeviceVal(), CFLX_y_.Local(n).DeviceVal(), CFLX_z_.Local(n).DeviceVal()};
}

trcadvect3d::AlphDensViews AtmDynDGMDriverTrcAdv3D::GetAlphDensViews(int n) const
{
    return {FaceVal(alphaDensM_, n), FaceVal(alphaDensP_, n)};
}

// ---------------------------------------------------------------------------
// A time step
// ---------------------------------------------------------------------------

void AtmDynDGMDriverTrcAdv3D::Update(const std::vector<MeshField3D*>& qtrc,
                                     const std::vector<const MeshField3D*>& rhoq_tp, PrgVars& prg, AuxVars& aux)
{
    if (qtrc.size() != tracers_.size() || rhoq_tp.size() != tracers_.size()) {
        throw std::invalid_argument(kClassName + "::Update: the number of the fields is not that of the tracers");
    }
    for (const MeshField3D* f : qtrc) CheckOnMesh(f);
    for (const MeshField3D* f : rhoq_tp) CheckOnMesh(f);
    for (const MeshField3D* f : {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &aux.DENS_hyd}) CheckOnMesh(f);
    if (moist_) {
        for (const MeshField3D* f : {&prg.THERM, &aux.PRES_hyd, &aux.THERM_hyd, &aux.PRES, &aux.Rtot, &aux.CVtot,
                                     &aux.CPtot}) {
            CheckOnMesh(f);
        }
    }
    if (!params_.only_traceradv && !dyn_mflx_given_) {
        throw std::logic_error(kClassName + "::Update: the mass flux of the dynamical core has not been set");
    }
    if (tracers_.empty()) return;

    const StepFields f{qtrc, rhoq_tp, prg, aux};
    PrepareMassFlux(f);

    ProfScope prof("ATM_DYN_trc_update");
    std::visit(
        [&](const auto* elem_op) {
            using ElemOp = std::decay_t<decltype(*elem_op)>;
            UpdateAdvectedTracers(*elem_op, f);
            UpdateOtherTracers<ElemOp>(f);
        },
        op_);
    utility::Fence();

    if (moist_) {
        UpdatePressureSpecificHeat(f);
        if (!params_.disable_limiter && !params_.only_traceradv) FixNegativeVal(f);
    }
}

//! The halos and the boundary conditions of the mass flux, and the quantities common to the tracers and stages.
void AtmDynDGMDriverTrcAdv3D::PrepareMassFlux(const StepFields& f)
{
    ProfScope prof("ATM_DYN_trc_update_pre");
    const int LocalMeshNum = mesh_->LocalMeshNum();
    if (params_.only_traceradv) {
        for (int n = 0; n < LocalMeshNum; ++n) {
            CopyInterior(DDENS0_TRC_, f.prg.DDENS, n);
            CopyInterior(DDENS_TRC_, f.prg.DDENS, n);
            CopyInterior(MFLX_x_tavg_, f.prg.MOMX, n);
            CopyInterior(MFLX_y_tavg_, f.prg.MOMY, n);
            CopyInterior(MFLX_z_tavg_, f.prg.MOMZ, n);
        }
    }
    {
        ProfScope prof_exchange("ATM_DYN_exchange_mflx", 3);
        if (params_.only_traceradv) {  // CalAlphDensAdvtest also reads the halo of DDENS
            ExchangeHalo(*comm_mflx_, {&DDENS_TRC_, &MFLX_z_tavg_, &MFLX_x_tavg_, &MFLX_y_tavg_});
        } else {
            ExchangeHalo(*comm_mflx_, {&MFLX_z_tavg_, &MFLX_x_tavg_, &MFLX_y_tavg_});
        }
    }
    for (int n = 0; n < LocalMeshNum; ++n) {
        auto &MFLX_x = MFLX_x_tavg_.Local(n), &MFLX_y = MFLX_y_tavg_.Local(n), &MFLX_z = MFLX_z_tavg_.Local(n);
        if (params_.only_traceradv) {  // before the boundary conditions, as in Fortran
            trcadvect3d::CalAlphDensAdvtest(GetAlphDensViews(n), DDENS_TRC_.Local(n), MFLX_x, MFLX_y, MFLX_z,
                                            f.aux.DENS_hyd.Local(n));
        }
        {
            ProfScope prof_bc("ATM_DYN_applyBC_mflux", 3);
            bnd_->ApplyBCPrgVars(n, MFLX_x, MFLX_y, MFLX_z);
        }
        trcadvect3d::PrepMassFlux(GetMassFluxViews(n), MFLX_x, MFLX_y, MFLX_z);
    }
}

//! The advected tracers: all of them are advanced together, stage by stage.
template <typename ElemOp>
void AtmDynDGMDriverTrcAdv3D::UpdateAdvectedTracers(const ElemOp& elem_op, const StepFields& f)
{
    if (advected_.empty()) return;
    const int LocalMeshNum = mesh_->LocalMeshNum();
    const int nstage = tint_.front().Nstage();
    // With tracers that have mass, the negative fixer is used instead of TMAR.
    const bool use_tmar = !params_.disable_limiter && (params_.only_traceradv || !moist_);

    for (AdvectedTracer& trc : advected_) {
        for (int n = 0; n < LocalMeshNum; ++n) CopyInterior(trc.QTRC, *f.qtrc[trc.iq], n);
    }

    for (int rkstage = 0; rkstage < nstage; ++rkstage) {
        ExchangeAdvectedTracers(*comm_qtrc_, &AdvectedTracer::QTRC);
        {
            ProfScope prof("cal_trcadv_fct_coef", 3);
            for (AdvectedTracer& trc : advected_) {
                for (int n = 0; n < LocalMeshNum; ++n) CalcFctCoef(trc, f, n, rkstage);
            }
        }
        ExchangeAdvectedTracers(*comm_fct_, &AdvectedTracer::FCT_coef);

        for (AdvectedTracer& trc : advected_) {
            for (int n = 0; n < LocalMeshNum; ++n) {
                common::TimeIntRK<2>& tint = tint_[n];
                {
                    ProfScope prof("ATM_DYN_update_caltend_ex_trc", 3);
                    scheme_.CalTend(tint.TendBufEx(trc.iq, tint.TendBufIndex(rkstage)), trc.QTRC.Local(n),
                                    GetMassFluxViews(n), {FaceVal(trc.bnd_numflux, n), FaceVal(trc.bnd_upw_sign, n)},
                                    trc.FCT_coef.Local(n), f.rhoq_tp[trc.iq]->Local(n), elem_op);
                }
                AdvanceTracer(trc.QTRC, f, trc.iq, n, rkstage);

                if (rkstage < nstage - 1) continue;
                ApplyModalFilter<ElemOp>(trc.QTRC, f, n);
                if (use_tmar) {
                    ProfScope prof("ATM_DYN_update_trc_TMAR", 3);
                    trcadvect3d::Tmar(trc.QTRC.Local(n), f.aux.DENS_hyd.Local(n), DDENS_TRC_.Local(n));
                }
            }
        }
    }

    for (const AdvectedTracer& trc : advected_) {
        for (int n = 0; n < LocalMeshNum; ++n) ConvertToFinalDensity(*f.qtrc[trc.iq], trc.QTRC, f, n);
    }
}

//! The tracers that are not advected: only the tendencies RHOQ_tp are applied.
template <typename ElemOp>
void AtmDynDGMDriverTrcAdv3D::UpdateOtherTracers(const StepFields& f)
{
    for (int iq = 0; iq < TracerNum(); ++iq) {
        if (tracers_[iq].advc) continue;
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            common::TimeIntRK<2>& tint = tint_[n];
            CopyInterior(QTRC_tmp_, *f.qtrc[iq], n);
            for (int rkstage = 0; rkstage < tint.Nstage(); ++rkstage) {
                const auto RHOQ_dt = tint.TendBufEx(iq, tint.TendBufIndex(rkstage));
                const utility::DeviceView<const Real, 2> RHOQ_tp = f.rhoq_tp[iq]->Local(n).DeviceVal();
                utility::ParallelFor(mesh_->RefElem3D().Np(), mesh_->LocalMesh(n).Ne(),
                                     [=](size_t p, size_t ke) { RHOQ_dt(p, ke) = RHOQ_tp(p, ke); });
                AdvanceTracer(QTRC_tmp_, f, iq, n, rkstage);
            }
            ApplyModalFilter<ElemOp>(QTRC_tmp_, f, n);
            ConvertToFinalDensity(*f.qtrc[iq], QTRC_tmp_, f, n);
        }
    }
}

//! Exchanges the halos of a field of all the advected tracers.
void AtmDynDGMDriverTrcAdv3D::ExchangeAdvectedTracers(data::MeshFieldCommBase& comm,
                                                      MeshField3D AdvectedTracer::*field)
{
    ProfScope prof("ATM_DYN_exchange_trc", 3);
    std::vector<data::MeshFieldBase*> fields;
    for (AdvectedTracer& trc : advected_) fields.push_back(&(trc.*field));
    ExchangeHalo(comm, fields);
}

//! The numerical flux and the FCT coefficients of a stage.
void AtmDynDGMDriverTrcAdv3D::CalcFctCoef(AdvectedTracer& trc, const StepFields& f, int n, int rkstage)
{
    const common::TimeIntRK<2>& tint = tint_[n];
    // The length of the forward Euler step in the stage. The ratio is not always defined without the limiter.
    const Real dt = params_.disable_limiter ? params_.dt : params_.dt * tint.EulerStepRatio(rkstage);
    scheme_.CalcFctCoef(trc.FCT_coef.Local(n), {FaceVal(trc.bnd_numflux, n), FaceVal(trc.bnd_upw_sign, n)},
                        trc.QTRC.Local(n), GetMassFluxViews(n), GetAlphDensViews(n), f.rhoq_tp[trc.iq]->Local(n),
                        {f.aux.DENS_hyd.Local(n), DDENS_TRC_.Local(n), DDENS0_TRC_.Local(n)}, tint.CoefCEx(rkstage),
                        dt, params_.disable_limiter);
}

//! The update of a stage with the tendency in the buffer of the RK scheme.
void AtmDynDGMDriverTrcAdv3D::AdvanceTracer(MeshField3D& QTRC, const StepFields& f, int iq, int n, int rkstage)
{
    ProfScope prof("ATM_DYN_update_advance_trc", 3);
    tint_[n].AdvanceTracerVar(rkstage, QTRC.Local(n).DeviceVal(), iq, InteriorNodes(*mesh_, n),
                              DDENS_TRC_.Local(n).DeviceVal(), DDENS0_TRC_.Local(n).DeviceVal(),
                              f.aux.DENS_hyd.Local(n).DeviceVal());
}

//! The modal filter of a tracer or, if only the density is filtered, the adjustment to it.
template <typename ElemOp>
void AtmDynDGMDriverTrcAdv3D::ApplyModalFilter(MeshField3D& QTRC, const StepFields& f, int n)
{
    const auto* filter = std::get_if<ModalFilterOf<ElemOp>>(&filter_);
    const bool only_dens_filtered = filter == nullptr && params_.dyn_modal_filter_flag && !params_.only_traceradv;
    if (filter == nullptr && !only_dens_filtered) return;

    ProfScope prof("ATM_DYN_update_qtrc_modalfilter", 3);
    const auto &DENS_hyd = f.aux.DENS_hyd.Local(n), &DDENS = f.prg.DDENS.Local(n);
    if (only_dens_filtered) {
        filter_apply_.AdjustTracer(QTRC.Local(n), DENS_hyd, DDENS_TRC_.Local(n), DDENS);
    } else {
        filter_apply_.ApplyTracer(QTRC.Local(n), DENS_hyd, DDENS_TRC_.Local(n), DDENS, *filter);
    }
}

//! QTRC = the mixing ratio to the density after the modal filter of the dynamical core, from QTRC_tmp, that to
//! the density before the filter.
void AtmDynDGMDriverTrcAdv3D::ConvertToFinalDensity(MeshField3D& QTRC, const MeshField3D& QTRC_tmp,
                                                    const StepFields& f, int n)
{
    using ConstView = utility::DeviceView<const Real, 2>;
    const auto q = QTRC.Local(n).DeviceVal();
    const ConstView q_tmp = QTRC_tmp.Local(n).DeviceVal();
    const ConstView DENS_hyd = f.aux.DENS_hyd.Local(n).DeviceVal();
    const ConstView DDENS_TRC = DDENS_TRC_.Local(n).DeviceVal();
    const ConstView DDENS = f.prg.DDENS.Local(n).DeviceVal();
    utility::ParallelFor(mesh_->RefElem3D().Np(), mesh_->LocalMesh(n).Ne(), [=](size_t p, size_t ke) {
        q(p, ke) =
            (DENS_hyd(p, ke) + DDENS_TRC(p, ke)) / (DENS_hyd(p, ke) + DDENS(p, ke)) * q_tmp(p, ke);
    });
}

//! The specific heats and the pressure of the new state.
void AtmDynDGMDriverTrcAdv3D::UpdatePressureSpecificHeat(const StepFields& f)
{
    atmosphere::CalcSpecificHeat(moist_->QDRY, f.aux.Rtot, f.aux.CVtot, f.aux.CPtot, {f.qtrc.begin(), f.qtrc.end()},
                                 moist_->thermo);
    nonhydro3d::CalcPressure(f.aux.PRES, moist_->DPRES, f.prg, f.aux, /*entot_conserve=*/false);
}

void AtmDynDGMDriverTrcAdv3D::FixNegativeVal(const StepFields& f)
{
    ProfScope prof("ATM_DYN_trc_negative_fixer");
    moist_->negative_fixer.Apply(f.qtrc, {f.prg.DDENS, f.aux.PRES, f.aux.Rtot, f.aux.CVtot, f.aux.CPtot, moist_->QDRY,
                                          &f.prg.THERM, f.aux.DENS_hyd, f.aux.THERM_hyd});
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
