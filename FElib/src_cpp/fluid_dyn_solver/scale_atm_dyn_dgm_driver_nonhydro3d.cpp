#include "scale_atm_dyn_dgm_driver_nonhydro3d.hpp"

#include <stdexcept>
#include <string>
#include <utility>

#include "common/scale_prof.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.hpp"
#include "utility/device.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using std::size_t;

namespace {

using common::ProfScope;
using nonhydro3d::kPrgVarDDENS;
using nonhydro3d::kPrgVarHVecNum;
using nonhydro3d::kPrgVarMOMX;
using nonhydro3d::kPrgVarMOMY;
using nonhydro3d::kPrgVarMOMZ;
using nonhydro3d::kPrgVarNum;
using nonhydro3d::kPrgVarScalarNum;
using nonhydro3d::kPrgVarTHERM;

const std::string kClassName = "AtmDynDGMDriverNonhydro3D";

[[noreturn]] void Invalid(const std::string& msg) { throw std::invalid_argument(kClassName + ": " + msg); }

//! Whether EQS_TYPE is prefix + (the RHOT HEVI scheme: true, or the RHOT HEVE one: false).
bool IsHevi(const std::string& eqs_type, const std::string& prefix)
{
    if (eqs_type == prefix + "NONHYDRO3D_HEVE" || eqs_type == prefix + "NONHYDRO3D_RHOT_HEVE") return false;
    if (eqs_type == prefix + "NONHYDRO3D_HEVI" || eqs_type == prefix + "NONHYDRO3D_RHOT_HEVI") return true;
    Invalid("EQS_TYPE " + eqs_type + " is not supported on the " + (prefix.empty() ? "regional" : "global") +
            " domain (only " + prefix + "NONHYDRO3D_HEVE, " + prefix + "NONHYDRO3D_RHOT_HEVE, " + prefix +
            "NONHYDRO3D_HEVI, " + prefix + "NONHYDRO3D_RHOT_HEVI and NONE)");
}

nonhydro3d::PrgFields GetPrgFields(const PrgVars& prg, int n)
{
    return {prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n), prg.THERM.Local(n)};
}

nonhydro3d::HydroFields GetHydroFields(const AuxVars& aux, int n)
{
    return {aux.DENS_hyd.Local(n), aux.PRES_hyd.Local(n), aux.THERM_hyd.Local(n)};
}

//! The prognostic variables for TimeIntRK, which takes a list of the variables: their indices, and their arrays
//! on local mesh n in the same order.
const std::vector<int> kRkVarIDs = {kPrgVarDDENS, kPrgVarTHERM, kPrgVarMOMZ, kPrgVarMOMX, kPrgVarMOMY};
std::vector<common::TimeIntRK<2>::FieldView> GetRkVarList(const PrgVars& prg, int n)
{
    return {prg.DDENS.Local(n).DeviceVal(), prg.THERM.Local(n).DeviceVal(), prg.MOMZ.Local(n).DeviceVal(),
            prg.MOMX.Local(n).DeviceVal(), prg.MOMY.Local(n).DeviceVal()};
}

//! The buffers of the RK scheme for the tendencies at a stage. buffer(varid) gives that of a variable.
template <typename Buffer>
nonhydro3d::TendViews GetTendBuffers(Buffer buffer)
{
    return {buffer(kPrgVarDDENS), buffer(kPrgVarMOMX), buffer(kPrgVarMOMY), buffer(kPrgVarMOMZ), buffer(kPrgVarTHERM)};
}

}  // namespace

AtmDynDGMDriverNonhydro3D::Scheme AtmDynDGMDriverNonhydro3D::MakeScheme(const DriverNonhydro3DParams& p,
                                                                        const mesh::MeshCubeDom3D& mesh)
{
    if (p.eqs_type == "NONE") return nonhydro3d::NoDynamics();
    if (IsHevi(p.eqs_type, "")) return Scheme(std::in_place_type<nonhydro3d::RhotHevi>, mesh, p.vi_reuse_lu);
    return Scheme(std::in_place_type<nonhydro3d::RhotHeve>, mesh);
}

AtmDynDGMDriverNonhydro3D::Scheme AtmDynDGMDriverNonhydro3D::MakeScheme(const DriverNonhydro3DParams& p,
                                                                        const mesh::MeshCubedSphereDom3D& mesh)
{
    if (p.eqs_type == "NONE") return nonhydro3d::NoDynamics();
    if (IsHevi(p.eqs_type, "GLOBAL")) {
        return Scheme(std::in_place_type<nonhydro3d::GlobalRhotHevi>, mesh, p.vi_reuse_lu);
    }
    return Scheme(std::in_place_type<nonhydro3d::GlobalRhotHeve>, mesh);
}

nonhydro3d::RhotHevi* AtmDynDGMDriverNonhydro3D::ImplicitScheme() noexcept
{
    if (auto* const p = std::get_if<nonhydro3d::RhotHevi>(&scheme_)) return p;
    if (auto* const p = std::get_if<nonhydro3d::GlobalRhotHevi>(&scheme_)) return &p->Implicit();
    return nullptr;
}

AtmDynDGMDriverNonhydro3D::AtmDynDGMDriverNonhydro3D(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh,
                                                     ElemOpRef op, const DriverNonhydro3DParams& params)
    : AtmDynDGMDriverNonhydro3D(proc, mesh, op, params, MakeScheme(params, mesh), [&](int ns, int nhv) {
          return std::make_unique<data::MeshFieldCommCubeDom3D>(proc.comm, ns, nhv, 0, mesh);
      })
{
}

AtmDynDGMDriverNonhydro3D::AtmDynDGMDriverNonhydro3D(const common::ProcContext& proc,
                                                     const mesh::MeshCubedSphereDom3D& mesh, ElemOpRef op,
                                                     const DriverNonhydro3DParams& params)
    : AtmDynDGMDriverNonhydro3D(proc, mesh, op, params, MakeScheme(params, mesh), [&](int ns, int nhv) {
          return std::make_unique<data::MeshFieldCommCubedSphereDom3D>(proc.comm, ns, nhv, 0, mesh);
      })
{
}

AtmDynDGMDriverNonhydro3D::AtmDynDGMDriverNonhydro3D(const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                                                     ElemOpRef op, const DriverNonhydro3DParams& params,
                                                     Scheme&& scheme, const CommFactory& make_comm)
    : proc_(proc),
      mesh_(&mesh),
      op_(op),
      params_(params),
      DPRES_("DPRES", "Pa", mesh),
      DPhydDx_("DPhydDx", "Pa/m", mesh),
      DPhydDy_("DPhydDy", "Pa/m", mesh),
      scheme_(std::move(scheme)),
      bnd_(params.bnd, mesh)
{
    CheckDriverArgs(kClassName, proc_, mesh, op_, params_.dt);

    tint_ = MakeTimeInt(params_.tint_type, params_.dt, kPrgVarNum, mesh);
    const bool hevi = ImplicitScheme() != nullptr;
    if (!tint_.empty() && tint_.front().ImexFlag() != hevi) {
        Invalid("TINTEG_TYPE " + params_.tint_type + " cannot be used with EQS_TYPE " + params_.eqs_type +
                (hevi ? " (HEVI needs an IMEX scheme)" : " (an explicit scheme is needed)"));
    }

    if (hevi) alph_vi_.emplace("alph_vi", "m/s", mesh, data::LocalMeshFieldType::kNodesFaceVal);

    if (params_.modal_filter_flag) SetupModalFilter(filter_, op_, mesh, params_.mf_h, params_.mf_v);
    if (params_.sponge_layer_flag) sponge_.emplace(mesh, params_.sponge, params_.dt);

    // Halo exchange (collective; the same order on every process).
    comm_prg_ = make_comm(kPrgVarScalarNum, kPrgVarHVecNum);
    comm_dpres_ = make_comm(1, 0);
    comm_hyd_ = make_comm(4, 0);
}

AtmDynDGMDriverNonhydro3D::~AtmDynDGMDriverNonhydro3D() = default;

int AtmDynDGMDriverNonhydro3D::Nstage() const { return tint_.empty() ? 0 : tint_.front().Nstage(); }

void AtmDynDGMDriverNonhydro3D::CheckOnMesh(const std::string& caller,
                                            std::initializer_list<const MeshField3D*> fields) const
{
    for (const MeshField3D* f : fields) {
        if (&f->Mesh() != mesh_) {
            throw std::invalid_argument(kClassName + "::" + caller + ": field " + f->VarName() +
                                        " is not on the mesh of the driver");
        }
    }
}

void AtmDynDGMDriverNonhydro3D::SetHydrostaticState(AuxVars& aux)
{
    CheckOnMesh("SetHydrostaticState", {&aux.PRES_hyd, &aux.DENS_hyd, &aux.THERM_hyd, &aux.PRES_hyd_ref});
    ExchangeHalo(*comm_hyd_, {&aux.PRES_hyd, &aux.DENS_hyd, &aux.THERM_hyd, &aux.PRES_hyd_ref});
    std::visit(
        [&](const auto* elem_op) {
            for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
                nonhydro3d::CalcPhydHGrad(DPhydDx_.Local(n), DPhydDy_.Local(n), aux.PRES_hyd.Local(n),
                                          aux.PRES_hyd_ref.Local(n), *elem_op);
            }
        },
        op_);
    utility::Fence();
    hyd_set_ = true;
}

// ---------------------------------------------------------------------------
// A time step
// ---------------------------------------------------------------------------

void AtmDynDGMDriverNonhydro3D::Update(PrgVars& prg, AuxVars& aux, const PhyTends& tp, const MeshField2D& coriolis,
                                       TracerMassFlux* trc_mflx)
{
    CheckOnMesh("Update", {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &prg.THERM, &aux.PRES_hyd, &aux.DENS_hyd,
                           &aux.THERM_hyd, &aux.PRES_hyd_ref, &aux.PRES, &aux.Rtot, &aux.CVtot, &aux.CPtot,
                           &tp.DENS_tp, &tp.MOMX_tp, &tp.MOMY_tp, &tp.MOMZ_tp, &tp.RHOT_tp, &tp.RHOH_p});
    if (&coriolis.Mesh() != &mesh_->Mesh2D()) {
        throw std::invalid_argument(kClassName + "::Update: coriolis is not on the 2D mesh of the driver");
    }
    if (trc_mflx != nullptr) {
        CheckOnMesh("Update", {&trc_mflx->DDENS_TRC, &trc_mflx->DDENS0_TRC, &trc_mflx->MFLX_x_tavg,
                               &trc_mflx->MFLX_y_tavg, &trc_mflx->MFLX_z_tavg, &trc_mflx->alph_dens_M_tavg,
                               &trc_mflx->alph_dens_P_tavg});
    }
    if (!hyd_set_) throw std::logic_error(kClassName + "::Update: call SetHydrostaticState first");

    std::visit([&](const auto* elem_op) { AdvanceStep(*elem_op, {prg, aux, tp, coriolis, trc_mflx}); }, op_);
}

template <typename ElemOp>
void AtmDynDGMDriverNonhydro3D::AdvanceStep(const ElemOp& elem_op, const StepFields& f)
{
    const int LocalMeshNum = mesh_->LocalMeshNum();
    nonhydro3d::RhotHevi* const hevi = ImplicitScheme();

    StoreStateBeforeStep(f);

    for (int rkstage = 0; rkstage < Nstage(); ++rkstage) {
        if (hevi != nullptr) UpdateImplicitPart(f, rkstage);
        PrepareExplicitPart(f);
        for (int n = 0; n < LocalMeshNum; ++n) UpdateExplicitPart(elem_op, f, n, rkstage);
    }
    utility::Fence();
    if (hevi != nullptr) hevi->Release();

    if (f.trc_mflx != nullptr) {
        ProfScope prof("ATM_DYN_update_post");
        for (int n = 0; n < LocalMeshNum; ++n) CopyInterior(f.trc_mflx->DDENS_TRC, f.prg.DDENS, n);
        utility::Fence();
    }

    ApplyModalFilter<ElemOp>(f.prg);

    {
        ProfScope prof("ATM_DYN_update_post");
        nonhydro3d::CalcPressure(f.aux.PRES, DPRES_, f.prg, f.aux, /*entot_conserve=*/false);
    }
    utility::Fence();
}

//! Keeps the state before the step: all the variables for HEVI, and DDENS for the tracer advection.
void AtmDynDGMDriverNonhydro3D::StoreStateBeforeStep(const StepFields& f)
{
    ProfScope prof("ATM_DYN_update_pre");
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        if (ImplicitScheme() != nullptr) {
            const auto vars = GetRkVarList(f.prg, n);
            for (size_t v = 0; v < vars.size(); ++v) {
                tint_[n].StoreVar0(vars[v], kRkVarIDs[v], InteriorNodes(*mesh_, n));
            }
        }
        if (f.trc_mflx != nullptr) CopyInterior(f.trc_mflx->DDENS0_TRC, f.prg.DDENS, n);
    }
}

//! HEVI: the implicit tendencies of a stage, and the update with them.
void AtmDynDGMDriverNonhydro3D::UpdateImplicitPart(const StepFields& f, int rkstage)
{
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        common::TimeIntRK<2>& tint = tint_[n];
        {
            ProfScope prof("ATM_DYN_cal_vi");
            const int tintbuf_ind = tint.TendBufIndex(rkstage);
            const nonhydro3d::TendViews dt =
                GetTendBuffers([&](int varid) { return tint.TendBufIm(varid, tintbuf_ind); });
            const nonhydro3d::PrgViews prg0{tint.Var0(kPrgVarDDENS), tint.Var0(kPrgVarMOMX), tint.Var0(kPrgVarMOMY),
                                            tint.Var0(kPrgVarMOMZ), tint.Var0(kPrgVarTHERM)};
            ImplicitScheme()->CalVi(dt,
                                    {GetPrgFields(f.prg, n), GetHydroFields(f.aux, n), prg0, f.aux.Rtot.Local(n),
                                     f.aux.CVtot.Local(n), f.aux.CPtot.Local(n)},
                                    tint.GetImplicitDiagFac(rkstage));
        }
        ProfScope prof("ATM_DYN_store_impl");
        const auto vars = GetRkVarList(f.prg, n);
        for (size_t v = 0; v < vars.size(); ++v) {
            tint.StoreImplicit(rkstage, vars[v], kRkVarIDs[v], InteriorNodes(*mesh_, n));
        }
    }
}

//! The halos of the prognostic variables and DPRES, the pressure, and the boundary conditions.
void AtmDynDGMDriverNonhydro3D::PrepareExplicitPart(const StepFields& f)
{
    const PrgVars& prg = f.prg;
    {
        ProfScope prof("ATM_DYN_exchange_prgv");
        ExchangeHalo(*comm_prg_, {&prg.DDENS, &prg.THERM, &prg.MOMZ, &prg.MOMX, &prg.MOMY});
    }
    {
        ProfScope prof("ATM_DYN_cal_pres");
        nonhydro3d::CalcPressure(f.aux.PRES, DPRES_, prg, f.aux, /*entot_conserve=*/false);
    }
    {
        ProfScope prof("ATM_DYN_exchange_prgv");
        ExchangeHalo(*comm_dpres_, {&DPRES_});
    }
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        ProfScope prof("ATM_DYN_applyBC_prgv");
        bnd_.ApplyBCPrgVars(n, prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n));
    }
}

//! The explicit tendencies of a stage on a local mesh, and the update with them.
template <typename ElemOp>
void AtmDynDGMDriverNonhydro3D::UpdateExplicitPart(const ElemOp& elem_op, const StepFields& f, int n, int rkstage)
{
    common::TimeIntRK<2>& tint = tint_[n];
    const int tintbuf_ind = tint.TendBufIndex(rkstage);
    const nonhydro3d::TendViews dt = GetTendBuffers([&](int varid) { return tint.TendBufEx(varid, tintbuf_ind); });
    {
        ProfScope prof("ATM_DYN_update_caltend_ex");
        std::visit([&](auto& scheme) { scheme.CalTend(dt, GetTendInput(f, n), elem_op); }, scheme_);
    }
    if (sponge_) {
        ProfScope prof("ATM_DYN_caltend_sponge");
        sponge_->AddTend(n, dt.MOMX_dt, dt.MOMY_dt, dt.MOMZ_dt, f.prg.MOMX.Local(n), f.prg.MOMY.Local(n),
                         f.prg.MOMZ.Local(n));
    }
    if (f.trc_mflx != nullptr && !std::holds_alternative<nonhydro3d::NoDynamics>(scheme_)) {
        ProfScope prof("ATM_DYN_tavg_mflx");
        SaveTracerMassFlux(f, n, rkstage);
    }
    ProfScope prof("ATM_DYN_update_advance");
    tint.AdvanceVarlist(rkstage, GetRkVarList(f.prg, n), kRkVarIDs, InteriorNodes(*mesh_, n));
}

nonhydro3d::TendInput AtmDynDGMDriverNonhydro3D::GetTendInput(const StepFields& f, int n) const
{
    const PhyTends& tp = f.tp;
    return {GetPrgFields(f.prg, n),
            GetHydroFields(f.aux, n),
            DPRES_.Local(n),
            DPhydDx_.Local(n),
            DPhydDy_.Local(n),
            f.aux.Rtot.Local(n),
            f.aux.CPtot.Local(n),
            f.coriolis.Local(n),
            {tp.DENS_tp.Local(n), tp.MOMX_tp.Local(n), tp.MOMY_tp.Local(n), tp.MOMZ_tp.Local(n), tp.RHOT_tp.Local(n),
             tp.RHOH_p.Local(n)}};
}

//! Adds the contribution of a stage to the mass flux for the tracer advection.
void AtmDynDGMDriverNonhydro3D::SaveTracerMassFlux(const StepFields& f, int n, int rkstage)
{
    const TracerMassFlux& out = *f.trc_mflx;
    const common::TimeIntRK<2>& tint = tint_[n];
    const bool is_hevi = alph_vi_.has_value();
    const Real tavg_weight_h = tint.CoefBEx(rkstage);
    const Real tavg_weight_v = is_hevi ? tint.CoefBIm(rkstage) : tint.CoefBEx(rkstage);
    trcadvect3d::BndView alph_vi;  // used only with HEVI
    if (is_hevi) alph_vi = alph_vi_->Local(n).DeviceData().face_val;
    trcadvect3d::SaveMassFlux(
        {out.MFLX_x_tavg.Local(n), out.MFLX_y_tavg.Local(n), out.MFLX_z_tavg.Local(n)},
        {out.alph_dens_M_tavg.Local(n).DeviceData().face_val, out.alph_dens_P_tavg.Local(n).DeviceData().face_val},
        alph_vi, GetPrgFields(f.prg, n), GetHydroFields(f.aux, n), DPRES_.Local(n), rkstage, tavg_weight_h,
        tavg_weight_v, is_hevi);
}

template <typename ElemOp>
void AtmDynDGMDriverNonhydro3D::ApplyModalFilter(const PrgVars& prg)
{
    const auto* filter = std::get_if<ModalFilterOf<ElemOp>>(&filter_);
    if (filter == nullptr) return;  // without modal_filter_flag
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        ProfScope prof("ATM_DYN_update_modalfilter");
        filter_apply_.Apply(prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n),
                            prg.THERM.Local(n), *filter, /*do_weight_gsqrt=*/true);
    }
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
