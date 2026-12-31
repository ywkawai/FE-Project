#include "scale_atm_dyn_dgm_driver_nonhydro3d.hpp"

#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "common/scale_prof.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

namespace {

using nonhydro3d::kPrgVarDDENS;
using nonhydro3d::kPrgVarHVecNum;
using nonhydro3d::kPrgVarMOMX;
using nonhydro3d::kPrgVarMOMY;
using nonhydro3d::kPrgVarMOMZ;
using nonhydro3d::kPrgVarNum;
using nonhydro3d::kPrgVarScalarNum;
using nonhydro3d::kPrgVarTHERM;

constexpr const char* kWho = "AtmDynDGMDriverNonhydro3D";

//! The modal filter that matches an element operation.
template <typename ElemOp>
struct FilterOf;
template <>
struct FilterOf<element::ElementOperationTensorProd3D> {
    using type = element::ModalFilter3DTensorProd;
};
template <>
struct FilterOf<element::ElementOperationGeneral> {
    using type = element::ModalFilter3DGeneral;
};

[[noreturn]] void Invalid(const std::string& msg) { throw std::invalid_argument(std::string(kWho) + ": " + msg); }

//! Whether EQS_TYPE is prefix + (the RHOT HEVI scheme: true, or the RHOT HEVE one: false).
bool IsHevi(const std::string& eqs_type, const std::string& prefix)
{
    if (eqs_type == prefix + "NONHYDRO3D_HEVE" || eqs_type == prefix + "NONHYDRO3D_RHOT_HEVE") return false;
    if (eqs_type == prefix + "NONHYDRO3D_HEVI" || eqs_type == prefix + "NONHYDRO3D_RHOT_HEVI") return true;
    Invalid("EQS_TYPE " + eqs_type + " is not supported on the " + (prefix.empty() ? "regional" : "global") +
            " domain (only " + prefix + "NONHYDRO3D_HEVE, " + prefix + "NONHYDRO3D_RHOT_HEVE, " + prefix +
            "NONHYDRO3D_HEVI, " + prefix + "NONHYDRO3D_RHOT_HEVI and NONE)");
}

//! dst = src in the interior of local mesh n.
void CopyInterior(MeshField3D& dst, const MeshField3D& src, int n)
{
    const auto& lc = src.Mesh().LocalMesh(n);
    const std::size_t len = static_cast<std::size_t>(lc.RefElem3D().Np()) * static_cast<std::size_t>(lc.Ne());
    Real* const d = dst.Local(n).DeviceData().val.data();
    const Real* const q = src.Local(n).DeviceData().val.data();
    utility::ParallelFor(len, [=](std::size_t i) { d[i] = q[i]; });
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
    if (!(params_.dt > 0.0)) Invalid("dt must be positive");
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

    // RK schemes of the local meshes (Fortran AtmDynDGMDriver_base3D_Init): (Np, NeA) per variable.
    tint_.reserve(static_cast<std::size_t>(mesh.LocalMeshNum()));
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        tint_.emplace_back(params_.tint_type, params_.dt, kPrgVarNum,
                           std::array<std::size_t, 2>{np, static_cast<std::size_t>(mesh.LocalMesh(n).NeA())});
    }
    const bool hevi = ImplicitScheme() != nullptr;
    if (!tint_.empty() && tint_.front().ImexFlag() != hevi) {
        Invalid("TINTEG_TYPE " + params_.tint_type + " cannot be used with EQS_TYPE " + params_.eqs_type +
                (hevi ? " (HEVI needs an IMEX scheme)" : " (an explicit scheme is needed)"));
    }

    if (hevi) alph_vi_.emplace("alph_vi", "m/s", mesh, data::LocalMeshFieldType::kNodesFaceVal);

    if (params_.modal_filter_flag) {
        std::visit(
            [&](const auto* o) {
                using Filter = typename FilterOf<std::decay_t<decltype(*o)>>::type;
                filter_.template emplace<Filter>(mesh.RefElem3D(), params_.mf_h, params_.mf_v);
            },
            op_);
    }

    if (params_.sponge_layer_flag) sponge_.emplace(mesh, params_.sponge, params_.dt);

    // Halo exchange (collective; the same order on every process).
    comm_prg_ = make_comm(kPrgVarScalarNum, kPrgVarHVecNum);
    comm_dpres_ = make_comm(1, 0);
    comm_hyd_ = make_comm(4, 0);
}

AtmDynDGMDriverNonhydro3D::~AtmDynDGMDriverNonhydro3D() = default;

int AtmDynDGMDriverNonhydro3D::Nstage() const { return tint_.empty() ? 0 : tint_.front().Nstage(); }

void AtmDynDGMDriverNonhydro3D::CheckOnMesh(const char* who,
                                            std::initializer_list<const data::MeshFieldBase*> fields) const
{
    for (const auto* f : fields) {
        const auto* f3 = dynamic_cast<const MeshField3D*>(f);
        if (f3 == nullptr || &f3->Mesh() != mesh_) {
            throw std::invalid_argument(std::string(kWho) + "::" + who + ": field " + (f ? f->VarName() : "(null)") +
                                        " is not a 3D field on the mesh of the driver");
        }
    }
}

void AtmDynDGMDriverNonhydro3D::CheckOnMesh2D(const char* who, const MeshField2D& f) const
{
    if (&f.Mesh() != &mesh_->Mesh2D()) {
        throw std::invalid_argument(std::string(kWho) + "::" + who + ": field " + f.VarName() +
                                    " is not on the 2D mesh of the driver");
    }
}

void AtmDynDGMDriverNonhydro3D::SetHydrostaticState(AuxVars& aux)
{
    CheckOnMesh("SetHydrostaticState", {&aux.PRES_hyd, &aux.DENS_hyd, &aux.THERM_hyd, &aux.PRES_hyd_ref});
    comm_hyd_->Put({&aux.PRES_hyd, &aux.DENS_hyd, &aux.THERM_hyd, &aux.PRES_hyd_ref}, 0);
    comm_hyd_->Exchange();
    comm_hyd_->Get({&aux.PRES_hyd, &aux.DENS_hyd, &aux.THERM_hyd, &aux.PRES_hyd_ref}, 0);
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        nonhydro3d::CalcPhydHGrad(DPhydDx_.Local(n), DPhydDy_.Local(n), aux.PRES_hyd.Local(n),
                                  aux.PRES_hyd_ref.Local(n));
    }
    utility::Fence();
    hyd_set_ = true;
}

void AtmDynDGMDriverNonhydro3D::Update(PrgVars& prg, AuxVars& aux, const PhyTends& tp, const MeshField2D& coriolis,
                                       TracerMassFlux* trc_mflx)
{
    CheckOnMesh("Update", {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &prg.THERM, &aux.PRES_hyd, &aux.DENS_hyd,
                           &aux.THERM_hyd, &aux.PRES_hyd_ref, &aux.PRES, &aux.Rtot, &aux.CVtot, &aux.CPtot,
                           &tp.DENS_tp, &tp.MOMX_tp, &tp.MOMY_tp, &tp.MOMZ_tp, &tp.RHOT_tp, &tp.RHOH_p});
    CheckOnMesh2D("Update", coriolis);
    if (trc_mflx != nullptr) {
        CheckOnMesh("Update", {&trc_mflx->DDENS_TRC, &trc_mflx->DDENS0_TRC, &trc_mflx->MFLX_x_tavg,
                               &trc_mflx->MFLX_y_tavg, &trc_mflx->MFLX_z_tavg, &trc_mflx->alph_dens_M_tavg,
                               &trc_mflx->alph_dens_P_tavg});
    }
    if (!hyd_set_) throw std::logic_error(std::string(kWho) + "::Update: call SetHydrostaticState first");

    std::visit(
        [&](const auto* o) {
            using Filter = typename FilterOf<std::decay_t<decltype(*o)>>::type;
            UpdateImpl(*o, std::get_if<Filter>(&filter_), prg, aux, tp, coriolis, trc_mflx);
        },
        op_);
}

template <typename ElemOp, typename Filter>
void AtmDynDGMDriverNonhydro3D::UpdateImpl(const ElemOp& op, const Filter* filter, PrgVars& prg, AuxVars& aux,
                                           const PhyTends& tp, const MeshField2D& coriolis, TracerMassFlux* trc_mflx)
{
    using common::ProfScope;
    // The slots of the halo exchange: the scalars DDENS, THERM, MOMZ, then the
    // horizontal vector (MOMX, MOMY); the same order as kPrgVar*.
    const std::vector<const data::MeshFieldBase*> prg_in = {&prg.DDENS, &prg.THERM, &prg.MOMZ, &prg.MOMX,
                                                             &prg.MOMY};
    const std::vector<data::MeshFieldBase*> prg_out = {&prg.DDENS, &prg.THERM, &prg.MOMZ, &prg.MOMX, &prg.MOMY};
    const std::vector<int> var_ids = {kPrgVarDDENS, kPrgVarTHERM, kPrgVarMOMZ, kPrgVarMOMX, kPrgVarMOMY};
    const int nlocal = mesh_->LocalMeshNum();
    const std::size_t np = static_cast<std::size_t>(mesh_->RefElem3D().Np());

    // The fields of the local mesh n, in the order of var_ids, and the interior.
    const auto prg_views = [&](int n) {
        return std::vector<common::TimeIntRK<2>::FieldView>{
            prg.DDENS.Local(n).DeviceData().val, prg.THERM.Local(n).DeviceData().val,
            prg.MOMZ.Local(n).DeviceData().val, prg.MOMX.Local(n).DeviceData().val,
            prg.MOMY.Local(n).DeviceData().val};
    };
    const auto interior = [&](int n) {
        return common::BoxRange<2>{{0, 0}, {np, static_cast<std::size_t>(mesh_->LocalMesh(n).Ne())}};
    };

    nonhydro3d::RhotHevi* const hevi = ImplicitScheme();
    const bool no_dyn = std::holds_alternative<nonhydro3d::NoDynamics>(scheme_);
    if (hevi != nullptr) {
        ProfScope prof("ATM_DYN_update_pre");
        for (int n = 0; n < nlocal; ++n) {
            const auto q = prg_views(n);
            for (std::size_t v = 0; v < q.size(); ++v) {
                tint_[static_cast<std::size_t>(n)].StoreVar0(q[v], var_ids[v], interior(n));
            }
        }
    }

    if (trc_mflx != nullptr) {
        ProfScope prof("ATM_DYN_update_pre");
        for (int n = 0; n < nlocal; ++n) CopyInterior(trc_mflx->DDENS0_TRC, prg.DDENS, n);
    }

    const auto tend_input = [&](int n) {
        return nonhydro3d::TendInput{
            {prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n), prg.THERM.Local(n)},
            {aux.DENS_hyd.Local(n), aux.PRES_hyd.Local(n), aux.THERM_hyd.Local(n)},
            DPRES_.Local(n),
            DPhydDx_.Local(n),
            DPhydDy_.Local(n),
            aux.Rtot.Local(n),
            aux.CPtot.Local(n),
            coriolis.Local(n),
            {tp.DENS_tp.Local(n), tp.MOMX_tp.Local(n), tp.MOMY_tp.Local(n), tp.MOMZ_tp.Local(n), tp.RHOT_tp.Local(n),
             tp.RHOH_p.Local(n)}};
    };
    for (int s = 0; s < Nstage(); ++s) {
        for (int n = 0; hevi != nullptr && n < nlocal; ++n) {
            auto& tint = tint_[static_cast<std::size_t>(n)];
            const int slot = tint.TendBufIndex(s);
            {
                ProfScope prof("ATM_DYN_cal_vi");
                const nonhydro3d::TendViews dt{tint.TendBufIm(kPrgVarDDENS, slot), tint.TendBufIm(kPrgVarMOMX, slot),
                                               tint.TendBufIm(kPrgVarMOMY, slot), tint.TendBufIm(kPrgVarMOMZ, slot),
                                               tint.TendBufIm(kPrgVarTHERM, slot)};
                const nonhydro3d::PrgViews q0{tint.Var0(kPrgVarDDENS), tint.Var0(kPrgVarMOMX), tint.Var0(kPrgVarMOMY),
                                              tint.Var0(kPrgVarMOMZ), tint.Var0(kPrgVarTHERM)};
                hevi->CalVi(dt, prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n),
                            prg.THERM.Local(n), aux.DENS_hyd.Local(n), aux.PRES_hyd.Local(n), aux.THERM_hyd.Local(n),
                            q0, aux.Rtot.Local(n), aux.CVtot.Local(n), aux.CPtot.Local(n),
                            tint.GetImplicitDiagFac(s));
            }
            {
                ProfScope prof("ATM_DYN_store_impl");
                const auto q = prg_views(n);
                for (std::size_t v = 0; v < q.size(); ++v) tint.StoreImplicit(s, q[v], var_ids[v], interior(n));
            }
        }
        {
            ProfScope prof("ATM_DYN_exchange_prgv");
            comm_prg_->Put(prg_in, 0);
            comm_prg_->Exchange();
            comm_prg_->Get(prg_out, 0);
        }
        {
            ProfScope prof("ATM_DYN_cal_pres");
            nonhydro3d::CalcPressure(aux.PRES, DPRES_, prg.DDENS, prg.MOMX, prg.MOMY, prg.MOMZ, prg.THERM,
                                     aux.PRES_hyd, aux.DENS_hyd, aux.THERM_hyd, aux.Rtot, aux.CVtot, aux.CPtot,
                                     false);
        }
        {
            ProfScope prof("ATM_DYN_exchange_prgv");
            comm_dpres_->Put({&DPRES_}, 0);
            comm_dpres_->Exchange();
            comm_dpres_->Get({&DPRES_}, 0);
        }
        for (int n = 0; n < nlocal; ++n) {
            ProfScope prof("ATM_DYN_applyBC_prgv");
            bnd_.ApplyBCPrgVars(n, prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n));
        }
        for (int n = 0; n < nlocal; ++n) {
            auto& tint = tint_[static_cast<std::size_t>(n)];
            const int slot = tint.TendBufIndex(s);
            {
                ProfScope prof("ATM_DYN_update_caltend_ex");
                const nonhydro3d::TendViews dt{tint.TendBufEx(kPrgVarDDENS, slot), tint.TendBufEx(kPrgVarMOMX, slot),
                                               tint.TendBufEx(kPrgVarMOMY, slot), tint.TendBufEx(kPrgVarMOMZ, slot),
                                               tint.TendBufEx(kPrgVarTHERM, slot)};
                std::visit(
                    [&](auto& scheme) {
                        if constexpr (std::is_same_v<std::decay_t<decltype(scheme)>, nonhydro3d::NoDynamics>) {
                            scheme.CalTend(dt, prg.THERM.Local(n), DPRES_.Local(n), aux.PRES_hyd.Local(n),
                                           aux.THERM_hyd.Local(n), aux.Rtot.Local(n), aux.CPtot.Local(n),
                                           tp.DENS_tp.Local(n), tp.MOMX_tp.Local(n), tp.MOMY_tp.Local(n),
                                           tp.MOMZ_tp.Local(n), tp.RHOT_tp.Local(n), tp.RHOH_p.Local(n));
                        } else if constexpr (!std::is_same_v<std::decay_t<decltype(scheme)>, nonhydro3d::RhotHevi>) {
                            scheme.CalTend(dt, tend_input(n), op);
                        } else {
                            scheme.CalTend(dt, prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n),
                                           prg.MOMZ.Local(n), prg.THERM.Local(n), DPRES_.Local(n), aux.DENS_hyd.Local(n),
                                           aux.PRES_hyd.Local(n), aux.THERM_hyd.Local(n), coriolis.Local(n),
                                           aux.Rtot.Local(n), aux.CPtot.Local(n), DPhydDx_.Local(n), DPhydDy_.Local(n),
                                           tp.DENS_tp.Local(n), tp.MOMX_tp.Local(n), tp.MOMY_tp.Local(n),
                                           tp.MOMZ_tp.Local(n), tp.RHOT_tp.Local(n), tp.RHOH_p.Local(n), op);
                        }
                    },
                    scheme_);
            }
            if (sponge_) {
                ProfScope prof("ATM_DYN_caltend_sponge");
                sponge_->AddTend(n, tint.TendBufEx(kPrgVarMOMX, slot), tint.TendBufEx(kPrgVarMOMY, slot),
                                 tint.TendBufEx(kPrgVarMOMZ, slot), prg.MOMX.Local(n), prg.MOMY.Local(n),
                                 prg.MOMZ.Local(n));
            }
            if (trc_mflx != nullptr && !no_dyn) {
                ProfScope prof("ATM_DYN_tavg_mflx");
                trcadvect3d::SaveMassFlux(
                    trc_mflx->MFLX_x_tavg.Local(n), trc_mflx->MFLX_y_tavg.Local(n), trc_mflx->MFLX_z_tavg.Local(n),
                    trc_mflx->alph_dens_M_tavg.Local(n).DeviceData().face_val,
                    trc_mflx->alph_dens_P_tavg.Local(n).DeviceData().face_val,
                    alph_vi_ ? alph_vi_->Local(n).DeviceData().face_val : trcadvect3d::BndView(), prg.DDENS.Local(n),
                    prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n), DPRES_.Local(n), aux.DENS_hyd.Local(n),
                    aux.PRES_hyd.Local(n), s, tint.CoefBEx(s), hevi != nullptr ? tint.CoefBIm(s) : tint.CoefBEx(s),
                    hevi != nullptr);
            }
            {
                ProfScope prof("ATM_DYN_update_advance");
                tint.AdvanceVarlist(s, prg_views(n), var_ids, interior(n));
            }
        }
    }
    utility::Fence();
    if (hevi != nullptr) hevi->Release();

    if (trc_mflx != nullptr) {
        ProfScope prof("ATM_DYN_update_post");
        for (int n = 0; n < nlocal; ++n) CopyInterior(trc_mflx->DDENS_TRC, prg.DDENS, n);
        utility::Fence();
    }

    if (filter != nullptr) {
        for (int n = 0; n < nlocal; ++n) {
            ProfScope prof("ATM_DYN_update_modalfilter");
            filter_apply_.Apply(prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n),
                                prg.THERM.Local(n), *filter, true);
        }
    }

    {
        ProfScope prof("ATM_DYN_update_post");
        nonhydro3d::CalcPressure(aux.PRES, DPRES_, prg.DDENS, prg.MOMX, prg.MOMY, prg.MOMZ, prg.THERM, aux.PRES_hyd,
                                 aux.DENS_hyd, aux.THERM_hyd, aux.Rtot, aux.CVtot, aux.CPtot, false);
    }
    utility::Fence();
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
