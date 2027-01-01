#include "scale_atm_phy_tb_dgm_driver.hpp"

#include <algorithm>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "common/scale_prof.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace turbulence {

using common::ProfScope;
using fluid_dyn_solver::ExchangeHalo;
using std::size_t;

namespace {

[[noreturn]] void Invalid(const std::string& msg)
{
    throw std::invalid_argument("AtmPhyTbDGMDriver: " + msg);
}

Vec3Fields ToVec3Fields(std::vector<MeshField3D>& f) { return {&f[0], &f[1], &f[2]}; }

}  // namespace

AtmPhyTbDGMDriver::AtmPhyTbDGMDriver(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh,
                                     fluid_dyn_solver::ElemOpRef op, const fluid_dyn_solver::AtmDynBnd& bnd,
                                     const DriverTbParams& params,
                                     const std::vector<fluid_dyn_solver::TracerSpec>& tracers)
    : AtmPhyTbDGMDriver(proc, mesh, op, bnd, params, tracers, MakeScheme(params, mesh), [&](int ns, int nhv, int nht) {
          return std::make_unique<data::MeshFieldCommCubeDom3D>(proc.comm, ns, nhv, nht, mesh);
      })
{
}

AtmPhyTbDGMDriver::AtmPhyTbDGMDriver(const common::ProcContext& proc, const mesh::MeshCubedSphereDom3D& mesh,
                                     fluid_dyn_solver::ElemOpRef op, const fluid_dyn_solver::AtmDynBnd& bnd,
                                     const DriverTbParams& params,
                                     const std::vector<fluid_dyn_solver::TracerSpec>& tracers)
    : AtmPhyTbDGMDriver(proc, mesh, op, bnd, params, tracers, MakeScheme(params, mesh), [&](int ns, int nhv, int nht) {
          return std::make_unique<data::MeshFieldCommCubedSphereDom3D>(proc.comm, ns, nhv, nht, mesh);
      })
{
}

AtmPhyTbDGMDriver::Scheme AtmPhyTbDGMDriver::MakeScheme(const DriverTbParams& params, const mesh::MeshCubeDom3D& mesh)
{
    if (params.tb_type == "DNS") return AtmPhyTbDgmDns(params.dns);
    if (params.tb_type == "SMAGORINSKY") return AtmPhyTbDgmSmg(mesh, params.smg);
    Invalid("TB_TYPE " + params.tb_type + " is not supported on the regional domain (only DNS and SMAGORINSKY)");
}

AtmPhyTbDGMDriver::Scheme AtmPhyTbDGMDriver::MakeScheme(const DriverTbParams& params,
                                                        const mesh::MeshCubedSphereDom3D& mesh)
{
    if (params.tb_type == "SMAGORINSKY_GLOBAL") return AtmPhyTbDgmGlobalSmg(mesh, params.smg);
    Invalid("TB_TYPE " + params.tb_type + " is not supported on the global domain (only SMAGORINSKY_GLOBAL)");
}

AtmPhyTbDGMDriver::AtmPhyTbDGMDriver(const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                                     fluid_dyn_solver::ElemOpRef op, const fluid_dyn_solver::AtmDynBnd& bnd,
                                     const DriverTbParams& params,
                                     const std::vector<fluid_dyn_solver::TracerSpec>& tracers, Scheme scheme,
                                     const CommFactory& make_comm)
    : mesh_(&mesh), op_(op), bnd_(&bnd), tracers_(tracers), common_(mesh, bnd), scheme_(std::move(scheme))
{
    fluid_dyn_solver::CheckDriverArgs("AtmPhyTbDGMDriver", proc, mesh, op);
    if (params.modal_filter_flag) {
        fluid_dyn_solver::SetupModalFilter(modal_filter_, op, mesh, params.mf_h, params.mf_v);
        int Ne_max = 0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) Ne_max = std::max(Ne_max, mesh.LocalMesh(n).Ne());
        const size_t Np = mesh.RefElem3D().Np();
        filter_out_ = utility::DualArray<Real>(Np * Ne_max);
        filter_work_ = utility::DualArray<Real>(Np * Ne_max);
    }

    // Halo exchange (collective; the same order on every process).
    comm_aux_ = make_comm(kTbAuxScalarNum, kTbAuxHVecNum, kTbAuxHTensorNum);
    if (tracers_.empty()) return;
    DFQ_.reserve(3);
    grad_dens_.reserve(3);
    for (const char* d : {"1", "2", "3"}) {
        DFQ_.emplace_back(std::string("DFQ") + d, "m2/s.kg/kg.m-1", mesh);
        grad_dens_.emplace_back(std::string("Grad_DENS") + d, "kg/m4", mesh);
    }
    comm_DFQ_ = make_comm(1, 1, 0);
}

AtmPhyTbDGMDriver::~AtmPhyTbDGMDriver() = default;

void AtmPhyTbDGMDriver::CalcTendency(const std::vector<MeshField3D*>& tend, TbVars& tb, const TbInput& in,
                                     const std::vector<MeshField3D*>& qtrc)
{
    if (qtrc.size() != tracers_.size() || tend.size() != kTbTendNum1 + tracers_.size()) {
        Invalid("the number of the tracers or the tendencies does not match");
    }
    std::vector<const MeshField3D*> all = {&in.prg.DDENS, &in.prg.MOMX, &in.prg.MOMY, &in.prg.MOMZ, &in.PT,
                                           &in.PRES,      &in.DENS_hyd, &in.Rtot,     &in.CPtot};
    all.insert(all.end(), tend.begin(), tend.end());
    all.insert(all.end(), tb.aux.begin(), tb.aux.end());
    all.insert(all.end(), tb.diag.begin(), tb.diag.end());
    all.insert(all.end(), qtrc.begin(), qtrc.end());
    for (const auto* f : all) {
        if (f == nullptr || &f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
    std::visit([&](const auto* o) { CalcTendencyImpl(*o, tend, tb, in, qtrc); }, op_);
    utility::Fence();
}

template <typename ElemOp>
void AtmPhyTbDGMDriver::CalcTendencyImpl(const ElemOp& op, const std::vector<MeshField3D*>& tend, TbVars& tb,
                                         const TbInput& in, const std::vector<MeshField3D*>& qtrc)
{
    CalcStressFlux(op, tb, in);
    {
        ProfScope prof("ATM_PHY_TB_exchange_prgv", 2);
        ExchangeHalo(*comm_aux_, {tb.aux.begin(), tb.aux.end()});
    }
    if (!std::holds_alternative<std::monostate>(modal_filter_)) {
        ProfScope prof("ATM_PHY_TB_filter_NU_KH", 2);
        ApplyModalFilter(*tb.diag[kNu]);
        ApplyModalFilter(*tb.diag[kKh]);
    }
    CalcMomentumHeatTend(op, {tend[kMOMX_t], tend[kMOMY_t], tend[kMOMZ_t], tend[kRHOT_t]}, tb, in);

    bool first = true;
    for (size_t iq = 0; iq < tracers_.size(); ++iq) {
        if (!tracers_[iq].advc) continue;
        CalcTracerTend(op, *tend[kTbTendNum1 + iq], *qtrc[iq], *tb.diag[kKh], in, first);
        first = false;
    }
}

template <typename ElemOp>
void AtmPhyTbDGMDriver::CalcStressFlux(const ElemOp& op, TbVars& tb, const TbInput& in)
{
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        {
            ProfScope prof("ATM_PHY_TB_bnd", 2);
            bnd_->ApplyBCGradTbVars(
                n, {in.prg.DDENS.Local(n), in.prg.MOMX.Local(n), in.prg.MOMY.Local(n), in.prg.MOMZ.Local(n),
                    in.PT.Local(n), in.PRES.Local(n), in.DENS_hyd.Local(n), in.Rtot.Local(n), in.CPtot.Local(n)});
        }
        ProfScope prof("ATM_PHY_TB_cal_grad", 2);
        const bool mirror_momz = GlobalScheme() != nullptr;
        common_.CalGrad(op, n, tb, in, mirror_momz);
        std::visit([&](const auto& scheme) { scheme.CalStressFlux(n, tb, in); }, scheme_);
    }
}

template <typename ElemOp>
void AtmPhyTbDGMDriver::CalcMomentumHeatTend(const ElemOp& op, const TendFields& tend, TbVars& tb, const TbInput& in)
{
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        {
            ProfScope prof("ATM_PHY_TB_bnd", 2);
            const auto aux = [&](TbAux i) { return &tb.aux[i]->Local(n); };
            bnd_->ApplyBCGradTbStress(n,
                                      {aux(kT11), aux(kT12), aux(kT13), aux(kT21), aux(kT22), aux(kT23), aux(kT31),
                                       aux(kT32), aux(kT33)},
                                      {aux(kDF1), aux(kDF2), aux(kDF3)});
        }
        ProfScope prof("ATM_PHY_TB_cal_tend", 2);
        if (const auto* global = GlobalScheme()) {
            global->CalTend(common_, op, n, tend, tb, in);
        } else {
            common_.CalTend(op, n, tend, tb, in);
        }
        utility::Fence();
    }
}

template <typename ElemOp>
void AtmPhyTbDGMDriver::CalcTracerTend(const ElemOp& op, MeshField3D& RHOQ_t, const MeshField3D& QTRC,
                                       const MeshField3D& Kh, const TbInput& in, bool calc_grad_dens)
{
    const auto* const global = GlobalScheme();
    const Vec3Fields DFQ = ToVec3Fields(DFQ_), grad_dens = ToVec3Fields(grad_dens_);
    {
        ProfScope prof("ATM_PHY_TB_cal_grad_qtrc", 2);
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            if (calc_grad_dens) common_.CalGradDens(op, n, grad_dens, in);
            common_.CalGradQtrc(op, n, DFQ, grad_dens, Kh, QTRC, in);
            if (global) global->RaiseIndex(n, DFQ);
        }
        utility::Fence();
    }
    {
        ProfScope prof("ATM_PHY_TB_exchange_prgv", 2);
        ExchangeHalo(*comm_DFQ_, {DFQ[2], DFQ[0], DFQ[1]});  // the scalar first, then the horizontal vector
    }
    ProfScope prof("ATM_PHY_TB_cal_tend_qtrc", 2);
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        if (global) {
            global->CalTendQtrc(common_, op, n, RHOQ_t, DFQ, in);
        } else {
            common_.CalTendQtrc(op, n, RHOQ_t, DFQ, in);
        }
    }
    utility::Fence();
}

void AtmPhyTbDGMDriver::ApplyModalFilter(MeshField3D& f)
{
    const size_t Np = mesh_->RefElem3D().Np();
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t Ne = mesh_->LocalMesh(n).Ne();
        if (Ne == 0) continue;
        Real* const var = f.Local(n).DeviceVal().data();
        const utility::DeviceView<const Real, 2> var_view(var, Np, Ne);
        const utility::DeviceView<Real, 2> out(filter_out_.DeviceData(), Np, Ne);
        const utility::DeviceView<Real, 2> work(filter_work_.DeviceData(), Np, Ne);
        std::visit(
            [&](const auto& filter) {
                if constexpr (!std::is_same_v<std::decay_t<decltype(filter)>, std::monostate>) {
                    element::ApplyModalFilter(filter.DeviceOp(), var_view, out, work);
                }
            },
            modal_filter_);
        utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) { var[p + Np * ke] = out(p, ke); });
    }
    utility::Fence();
}

}  // namespace turbulence
}  // namespace FElib
