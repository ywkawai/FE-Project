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

namespace {

using common::ProfScope;

[[noreturn]] void Invalid(const std::string& msg)
{
    throw std::invalid_argument("AtmPhyTbDGMDriver: " + msg);
}

void Exchange(data::MeshFieldCommBase& comm, const std::vector<data::MeshFieldBase*>& f)
{
    comm.Put(std::vector<const data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(f, 0);
}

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
    if (proc.comm == MPI_COMM_NULL || proc.nprocs != mesh.PrcNum() || proc.myrank != mesh.PrcMyrank()) {
        Invalid("the process context does not match the mesh (nprocs, myrank)");
    }
    const auto& elem = mesh.RefElem3D();
    const std::size_t np = static_cast<std::size_t>(elem.Np());
    std::visit(
        [&](const auto* o) {
            if (o == nullptr) Invalid("the element operation is null");
            const auto d = o->DeviceOp();
            if (d.Np() != np || d.NfpTot() != static_cast<std::size_t>(elem.NfpTot())) {
                Invalid("the element operation does not match the element");
            }
            if (!params.modal_filter_flag) return;
            using TP = element::ElementOperationTensorProd3D;
            if constexpr (std::is_same_v<std::decay_t<decltype(*o)>, TP>) {
                filter_.emplace<element::ModalFilter3DTensorProd>(elem, params.mf_h, params.mf_v);
            } else {
                filter_.emplace<element::ModalFilter3DGeneral>(elem, params.mf_h, params.mf_v);
            }
        },
        op_);
    if (params.modal_filter_flag) {
        std::size_t ne_max = 0;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            ne_max = std::max(ne_max, static_cast<std::size_t>(mesh.LocalMesh(n).Ne()));
        }
        filter_out_ = utility::DualArray<Real>(np * ne_max);
        filter_work_ = utility::DualArray<Real>(np * ne_max);
    }

    // Halo exchange (collective; the same order on every process).
    comm_aux_ = make_comm(kTbAuxScalarNum, kTbAuxHVecNum, kTbAuxHTensorNum);
    if (tracers_.empty()) return;
    dfq_.reserve(3);
    grad_dens_.reserve(3);
    for (const char* d : {"1", "2", "3"}) {
        dfq_.emplace_back(std::string("DFQ") + d, "m2/s.kg/kg.m-1", mesh);
        grad_dens_.emplace_back(std::string("Grad_DENS") + d, "kg/m4", mesh);
    }
    comm_dfq_ = make_comm(1, 1, 0);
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
    const int nlocal = mesh_->LocalMeshNum();
    const auto* const global = std::get_if<AtmPhyTbDgmGlobalSmg>(&scheme_);
    for (int n = 0; n < nlocal; ++n) {
        {
            ProfScope prof("ATM_PHY_TB_bnd", 2);
            bnd_->ApplyBCGradTbVars(n, in.prg.DDENS.Local(n), in.prg.MOMX.Local(n), in.prg.MOMY.Local(n),
                                    in.prg.MOMZ.Local(n), in.PT.Local(n), in.PRES.Local(n), in.DENS_hyd.Local(n),
                                    in.Rtot.Local(n), in.CPtot.Local(n));
        }
        ProfScope prof("ATM_PHY_TB_cal_grad", 2);
        common_.CalGrad(op, n, tb, in, global != nullptr);
        std::visit([&](const auto& s) { s.CalStressFlux(common_, n, tb, in); }, scheme_);
    }
    {
        ProfScope prof("ATM_PHY_TB_exchange_prgv", 2);
        Exchange(*comm_aux_, {tb.aux.begin(), tb.aux.end()});
    }
    if (filter_.index() != 0) {
        ProfScope prof("ATM_PHY_TB_filter_NU_KH", 2);
        ApplyModalFilter(*tb.diag[kNu]);
        ApplyModalFilter(*tb.diag[kKh]);
    }

    const auto& a = tb.aux;
    for (int n = 0; n < nlocal; ++n) {
        {
            ProfScope prof("ATM_PHY_TB_bnd", 2);
            const auto l = [&](TbAux i) { return &a[i]->Local(n); };
            bnd_->ApplyBCGradTbStress(
                n, {l(kT11), l(kT12), l(kT13), l(kT21), l(kT22), l(kT23), l(kT31), l(kT32), l(kT33)},
                {l(kDF1), l(kDF2), l(kDF3)});
        }
        ProfScope prof("ATM_PHY_TB_cal_tend", 2);
        const std::array<MeshField3D*, kTbTendNum1> t = {tend[kMOMX_t], tend[kMOMY_t], tend[kMOMZ_t], tend[kRHOT_t]};
        if (global) {
            global->CalTend(common_, op, n, t, tb, in);
        } else {
            common_.CalTend(op, n, t, tb, in);
        }
        utility::Fence();
    }

    bool first = true;
    for (std::size_t iq = 0; iq < tracers_.size(); ++iq) {
        if (!tracers_[iq].advc) continue;
        const std::array<MeshField3D*, 3> dfq = {&dfq_[0], &dfq_[1], &dfq_[2]};
        const std::array<MeshField3D*, 3> grad_dens = {&grad_dens_[0], &grad_dens_[1], &grad_dens_[2]};
        {
            ProfScope prof("ATM_PHY_TB_cal_grad_qtrc", 2);
            for (int n = 0; n < nlocal; ++n) {
                if (first) common_.CalGradDens(op, n, grad_dens, in);
                common_.CalGradQtrc(op, n, dfq, grad_dens, *tb.diag[kKh], *qtrc[iq], in);
                if (global) global->RaiseIndex(n, dfq);
            }
            utility::Fence();
        }
        first = false;
        {
            ProfScope prof("ATM_PHY_TB_exchange_prgv", 2);
            Exchange(*comm_dfq_, {dfq[2], dfq[0], dfq[1]});
        }
        ProfScope prof("ATM_PHY_TB_cal_tend_qtrc", 2);
        for (int n = 0; n < nlocal; ++n) {
            MeshField3D& t = *tend[kTbTendNum1 + iq];
            if (global) {
                global->CalTendQtrc(common_, op, n, t, dfq, in);
            } else {
                common_.CalTendQtrc(op, n, t, dfq, in);
            }
        }
        utility::Fence();
    }
}

void AtmPhyTbDGMDriver::ApplyModalFilter(MeshField3D& f)
{
    const std::size_t np = static_cast<std::size_t>(mesh_->RefElem3D().Np());
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const std::size_t ne = static_cast<std::size_t>(mesh_->LocalMesh(n).Ne());
        if (ne == 0) continue;
        Real* const v = f.Local(n).DeviceData().val.data();
        const auto out = utility::DeviceView<Real, 2>(filter_out_.DeviceView().data(), np, ne);
        const auto work = utility::DeviceView<Real, 2>(filter_work_.DeviceView().data(), np, ne);
        std::visit(
            [&](const auto& filter) {
                if constexpr (!std::is_same_v<std::decay_t<decltype(filter)>, std::monostate>) {
                    element::ApplyModalFilter(filter.DeviceOp(), utility::DeviceView<const Real, 2>(v, np, ne), out,
                                              work);
                }
            },
            filter_);
        const Real* const o = out.data();
        utility::ParallelFor(np * ne, [=](std::size_t i) { v[i] = o[i]; });
    }
    utility::Fence();
}

}  // namespace turbulence
}  // namespace FElib
