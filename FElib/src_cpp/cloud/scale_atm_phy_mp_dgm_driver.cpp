#include "cloud/scale_atm_phy_mp_dgm_driver.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "cloud/scale_atm_phy_cloud_dgm_kernel.hpp"
#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using kernel::AtmosViews;
using kernel::NodeNum;
using kernel::PrecipStateViews;
using kernel::PrecipTend;
using kernel::Val;
using std::size_t;

namespace {

const std::string kCaller = "AtmPhyMpDGMDriver";

void CheckParams(const DriverMpParams& params)
{
    const auto require = [](bool ok, const char* msg) {
        if (!ok) throw std::invalid_argument(kCaller + ": " + msg);
    };
    require(params.nstep_sedimentation >= 1, "the number of the steps of the sedimentation must be positive");
    require(params.dtsec > 0.0, "the time step must be positive");
    require(params.tracers.nwaters >= 1, "the tracers are not registered");
}

}  // namespace

AtmPhyMpDGMDriver::SchemeWork::SchemeWork(MpType type, int Np, int Ne, int tracer_num)
    : DENS(size_t(Np) * Ne),
      TEMP(DENS.size()),
      CPtot(DENS.size()),
      CVtot(DENS.size()),
      RHOE_t(DENS.size()),
      QTRC(DENS.size() * tracer_num)
{
    if (type != MpType::kTomita08) return;
    CCN = utility::DualArray<Real>(DENS.size());
    RHOQ = utility::DualArray<Real>(DENS.size() * (tracer_num - 1));
    vterm = utility::DualArray<Real>(RHOQ.size());
    Real* const ccn = CCN.DeviceData();
    const Real UNDEF = common::Const().UNDEF;  // no coupling with the aerosols
    utility::ParallelFor(CCN.size(), [=](size_t i) { ccn[i] = UNDEF; });
    utility::Fence();
}

AtmPhyMpDGMDriver::AtmPhyMpDGMDriver(const mesh::MeshBase3D& mesh, const DriverMpParams& params)
    : mesh_(&mesh),
      params_(params),
      sedimentation_(mesh, params.hydro, params.tracers.nwaters, params.tracers.nices),
      state_("MP_", mesh),
      FLX_hydro_("MP_FLX_hydro", "kg/m2/s", mesh)
{
    CheckParams(params);
    const int Np = mesh.RefElem3D().Np(), QA = params.tracers.Num();
    for (int iq = 1; iq < QA; ++iq) {
        RHOQ_.emplace_back("MP_RHOQ", "kg/m3", mesh);
        vterm_.emplace_back("MP_VTERM", "m/s", mesh);
    }
    int Ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const int Ne = mesh.LocalMesh(n).Ne();
        work_.emplace_back(params.type, Np, Ne, QA);
        Ne_max = std::max(Ne_max, Ne);
    }
    MpSetup(params.type, Np, Ne_max, 1);
}

void AtmPhyMpDGMDriver::CalcTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in)
{
    kernel::CheckDriverFields(kCaller, *mesh_, params_.tracers.Num(), tend, sflx, in);
    kernel::SetZero(sflx, *mesh_);
    CalcSchemeTendency(tend, in);
    if (params_.do_precipitation) {
        AddPrecipitationTendency(tend, sflx, in);
    } else {
        for (MeshField3D* f : {&tend.DENS_t, &tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t}) kernel::SetZero(*f);
    }
    utility::Fence();
}

// ---------------------------------------------------------------------------
// The phase changes
// ---------------------------------------------------------------------------

void AtmPhyMpDGMDriver::CalcSchemeTendency(const CloudTends& tend, const CloudInput& in)
{
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        SetSchemeState(in, n);
        utility::Fence();
        RunScheme(tend, in, n);
        if (params_.type == MpType::kKessler) {
            CalcLimitedRHOQTendency(tend, in, n);
        } else {
            CalcRHOQTendency(tend, in, n);
        }
        CalcHeating(tend, in, n);
    }
}

void AtmPhyMpDGMDriver::SetSchemeState(const CloudInput& in, int n)
{
    const SchemeWork& w = work_[n];
    const size_t len = NodeNum(*mesh_, n);
    const AtmosViews atm = kernel::GetAtmosViews(in, n);
    Real *const DENS = w.DENS.DeviceData(), *const TEMP = w.TEMP.DeviceData();
    Real *const CPtot = w.CPtot.DeviceData(), *const CVtot = w.CVtot.DeviceData();
    utility::ParallelFor(len, [=](size_t i) {
        DENS[i] = atm.DENS(i);
        TEMP[i] = atm.TEMP(i);
        CPtot[i] = atm.CPtot[i];
        CVtot[i] = atm.CVtot[i];
    });
    for (size_t iq = 0; iq < in.Q.size(); ++iq) {
        const Real* const Q = Val(*in.Q[iq], n);
        Real* const QTRC = w.QTRC.DeviceData() + len * iq;
        utility::ParallelFor(len, [=](size_t i) { QTRC[i] = Q[i]; });
    }
}

void AtmPhyMpDGMDriver::RunScheme(const CloudTends& tend, const CloudInput& in, int n)
{
    const SchemeWork& w = work_[n];
    // The scheme finds the device copies of these host addresses. The interior is at the beginning of the fields.
    const MpAdjustmentArrays arrays{w.DENS.HostData(),
                                    in.PRES.Local(n).val().data(),
                                    w.CCN.HostData(),
                                    w.TEMP.HostData(),
                                    w.QTRC.HostData(),
                                    w.CPtot.HostData(),
                                    w.CVtot.HostData(),
                                    w.RHOE_t.HostData(),
                                    tend.EVAPORATE.Local(n).val().data()};
    MpAdjustment(params_.type, mesh_->RefElem3D().Np(), mesh_->LocalMesh(n).Ne(), 1, params_.tracers.Num(),
                 params_.dtsec, arrays);
}

void AtmPhyMpDGMDriver::CalcRHOQTendency(const CloudTends& tend, const CloudInput& in, int n)
{
    const SchemeWork& w = work_[n];
    const size_t len = NodeNum(*mesh_, n);
    const Real rdt = 1.0 / params_.dtsec;
    const Real* const DENS = w.DENS.DeviceData();
    for (size_t iq = 0; iq < in.Q.size(); ++iq) {
        const Real *const Q = Val(*in.Q[iq], n), *const Q1 = w.QTRC.DeviceData() + len * iq;
        Real* const RHOQ_t = Val(*tend.RHOQ_t[iq], n);
        utility::ParallelFor(len, [=](size_t i) { RHOQ_t[i] = (Q1[i] - Q[i]) * DENS[i] * rdt; });
    }
}

void AtmPhyMpDGMDriver::CalcLimitedRHOQTendency(const CloudTends& tend, const CloudInput& in, int n)
{
    const SchemeWork& w = work_[n];
    const size_t len = NodeNum(*mesh_, n);
    const Real rdt = 1.0 / params_.dtsec, LHV = params_.hydro.LHV;
    const Real* const DENS = w.DENS.DeviceData();
    Real *const RHOQV_t = Val(*tend.RHOQ_t[0], n), *const RHOE_t = w.RHOE_t.DeviceData();
    utility::ParallelFor(len, [=](size_t i) { RHOQV_t[i] = 0.0; });
    for (size_t iq = 1; iq < in.Q.size(); ++iq) {
        const Real *const Q = Val(*in.Q[iq], n), *const Q1 = w.QTRC.DeviceData() + len * iq;
        Real* const RHOQ_t = Val(*tend.RHOQ_t[iq], n);
        utility::ParallelFor(len, [=](size_t i) {
            const Real RHOQ_t_tmp = (Q1[i] - Q[i]) * DENS[i] * rdt;
            const Real RHOQ_t_cor = std::max(RHOQ_t_tmp, -DENS[i] * Q[i] * rdt);
            RHOQV_t[i] -= RHOQ_t_cor;
            RHOE_t[i] += LHV * (RHOQ_t_cor - RHOQ_t_tmp);
            RHOQ_t[i] = RHOQ_t_cor;
        });
    }
}

void AtmPhyMpDGMDriver::CalcHeating(const CloudTends& tend, const CloudInput& in, int n)
{
    const SchemeWork& w = work_[n];
    const Real rdt = 1.0 / params_.dtsec, RPRE00 = 1.0 / common::Const().PRE00;
    const AtmosViews atm = kernel::GetAtmosViews(in, n);
    const Real *const CPtot1 = w.CPtot.DeviceData(), *const CVtot1 = w.CVtot.DeviceData();
    const Real* const RHOE_t = w.RHOE_t.DeviceData();
    Real* const RHOH = Val(tend.RHOH, n);
    utility::ParallelFor(NodeNum(*mesh_, n), [=](size_t i) {
        const Real CP_t = (CPtot1[i] - atm.CPtot[i]) * rdt, CV_t = (CVtot1[i] - atm.CVtot[i]) * rdt;
        RHOH[i] = atm.CalcRHOH(i, RHOE_t[i], CP_t, CV_t, RPRE00);
    });
}

// ---------------------------------------------------------------------------
// The precipitation
// ---------------------------------------------------------------------------

void AtmPhyMpDGMDriver::AddPrecipitationTendency(const CloudTends& tend, const CloudSfcFluxes& sflx,
                                                 const CloudInput& in)
{
    SetPrecipState(tend, in);
    CalcTerminalVelocity(in);
    AdvanceSedimentation(sflx);

    const Real dt = params_.dtsec, rdt = 1.0 / dt, RPRE00 = 1.0 / common::Const().PRE00, LHF = params_.hydro.LHF;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = NodeNum(*mesh_, n), Nfp_v = mesh_->RefElem3D().Nfp_v();
        const AtmosViews atm = kernel::GetAtmosViews(in, n);
        for (size_t iq = 0; iq < RHOQ_.size(); ++iq) {
            const Real *const Q = Val(*in.Q[iq + 1], n), *const RHOQ = Val(RHOQ_[iq], n);
            Real* const RHOQ_t = Val(*tend.RHOQ_t[iq + 1], n);
            utility::ParallelFor(len, [=](size_t i) {
                const Real RHOQ_before = atm.DENS(i) * Q[i] + RHOQ_t[i] * dt;
                RHOQ_t[i] += (RHOQ[i] - RHOQ_before) * rdt;
            });
        }
        const PrecipTend precip{atm, kernel::GetPrecipStateViews(state_, n), Val(tend.DENS_t, n), Val(tend.RHOH, n),
                                rdt, RPRE00};
        utility::ParallelFor(len, [=](size_t i) { precip.Calc(i); });

        const Real* const SFLX_snow = Val(sflx.SNOW, n);
        Real* const SFLX_ENGI = Val(sflx.ENGI, n);
        utility::ParallelFor(Nfp_v * mesh_->LocalMesh(n).Ne2D(),
                             [=](size_t i) { SFLX_ENGI[i] -= SFLX_snow[i] * LHF; });
    }
    sedimentation_.CalcMomentumTendency({tend.MOMX_t, tend.MOMY_t, tend.MOMZ_t}, {in.MOMX, in.MOMY, in.MOMZ},
                                        state_.DENS, FLX_hydro_);
}

//! The state after the phase changes, but with the density, the temperature and the specific heats before them.
void AtmPhyMpDGMDriver::SetPrecipState(const CloudTends& tend, const CloudInput& in)
{
    const Real dt = params_.dtsec;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = NodeNum(*mesh_, n);
        const AtmosViews atm = kernel::GetAtmosViews(in, n);
        const PrecipStateViews state = kernel::GetPrecipStateViews(state_, n);
        Real* const FLX_hydro = Val(FLX_hydro_, n);
        utility::ParallelFor(len, [=](size_t i) {
            state.Init(i, atm);
            FLX_hydro[i] = 0.0;
        });
        for (size_t iq = 0; iq < RHOQ_.size(); ++iq) {
            const Real *const Q = Val(*in.Q[iq + 1], n), *const RHOQ_t = Val(*tend.RHOQ_t[iq + 1], n);
            Real* const RHOQ = Val(RHOQ_[iq], n);
            utility::ParallelFor(len, [=](size_t i) { RHOQ[i] = state.DENS[i] * Q[i] + RHOQ_t[i] * dt; });
        }
    }
}

void AtmPhyMpDGMDriver::CalcTerminalVelocity(const CloudInput& in)
{
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        if (params_.type == MpType::kKessler) {
            CalcTerminalVelocityKessler(in, n);
        } else {
            CalcTerminalVelocityTomita08(n);
        }
    }
}

void AtmPhyMpDGMDriver::CalcTerminalVelocityKessler(const CloudInput& in, int n)
{
    const auto& elem = mesh_->RefElem3D();
    const auto& lmesh = mesh_->LocalMesh(n);
    const auto host = [n](auto& f) { return f.Local(n).val().data(); };
    utility::Fence();
    MpKesslerTerminalVelocity(elem.Nfp_v(), elem.Nnode_v(), lmesh.Ne2D(), lmesh.NeZ(),
                              {host(state_.DENS), host(in.DENS_hyd), host(RHOQ_[0]), host(RHOQ_[1]), host(vterm_[0]),
                               host(vterm_[1])});
}

void AtmPhyMpDGMDriver::CalcTerminalVelocityTomita08(int n)
{
    const SchemeWork& w = work_[n];
    const size_t Np = mesh_->RefElem3D().Np(), Ne = mesh_->LocalMesh(n).Ne(), QHA = RHOQ_.size();
    Real *const RHOQ_work = w.RHOQ.DeviceData(), *const vterm_work = w.vterm.DeviceData();
    for (size_t iq = 0; iq < QHA; ++iq) {
        const Real* const RHOQ = Val(RHOQ_[iq], n);
        utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
            RHOQ_work[p + Np * (iq + QHA * ke)] = RHOQ[p + Np * ke];
        });
    }
    utility::Fence();
    MpTerminalVelocity(params_.type, Np, Ne, QHA, state_.DENS.Local(n).val().data(), state_.TEMP.Local(n).val().data(),
                       w.RHOQ.HostData(), w.vterm.HostData());
    for (size_t iq = 0; iq < QHA; ++iq) {
        Real* const vterm = Val(vterm_[iq], n);
        utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
            vterm[p + Np * ke] = vterm_work[p + Np * (iq + QHA * ke)];
        });
    }
}

void AtmPhyMpDGMDriver::AdvanceSedimentation(const CloudSfcFluxes& sflx)
{
    SedimentationState state{state_.DENS, state_.CPtot, state_.CVtot, state_.RHOE, {}};
    for (MeshField3D& f : RHOQ_) state.RHOQ.push_back(&f);
    std::vector<const MeshField3D*> vterm;
    for (const MeshField3D& f : vterm_) vterm.push_back(&f);

    const Real rnstep = 1.0 / params_.nstep_sedimentation, dt = params_.dtsec * rnstep;
    for (int step = 0; step < params_.nstep_sedimentation; ++step) {
        sedimentation_.Step(state, {FLX_hydro_, sflx.RAIN, sflx.SNOW, sflx.ENGI}, state_.TEMP, vterm, dt, rnstep);
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            const PrecipStateViews s = kernel::GetPrecipStateViews(state_, n);
            utility::ParallelFor(NodeNum(*mesh_, n),
                                 [=](size_t i) { s.TEMP[i] = s.RHOE[i] / (s.DENS[i] * s.CVtot[i]); });
        }
    }
}

}  // namespace cloud
}  // namespace FElib
