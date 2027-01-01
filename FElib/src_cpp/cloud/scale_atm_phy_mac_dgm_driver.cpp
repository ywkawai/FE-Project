#include "cloud/scale_atm_phy_mac_dgm_driver.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>

#include "cloud/scale_atm_phy_cloud_dgm_kernel.hpp"
#include "cloud/scale_atm_phy_mac_lscond.hpp"
#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using kernel::AtmosViews;
using kernel::PrecipStateViews;
using kernel::PrecipTend;
using kernel::Val;
using std::size_t;

namespace {

const std::string kCaller = "AtmPhyMacDGMDriver";

}  // namespace

AtmPhyMacDGMDriver::AtmPhyMacDGMDriver(const mesh::MeshBase3D& mesh, const DriverMacParams& params)
    : mesh_(&mesh),
      params_(params),
      removal_(mesh, params.hydro, params.tracers.nwaters, params.tracers.nices),
      state_("MAC_", mesh),
      RHOQC_("MAC_RHOQC", "kg/m3", mesh)
{
    if (!(params.dtsec > 0.0)) throw std::invalid_argument(kCaller + ": the time step must be positive");
    if (params.tracers.nwaters != 1 || params.tracers.nices != 0) {
        throw std::invalid_argument(kCaller + ": the tracers must be QV and QC");
    }
    MacSetup(params.type);
}

void AtmPhyMacDGMDriver::CalcTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in)
{
    kernel::CheckDriverFields(kCaller, *mesh_, params_.tracers.Num(), tend, sflx, in);
    kernel::SetZero(sflx, *mesh_);
    CalcCondensationTendency(tend, in);
    if (params_.do_precipitation) AddPrecipitationTendency(tend, sflx, in);
    utility::Fence();
}

void AtmPhyMacDGMDriver::CalcCondensationTendency(const CloudTends& tend, const CloudInput& in) const
{
    const auto& hydro = params_.hydro;
    const LscondScheme scheme(hydro);
    const Real rdt = 1.0 / params_.dtsec, RPRE00 = 1.0 / common::Const().PRE00, LHV = hydro.LHV;
    const Real dCP = hydro.CP_WATER - hydro.CP_VAPOR, dCV = hydro.CV_WATER - hydro.CV_VAPOR;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const AtmosViews atm = kernel::GetAtmosViews(in, n);
        const Real *const QV = Val(*in.Q[0], n), *const QC = Val(*in.Q[1], n);
        Real *const RHOQV_t = Val(*tend.RHOQ_t[0], n), *const RHOQC_t = Val(*tend.RHOQ_t[1], n);
        Real *const RHOH = Val(tend.RHOH, n), *const EVAPORATE = Val(tend.EVAPORATE, n);
        Real *const DENS_t = Val(tend.DENS_t, n), *const MOMX_t = Val(tend.MOMX_t, n);
        Real *const MOMY_t = Val(tend.MOMY_t, n), *const MOMZ_t = Val(tend.MOMZ_t, n);
        utility::ParallelFor(kernel::NodeNum(*mesh_, n), [=](size_t i) {
            const Real DENS = atm.DENS(i);
            const Real dQ = scheme.Condensation(atm.TEMP(i), atm.PRES[i], QV[i], atm.CVtot[i]);
            // the differences of the states, as in Fortran
            const Real QV1 = QV[i] - dQ, QC1 = QC[i] + dQ;
            const Real CPtot1 = atm.CPtot[i] + dCP * dQ, CVtot1 = atm.CVtot[i] + dCV * dQ;
            RHOQV_t[i] = (QV1 - QV[i]) * DENS * rdt;
            RHOQC_t[i] = (QC1 - QC[i]) * DENS * rdt;
            RHOH[i] = atm.CalcRHOH(i, DENS * (LHV * dQ) * rdt, (CPtot1 - atm.CPtot[i]) * rdt,
                                   (CVtot1 - atm.CVtot[i]) * rdt, RPRE00);
            EVAPORATE[i] = 0.0;
            DENS_t[i] = 0.0;
            MOMX_t[i] = 0.0;
            MOMY_t[i] = 0.0;
            MOMZ_t[i] = 0.0;
        });
    }
}

void AtmPhyMacDGMDriver::AddPrecipitationTendency(const CloudTends& tend, const CloudSfcFluxes& sflx,
                                                  const CloudInput& in)
{
    const Real dt = params_.dtsec, rdt = 1.0 / dt, RPRE00 = 1.0 / common::Const().PRE00;

    // the state after the condensation, but with the density, the temperature and the specific heats before it
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const AtmosViews atm = kernel::GetAtmosViews(in, n);
        const PrecipStateViews state = kernel::GetPrecipStateViews(state_, n);
        const Real *const QC = Val(*in.Q[1], n), *const RHOQC_t = Val(*tend.RHOQ_t[1], n);
        Real* const RHOQC = Val(RHOQC_, n);
        utility::ParallelFor(kernel::NodeNum(*mesh_, n), [=](size_t i) {
            state.Init(i, atm);
            RHOQC[i] = atm.DENS(i) * QC[i] + RHOQC_t[i] * dt;
        });
    }

    removal_.Apply({state_.DENS, state_.CPtot, state_.CVtot, state_.RHOE, {&RHOQC_}}, sflx.RAIN, sflx.SNOW, sflx.ENGI,
                   state_.TEMP, dt);

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const AtmosViews atm = kernel::GetAtmosViews(in, n);
        const PrecipTend precip{atm, kernel::GetPrecipStateViews(state_, n), Val(tend.DENS_t, n), Val(tend.RHOH, n),
                                rdt, RPRE00};
        const Real *const QC = Val(*in.Q[1], n), *const RHOQC = Val(RHOQC_, n);
        Real* const RHOQC_t = Val(*tend.RHOQ_t[1], n);
        utility::ParallelFor(kernel::NodeNum(*mesh_, n), [=](size_t i) {
            const Real RHOQC_before = atm.DENS(i) * QC[i] + RHOQC_t[i] * dt;
            RHOQC_t[i] += (RHOQC[i] - RHOQC_before) * rdt;
            precip.Calc(i);
        });
    }
    removal_.CalcMomentumTendency({tend.MOMX_t, tend.MOMY_t, tend.MOMZ_t}, {in.MOMX, in.MOMY, in.MOMZ}, tend.DENS_t,
                                  state_.DENS);
}

}  // namespace cloud
}  // namespace FElib
