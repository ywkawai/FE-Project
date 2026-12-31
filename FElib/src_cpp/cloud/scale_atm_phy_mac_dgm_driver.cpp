#include "cloud/scale_atm_phy_mac_dgm_driver.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>

#include "cloud/scale_atm_phy_mac_lscond.hpp"
#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("AtmPhyMacDGMDriver: " + msg); }

template <typename Field>
Real* Val(Field& f, int n)
{
    return f.Local(n).DeviceData().val.data();
}
template <typename Field>
const Real* Val(const Field& f, int n)
{
    return f.Local(n).DeviceData().val.data();
}

}  // namespace

AtmPhyMacDGMDriver::AtmPhyMacDGMDriver(const mesh::MeshBase3D& mesh, const DriverMacParams& params)
    : mesh_(&mesh),
      params_(params),
      removal_(mesh, params.hydro, params.tracers.nwaters, params.tracers.nices),
      dens_("MAC_DENS", "kg/m3", mesh),
      temp_("MAC_TEMP", "K", mesh),
      cptot_("MAC_CPtot", "J/kg/K", mesh),
      cvtot_("MAC_CVtot", "J/kg/K", mesh),
      rhoe_("MAC_RHOE", "J/m3", mesh),
      rhoqc_("MAC_RHOQC", "kg/m3", mesh)
{
    if (!(params.dtsec > 0.0)) Invalid("the time step must be positive");
    if (params.tracers.nwaters != 1 || params.tracers.nices != 0) Invalid("the tracers must be QV and QC");
    MacSetup(params.type);
}

void AtmPhyMacDGMDriver::CalcTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in)
{
    if (in.Q.size() != 2 || tend.RHOQ_t.size() != 2) Invalid("the number of the fields is not that of the tracers");
    for (const MeshField3D* f : std::vector<const MeshField3D*>{
             in.Q[0], in.Q[1], tend.RHOQ_t[0], tend.RHOQ_t[1], &in.DDENS, &in.MOMX, &in.MOMY, &in.MOMZ, &in.DENS_hyd,
             &in.PRES, &in.Rtot, &in.CVtot, &in.CPtot, &tend.DENS_t, &tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t,
             &tend.RHOH, &tend.EVAPORATE}) {
        if (f == nullptr || &f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
    for (MeshField2D* f : {&sflx.RAIN, &sflx.SNOW, &sflx.ENGI}) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            Real* const a = Val(*f, n);
            const size_t len = static_cast<size_t>(mesh_->RefElem3D().Nfp_v() * mesh_->LocalMesh(n).Ne2D());
            utility::ParallelFor(len, [=](size_t i) { a[i] = 0.0; });
        }
    }

    CalcCondensationTendency(tend, in);
    if (params_.do_precipitation) AddPrecipitationTendency(tend, sflx, in);
    utility::Fence();
}

void AtmPhyMacDGMDriver::CalcCondensationTendency(const CloudTends& tend, const CloudInput& in) const
{
    const LscondScheme scheme(params_.hydro);
    const Real rdt = 1.0 / params_.dtsec, rp00 = 1.0 / common::Const().PRE00, lhv = params_.hydro.LHV;
    const Real dcp = params_.hydro.CP_WATER - params_.hydro.CP_VAPOR;
    const Real dcv = params_.hydro.CV_WATER - params_.hydro.CV_VAPOR;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = static_cast<size_t>(mesh_->RefElem3D().Np() * mesh_->LocalMesh(n).Ne());
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
        const Real *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n);
        const Real *const cvtot = Val(in.CVtot, n), *const cptot = Val(in.CPtot, n);
        const Real *const qv = Val(*in.Q[0], n), *const qc = Val(*in.Q[1], n);
        Real *const rhoqv_t = Val(*tend.RHOQ_t[0], n), *const rhoqc_t = Val(*tend.RHOQ_t[1], n);
        Real *const rhoh = Val(tend.RHOH, n), *const evap = Val(tend.EVAPORATE, n), *const dens_t = Val(tend.DENS_t, n);
        Real *const momx_t = Val(tend.MOMX_t, n), *const momy_t = Val(tend.MOMY_t, n);
        Real* const momz_t = Val(tend.MOMZ_t, n);
        utility::ParallelFor(len, [=](size_t i) {
            const Real dens = dens_hyd[i] + ddens[i], temp = pres[i] / (dens * rtot[i]);
            const Real dq = scheme.Condensation(temp, pres[i], qv[i], cvtot[i]);
            // the differences of the states, as in Fortran
            const Real qv1 = qv[i] - dq, qc1 = qc[i] + dq, cp1 = cptot[i] + dcp * dq, cv1 = cvtot[i] + dcv * dq;
            rhoqv_t[i] = (qv1 - qv[i]) * dens * rdt;
            rhoqc_t[i] = (qc1 - qc[i]) * dens * rdt;
            rhoh[i] = CloudHeating(dens * (lhv * dq) * rdt, (cp1 - cptot[i]) * rdt, (cv1 - cvtot[i]) * rdt, pres[i],
                                   rtot[i], cvtot[i], cptot[i], rp00);
            evap[i] = 0.0;
            dens_t[i] = 0.0;
            momx_t[i] = 0.0;
            momy_t[i] = 0.0;
            momz_t[i] = 0.0;
        });
    }
}

void AtmPhyMacDGMDriver::AddPrecipitationTendency(const CloudTends& tend, const CloudSfcFluxes& sflx,
                                                  const CloudInput& in)
{
    const Real dt = params_.dtsec, rdt = 1.0 / dt, rp00 = 1.0 / common::Const().PRE00;

    // the state after the condensation, but with the density, the temperature and the specific heats before it
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = static_cast<size_t>(mesh_->RefElem3D().Np() * mesh_->LocalMesh(n).Ne());
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
        const Real *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n);
        const Real *const cvtot = Val(in.CVtot, n), *const cptot = Val(in.CPtot, n);
        const Real *const qc = Val(*in.Q[1], n), *const rhoqc_t = Val(*tend.RHOQ_t[1], n);
        Real *const dens = Val(dens_, n), *const temp = Val(temp_, n), *const cp = Val(cptot_, n);
        Real *const cv = Val(cvtot_, n), *const rhoe = Val(rhoe_, n), *const rhoqc = Val(rhoqc_, n);
        utility::ParallelFor(len, [=](size_t i) {
            dens[i] = dens_hyd[i] + ddens[i];
            temp[i] = pres[i] / (dens[i] * rtot[i]);
            cp[i] = cptot[i];
            cv[i] = cvtot[i];
            rhoe[i] = temp[i] * cvtot[i] * dens[i];
            rhoqc[i] = dens[i] * qc[i] + rhoqc_t[i] * dt;
        });
    }

    const SedimentationState state{dens_, cptot_, cvtot_, rhoe_, {&rhoqc_}};
    removal_.Apply(state, sflx.RAIN, sflx.SNOW, sflx.ENGI, temp_, dt);

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = static_cast<size_t>(mesh_->RefElem3D().Np() * mesh_->LocalMesh(n).Ne());
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
        const Real *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n);
        const Real *const cvtot = Val(in.CVtot, n), *const cptot = Val(in.CPtot, n);
        const Real *const cp = Val(cptot_, n), *const cv = Val(cvtot_, n), *const rhoe = Val(rhoe_, n);
        const Real *const qc = Val(*in.Q[1], n), *const rhoqc = Val(rhoqc_, n);
        Real *const dens_t = Val(tend.DENS_t, n), *const rhoh = Val(tend.RHOH, n);
        Real *const rhoqc_t = Val(*tend.RHOQ_t[1], n), *const dens = Val(dens_, n);
        utility::ParallelFor(len, [=](size_t i) {
            const Real dens0 = dens_hyd[i] + ddens[i], rhoe0 = pres[i] / (dens0 * rtot[i]) * cvtot[i] * dens0;
            rhoqc_t[i] += (rhoqc[i] - (dens0 * qc[i] + rhoqc_t[i] * dt)) * rdt;
            dens_t[i] = (dens[i] - dens0) * rdt;
            rhoh[i] += CloudHeating((rhoe[i] - rhoe0) * rdt, (cp[i] - cptot[i]) * rdt, (cv[i] - cvtot[i]) * rdt,
                                    pres[i], rtot[i], cvtot[i], cptot[i], rp00);
            dens[i] = dens0;  // CalcMomentumTendency uses the density before the precipitation
        });
    }
    removal_.CalcMomentumTendency(tend.MOMX_t, tend.MOMY_t, tend.MOMZ_t, tend.DENS_t, dens_, in.MOMX, in.MOMY,
                                  in.MOMZ);
}

}  // namespace cloud
}  // namespace FElib
