#include "cloud/scale_atm_phy_mp_dgm_driver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "cloud/scale_atm_phy_mp_kessler.hpp"
#include "cloud/scale_atm_phy_mp_lscond.hpp"
#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("AtmPhyMpDGMDriver: " + msg); }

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

//! The heating of the dynamical core [J/m3/s] from the tendencies of the internal energy and the specific heats
//! (rp00: 1 / PRE00).
inline Real Heating(Real rhoe_t, Real cp_t, Real cv_t, Real pres, Real rtot, Real cvtot, Real cptot, Real rp00)
{
    return rhoe_t - (cp_t + std::log(pres * rp00) * (cvtot / cptot * cp_t - cv_t)) * pres / rtot;
}

}  // namespace

AtmPhyMpDGMDriver::AtmPhyMpDGMDriver(const mesh::MeshBase3D& mesh, const DriverMpParams& params)
    : mesh_(&mesh),
      params_(params),
      dens_("MP_DENS", "kg/m3", mesh),
      temp_("MP_TEMP", "K", mesh),
      cptot_("MP_CPtot", "J/kg/K", mesh),
      cvtot_("MP_CVtot", "J/kg/K", mesh),
      rhoe_("MP_RHOE", "J/m3", mesh),
      flx_hydro_("MP_FLX_hydro", "kg/m2/s", mesh)
{
    if (params.nstep_sedimentation < 1) Invalid("the number of the steps of the sedimentation must be positive");
    for (int iq = 1; iq < params.tracers.Num(); ++iq) {
        rhoq_.emplace_back("MP_RHOQ", "kg/m3", mesh);
        vterm_.emplace_back("MP_VTERM", "m/s", mesh);
    }
    if (!(params.dtsec > 0.0)) Invalid("the time step must be positive");
    if (params.tracers.nwaters < 1) Invalid("the tracers are not registered");
    if (params.type == MpType::kLscond) {
        removal_.emplace(mesh, params.hydro, params.tracers.nwaters, params.tracers.nices);
    } else {
        sedimentation_.emplace(mesh, params.hydro, params.tracers.nwaters, params.tracers.nices);
    }
    const size_t np = static_cast<size_t>(mesh.RefElem3D().Np()), nq = static_cast<size_t>(params.tracers.Num());
    size_t ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const size_t ne = static_cast<size_t>(mesh.LocalMesh(n).Ne()), len = np * ne;
        using Array = utility::DualArray<Real>;
        work_.push_back({Array(len), Array(len), Array(len), Array(len), Array(len), Array(len * nq), {}, {}, {}});
        ne_max = std::max(ne_max, ne);
        if (params.type != MpType::kTomita08) continue;
        Work& w = work_.back();
        w.CCN = Array(len);
        w.RHOQ = Array(len * (nq - 1));
        w.VTERM = Array(len * (nq - 1));
        Real* const ccn = w.CCN.DeviceData();
        const Real undef = common::Const().UNDEF;  // no coupling with the aerosols
        utility::ParallelFor(len, [=](size_t i) { ccn[i] = undef; });
    }
    utility::Fence();
    MpSetup(params.type, np, ne_max, 1);
}

void AtmPhyMpDGMDriver::CalcTendency(const MpTends& tend, const MpSfcFluxes& sflx, const MpInput& in)
{
    const size_t nq = static_cast<size_t>(params_.tracers.Num());
    if (in.Q.size() != nq || tend.RHOQ_t.size() != nq) Invalid("the number of the fields is not that of the tracers");
    std::vector<const MeshField3D*> all(in.Q);
    all.insert(all.end(), tend.RHOQ_t.begin(), tend.RHOQ_t.end());
    all.insert(all.end(), {&in.DDENS, &in.MOMX, &in.MOMY, &in.MOMZ, &in.DENS_hyd, &in.PRES, &in.Rtot, &in.CVtot,
                           &in.CPtot, &tend.DENS_t, &tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t, &tend.RHOH,
                           &tend.EVAPORATE});
    for (const MeshField3D* f : all) {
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

    CalcSchemeTendency(tend, in);
    if (params_.do_precipitation) {
        AddPrecipitationTendency(tend, sflx, in);
    } else {
        for (MeshField3D* f : {&tend.DENS_t, &tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t}) {
            for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
                Real* const a = Val(*f, n);
                const size_t len = static_cast<size_t>(mesh_->RefElem3D().Np() * mesh_->LocalMesh(n).Ne());
                utility::ParallelFor(len, [=](size_t i) { a[i] = 0.0; });
            }
        }
    }
    utility::Fence();
}

void AtmPhyMpDGMDriver::CalcSchemeTendency(const MpTends& tend, const MpInput& in)
{
    const size_t nq = in.Q.size();
    const Real rdt = 1.0 / params_.dtsec, rp00 = 1.0 / common::Const().PRE00, lhv = params_.hydro.LHV;
    const size_t np = static_cast<size_t>(mesh_->RefElem3D().Np());
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        Work& w = work_[static_cast<size_t>(n)];
        const size_t ne = static_cast<size_t>(mesh_->LocalMesh(n).Ne()), len = np * ne;
        Real *const dens = w.DENS.DeviceData(), *const temp1 = w.TEMP.DeviceData();
        Real *const cp1 = w.CPtot.DeviceData(), *const cv1 = w.CVtot.DeviceData();
        Real *const rhoe_t = w.RHOE_t.DeviceData(), *const q1 = w.QTRC.DeviceData();
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
        const Real *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n);
        const Real *const cvtot = Val(in.CVtot, n), *const cptot = Val(in.CPtot, n);

        utility::ParallelFor(len, [=](size_t i) {
            dens[i] = dens_hyd[i] + ddens[i];
            temp1[i] = pres[i] / (dens[i] * rtot[i]);
            cp1[i] = cptot[i];
            cv1[i] = cvtot[i];
        });
        for (size_t iq = 0; iq < nq; ++iq) {
            const Real* const q = Val(*in.Q[iq], n);
            Real* const a = q1 + len * iq;
            utility::ParallelFor(len, [=](size_t i) { a[i] = q[i]; });
        }
        utility::Fence();
        if (params_.type == MpType::kLscond) {
            Condense(tend, in, n);
        } else {
            // the interior is at the beginning of the fields
            MpAdjustment(params_.type, np, ne, 1, static_cast<int>(nq), params_.dtsec,
                         {w.DENS.HostData(), in.PRES.Local(n).val().data(), w.CCN.HostData(), w.TEMP.HostData(),
                          w.QTRC.HostData(), w.CPtot.HostData(), w.CVtot.HostData(), w.RHOE_t.HostData(),
                          tend.EVAPORATE.Local(n).val().data()});
        }

        const bool limit = params_.type == MpType::kKessler;
        Real* const rhoqv_t = Val(*tend.RHOQ_t[0], n);
        if (limit) utility::ParallelFor(len, [=](size_t i) { rhoqv_t[i] = 0.0; });
        for (size_t iq = limit ? 1 : 0; iq < nq; ++iq) {
            const Real *const q = Val(*in.Q[iq], n), *const a = q1 + len * iq;
            Real* const rhoq_t = Val(*tend.RHOQ_t[iq], n);
            if (!limit) {
                utility::ParallelFor(len, [=](size_t i) { rhoq_t[i] = (a[i] - q[i]) * dens[i] * rdt; });
                continue;
            }
            utility::ParallelFor(len, [=](size_t i) {
                const Real t = (a[i] - q[i]) * dens[i] * rdt;
                const Real t_cor = std::max(t, -dens[i] * q[i] * rdt);
                rhoqv_t[i] -= t_cor;
                rhoe_t[i] += lhv * (t_cor - t);
                rhoq_t[i] = t_cor;
            });
        }
        Real* const rhoh = Val(tend.RHOH, n);
        utility::ParallelFor(len, [=](size_t i) {
            const Real cp_t = (cp1[i] - cptot[i]) * rdt, cv_t = (cv1[i] - cvtot[i]) * rdt;
            rhoh[i] = Heating(rhoe_t[i], cp_t, cv_t, pres[i], rtot[i], cvtot[i], cptot[i], rp00);
        });
    }
}

void AtmPhyMpDGMDriver::Condense(const MpTends& tend, const MpInput& in, int n)
{
    const Work& w = work_[static_cast<size_t>(n)];
    const size_t len = static_cast<size_t>(mesh_->RefElem3D().Np() * mesh_->LocalMesh(n).Ne());
    const LscondScheme scheme(params_.hydro);
    const Real rdt = 1.0 / params_.dtsec, lhv = params_.hydro.LHV;
    const Real dcp = params_.hydro.CP_WATER - params_.hydro.CP_VAPOR;
    const Real dcv = params_.hydro.CV_WATER - params_.hydro.CV_VAPOR;
    const Real *const dens = w.DENS.DeviceData(), *const temp = w.TEMP.DeviceData(), *const pres = Val(in.PRES, n);
    Real *const cp = w.CPtot.DeviceData(), *const cv = w.CVtot.DeviceData(), *const rhoe_t = w.RHOE_t.DeviceData();
    Real *const qv = w.QTRC.DeviceData(), *const qc = qv + len, *const evap = Val(tend.EVAPORATE, n);
    utility::ParallelFor(len, [=](size_t i) {
        const Real dq = scheme.Condensation(temp[i], pres[i], qv[i], cv[i]);
        qv[i] -= dq;
        qc[i] += dq;
        cp[i] += dcp * dq;
        cv[i] += dcv * dq;
        rhoe_t[i] = dens[i] * (lhv * dq) * rdt;
        evap[i] = 0.0;
    });
}

void AtmPhyMpDGMDriver::CalcTerminalVelocity(const MpInput& in)
{
    const size_t np = static_cast<size_t>(mesh_->RefElem3D().Np());
    const size_t nh = static_cast<size_t>(mesh_->RefElem3D().Nfp_v());
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t ne = static_cast<size_t>(mesh_->LocalMesh(n).Ne());
        const size_t ne2d = static_cast<size_t>(mesh_->LocalMesh(n).Ne2D());
        if (params_.type != MpType::kKessler) {
            const size_t nhyd = rhoq_.size();
            Work& w = work_[static_cast<size_t>(n)];
            Real *const rhoq = w.RHOQ.DeviceData(), *const vterm = w.VTERM.DeviceData();
            for (size_t iq = 0; iq < nhyd; ++iq) {
                const Real* const a = Val(rhoq_[iq], n);
                utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
                    rhoq[p + np * (iq + nhyd * ke)] = a[p + np * ke];
                });
            }
            utility::Fence();
            MpTerminalVelocity(params_.type, np, ne, static_cast<int>(nhyd), dens_.Local(n).val().data(),
                               temp_.Local(n).val().data(), w.RHOQ.HostData(), w.VTERM.HostData());
            for (size_t iq = 0; iq < nhyd; ++iq) {
                Real* const a = Val(vterm_[iq], n);
                utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
                    a[p + np * ke] = vterm[p + np * (iq + nhyd * ke)];
                });
            }
            continue;
        }
        // KESSLER: QC, QR
        const Real *const dens = Val(dens_, n), *const dens_hyd = Val(in.DENS_hyd, n), *const rhoqr = Val(rhoq_[1], n);
        Real *const vt_c = Val(vterm_[0], n), *const vt_r = Val(vterm_[1], n);
        utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
            const size_t i = p + np * ke, sfc = p % nh + np * (ke % ne2d);
            vt_c[i] = 0.0;
            vt_r[i] = KesslerTerminalVelocity(dens[i], rhoqr[i], dens_hyd[i], dens_hyd[sfc]);
        });
    }
}

void AtmPhyMpDGMDriver::AddPrecipitationTendency(const MpTends& tend, const MpSfcFluxes& sflx, const MpInput& in)
{
    const size_t nhyd = rhoq_.size(), np = static_cast<size_t>(mesh_->RefElem3D().Np());
    const size_t nh = static_cast<size_t>(mesh_->RefElem3D().Nfp_v());
    const Real dt = params_.dtsec, rdt = 1.0 / dt, rp00 = 1.0 / common::Const().PRE00, lhf = params_.hydro.LHF;

    // the state after the phase changes, but with the density, the temperature and the specific heats before them
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = np * static_cast<size_t>(mesh_->LocalMesh(n).Ne());
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
        const Real *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n);
        const Real *const cvtot = Val(in.CVtot, n), *const cptot = Val(in.CPtot, n);
        Real *const dens = Val(dens_, n), *const temp = Val(temp_, n), *const cp = Val(cptot_, n);
        Real *const cv = Val(cvtot_, n), *const rhoe = Val(rhoe_, n), *const flx = Val(flx_hydro_, n);
        utility::ParallelFor(len, [=](size_t i) {
            dens[i] = dens_hyd[i] + ddens[i];
            temp[i] = pres[i] / (dens[i] * rtot[i]);
            cp[i] = cptot[i];
            cv[i] = cvtot[i];
            rhoe[i] = temp[i] * cvtot[i] * dens[i];
            flx[i] = 0.0;
        });
        for (size_t iq = 0; iq < nhyd; ++iq) {
            const Real *const q = Val(*in.Q[iq + 1], n), *const rhoq_t = Val(*tend.RHOQ_t[iq + 1], n);
            Real* const rhoq = Val(rhoq_[iq], n);
            utility::ParallelFor(len, [=](size_t i) { rhoq[i] = dens[i] * q[i] + rhoq_t[i] * dt; });
        }
    }
    if (!removal_) CalcTerminalVelocity(in);

    SedimentationState state{dens_, cptot_, cvtot_, rhoe_, {}};
    std::vector<const MeshField3D*> vterm;
    for (size_t iq = 0; iq < nhyd; ++iq) {
        state.RHOQ.push_back(&rhoq_[iq]);
        vterm.push_back(&vterm_[iq]);
    }
    if (removal_) removal_->Apply(state, sflx.RAIN, sflx.SNOW, sflx.ENGI, temp_, dt);
    const int nstep = removal_ ? 0 : params_.nstep_sedimentation;
    const Real rnstep = 1.0 / static_cast<Real>(params_.nstep_sedimentation);
    for (int step = 0; step < nstep; ++step) {
        sedimentation_->Step(state, {flx_hydro_, sflx.RAIN, sflx.SNOW, sflx.ENGI}, temp_, vterm, dt * rnstep, rnstep);
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            const Real *const dens = Val(state.DENS, n), *const cv = Val(state.CVtot, n);
            const Real* const rhoe = Val(state.RHOE, n);
            Real* const temp = Val(temp_, n);
            utility::ParallelFor(np * static_cast<size_t>(mesh_->LocalMesh(n).Ne()),
                                 [=](size_t i) { temp[i] = rhoe[i] / (dens[i] * cv[i]); });
        }
    }

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = np * static_cast<size_t>(mesh_->LocalMesh(n).Ne());
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n);
        const Real *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n);
        const Real *const cvtot = Val(in.CVtot, n), *const cptot = Val(in.CPtot, n);
        const Real *const dens = Val(state.DENS, n), *const cp = Val(state.CPtot, n), *const cv = Val(state.CVtot, n);
        const Real* const rhoe = Val(state.RHOE, n);
        Real *const dens_t = Val(tend.DENS_t, n), *const rhoh = Val(tend.RHOH, n);
        for (size_t iq = 0; iq < nhyd; ++iq) {
            const Real *const q = Val(*in.Q[iq + 1], n), *const rhoq = Val(rhoq_[iq], n);
            Real* const rhoq_t = Val(*tend.RHOQ_t[iq + 1], n);
            utility::ParallelFor(len, [=](size_t i) {
                rhoq_t[i] += (rhoq[i] - ((dens_hyd[i] + ddens[i]) * q[i] + rhoq_t[i] * dt)) * rdt;
            });
        }
        utility::ParallelFor(len, [=](size_t i) {
            const Real dens0 = dens_hyd[i] + ddens[i], rhoe0 = pres[i] / (dens0 * rtot[i]) * cvtot[i] * dens0;
            dens_t[i] = (dens[i] - dens0) * rdt;
            rhoh[i] += Heating((rhoe[i] - rhoe0) * rdt, (cp[i] - cptot[i]) * rdt, (cv[i] - cvtot[i]) * rdt, pres[i],
                               rtot[i], cvtot[i], cptot[i], rp00);
        });
        const Real* const snow = Val(sflx.SNOW, n);
        Real* const engi = Val(sflx.ENGI, n);
        utility::ParallelFor(nh * static_cast<size_t>(mesh_->LocalMesh(n).Ne2D()),
                             [=](size_t i) { engi[i] -= snow[i] * lhf; });
        // CalcMomentumTendency uses the density before the precipitation
        Real* const d = Val(dens_, n);
        utility::ParallelFor(len, [=](size_t i) { d[i] = dens_hyd[i] + ddens[i]; });
    }
    if (removal_) {
        removal_->CalcMomentumTendency(tend.MOMX_t, tend.MOMY_t, tend.MOMZ_t, tend.DENS_t, dens_, in.MOMX, in.MOMY,
                                       in.MOMZ);
    } else {
        sedimentation_->CalcMomentumTendency(tend.MOMX_t, tend.MOMY_t, tend.MOMZ_t, dens_, in.MOMX, in.MOMY, in.MOMZ,
                                             flx_hydro_);
    }
}

}  // namespace cloud
}  // namespace FElib
