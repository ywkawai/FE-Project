#include "cloud/scale_atm_phy_mp_dgm_driver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("AtmPhyMpDGMDriver: " + msg); }

Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }

}  // namespace

AtmPhyMpDGMDriver::AtmPhyMpDGMDriver(const mesh::MeshBase3D& mesh, const DriverMpParams& params)
    : mesh_(&mesh), params_(params)
{
    if (!(params.dtsec > 0.0)) Invalid("the time step must be positive");
    if (params.tracers.nwaters < 1) Invalid("the tracers are not registered");
    const size_t np = static_cast<size_t>(mesh.RefElem3D().Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const size_t len = np * static_cast<size_t>(mesh.LocalMesh(n).Ne());
        using Array = utility::DualArray<Real>;
        work_.push_back({Array(len), Array(len), Array(len), Array(len), Array(len),
                         Array(len * static_cast<size_t>(params.tracers.Num()))});
    }
    MpSetup(params.type);
}

void AtmPhyMpDGMDriver::CalcSchemeTendency(const MpTends& tend, const MpInput& in)
{
    const size_t nq = static_cast<size_t>(params_.tracers.Num());
    if (in.Q.size() != nq || tend.RHOQ_t.size() != nq) Invalid("the number of the fields is not that of the tracers");
    std::vector<const MeshField3D*> all(in.Q);
    all.insert(all.end(), tend.RHOQ_t.begin(), tend.RHOQ_t.end());
    all.insert(all.end(), {&in.DDENS, &in.DENS_hyd, &in.PRES, &in.Rtot, &in.CVtot, &in.CPtot, &tend.RHOH,
                           &tend.EVAPORATE});
    for (const MeshField3D* f : all) {
        if (f == nullptr || &f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }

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
        // the interior is at the beginning of the fields
        MpAdjustment(params_.type, np, ne, 1, static_cast<int>(nq), params_.dtsec,
                     {w.DENS.HostData(), in.PRES.Local(n).val().data(), w.TEMP.HostData(), w.QTRC.HostData(),
                      w.CPtot.HostData(), w.CVtot.HostData(), w.RHOE_t.HostData(),
                      tend.EVAPORATE.Local(n).val().data()});

        Real* const rhoqv_t = Val(*tend.RHOQ_t[0], n);
        utility::ParallelFor(len, [=](size_t i) { rhoqv_t[i] = 0.0; });
        for (size_t iq = 1; iq < nq; ++iq) {
            const Real *const q = Val(*in.Q[iq], n), *const a = q1 + len * iq;
            Real* const rhoq_t = Val(*tend.RHOQ_t[iq], n);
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
            rhoh[i] = rhoe_t[i] - (cp_t + std::log(pres[i] * rp00) * (cvtot[i] / cptot[i] * cp_t - cv_t)) *
                                      pres[i] / rtot[i];
        });
    }
    utility::Fence();
}

}  // namespace cloud
}  // namespace FElib
