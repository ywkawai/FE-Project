#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

namespace {

Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }
const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceData().val.data(); }

}  // namespace

NegativeFixer::NegativeFixer(const mesh::MeshBase3D& mesh, const std::vector<atmosphere::TracerThermo>& thermo)
    : mesh_(&mesh),
      thermo_(thermo),
      ddens0_("NEGFIX_DDENS0", "kg/m3", mesh),
      engi0_("NEGFIX_ENGI0", "J/m3", mesh),
      engi_("NEGFIX_ENGI", "J/m3", mesh)
{
}

void NegativeFixer::Apply(const std::vector<MeshField3D*>& q, MeshField3D& DDENS, MeshField3D& PRES, MeshField3D& Rtot,
                          MeshField3D& CVtot, MeshField3D& CPtot, MeshField3D& Qdry, MeshField3D* DRHOT,
                          const MeshField3D& DENS_hyd, const MeshField3D& THERM_hyd)
{
    using std::size_t;
    if (q.size() != thermo_.size()) {
        throw std::invalid_argument("NegativeFixer: the number of the fields is not that of the tracers");
    }
    std::vector<const MeshField3D*> all(q.begin(), q.end());
    all.insert(all.end(), {&DDENS, &PRES, &Rtot, &CVtot, &CPtot, &Qdry, &DENS_hyd, &THERM_hyd});
    if (DRHOT != nullptr) all.push_back(DRHOT);
    for (const MeshField3D* f : all) {
        if (f == nullptr || &f->Mesh() != mesh_) {
            throw std::invalid_argument("NegativeFixer: field " + (f ? f->VarName() : std::string("(null)")) +
                                        " is not on the mesh");
        }
    }

    constexpr Real kEps = 1.0e-128;  // TRC_EPS
    const size_t np = static_cast<size_t>(mesh_->RefElem3D().Np());
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lc = mesh_->LocalMesh(n);
        const auto m = lc.DeviceData();
        const size_t len = np * m.Ne;
        const Real *const gsqrt = m.Gsqrt.data(), *const jac = m.J.data();
        const Real* const w = lc.RefElem3D().DeviceData().IntWeightLgl.data();
        const Real* const dens_hyd = Val(DENS_hyd, n);
        Real* const ddens = Val(DDENS, n);
        Real *const ddens0 = Val(ddens0_, n), *const en0 = Val(engi0_, n), *const en = Val(engi_, n);
        const Real *const pres = Val(PRES, n), *const rtot = Val(Rtot, n), *const cvtot = Val(CVtot, n);
        utility::ParallelFor(len, [=](size_t i) {
            ddens0[i] = ddens[i];
            en0[i] = cvtot[i] * pres[i] / rtot[i];
            en[i] = en0[i];
        });
        // One kernel for each tracer: the number of the tracers is not known at compile time. q is rho q until
        // the density is final.
        for (size_t iq = 0; iq < q.size(); ++iq) {
            Real* const a = Val(*q[iq], n);
            const bool mass = thermo_[iq].mass;
            const Real cv = thermo_[iq].CV;
            utility::ParallelFor(m.Ne, [=](size_t ke) {
                Real m0 = 0.0, m1 = 0.0;
                for (size_t p = 0; p < np; ++p) {
                    const size_t i = p + np * ke;
                    const Real wj = gsqrt[i] * jac[i] * w[p], rhoq = (dens_hyd[i] + ddens0[i]) * a[i];
                    m0 += wj * rhoq;
                    m1 += wj * std::max(kEps, rhoq);
                }
                const Real fac = std::max(m0, 0.0) / m1;
                for (size_t p = 0; p < np; ++p) {
                    const size_t i = p + np * ke;
                    const Real dens = dens_hyd[i] + ddens0[i], rhoq0 = dens * a[i];
                    const Real rhoq = fac * std::max(kEps, rhoq0);
                    a[i] = rhoq;
                    if (mass) {
                        ddens[i] += rhoq - rhoq0;
                        en[i] += (rhoq - rhoq0) * cv * (en0[i] / (dens * cvtot[i]));
                    }
                }
            });
        }
        for (MeshField3D* f : q) {
            Real* const a = Val(*f, n);
            utility::ParallelFor(len, [=](size_t i) { a[i] /= dens_hyd[i] + ddens[i]; });
        }
    }

    atmosphere::CalcSpecificHeat(Qdry, Rtot, CVtot, CPtot, {q.begin(), q.end()}, thermo_);

    const Real grav = common::Const().GRAV, p00 = common::Const().PRE00;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lc = mesh_->LocalMesh(n);
        const auto m = lc.DeviceData();
        const Real *const gsqrt = m.Gsqrt.data(), *const jac = m.J.data(), *const zlev = m.zlev.data();
        const Real* const w = lc.RefElem3D().DeviceData().IntWeightLgl.data();
        const Real *const ddens = Val(DDENS, n), *const ddens0 = Val(ddens0_, n);
        const Real *const en0 = Val(engi0_, n), *const en = Val(engi_, n);
        const Real *const rtot = Val(Rtot, n), *const cvtot = Val(CVtot, n), *const cptot = Val(CPtot, n);
        const Real* const therm_hyd = Val(THERM_hyd, n);
        Real* const pres = Val(PRES, n);
        utility::ParallelFor(m.Ne, [=](size_t ke) {
            Real s0 = 0.0, s1 = 0.0;
            for (size_t p = 0; p < np; ++p) {
                const size_t i = p + np * ke;
                const Real wj = gsqrt[i] * jac[i] * w[p];
                s0 += wj * en0[i];
                s1 += wj * en[i];
            }
            const Real fac = s0 / s1;
            for (size_t p = 0; p < np; ++p) {
                const size_t i = p + np * ke;
                pres[i] = (fac * en[i] - (ddens[i] - ddens0[i]) * grav * zlev[i]) * rtot[i] / cvtot[i];
            }
        });
        if (DRHOT == nullptr) continue;
        Real* const drhot = Val(*DRHOT, n);
        utility::ParallelFor(np * m.Ne, [=](size_t i) {
            drhot[i] = p00 / rtot[i] * std::pow(pres[i] / p00, cvtot[i] / cptot[i]) - therm_hyd[i];
        });
    }
    utility::Fence();
}

}  // namespace cloud
}  // namespace FElib
