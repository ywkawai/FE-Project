#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "cloud/scale_atm_phy_cloud_dgm_kernel.hpp"
#include "common/scale_const.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using kernel::Val;
using std::size_t;

// ---------------------------------------------------------------------------
// Parts of the cloud processes (scale_atm_phy_cloud_dgm_kernel.hpp)
// ---------------------------------------------------------------------------

namespace kernel {

void CheckFields(const std::string& caller, const mesh::MeshBase3D& mesh, const std::vector<const MeshField3D*>& fields)
{
    for (const MeshField3D* f : fields) {
        if (f == nullptr) throw std::invalid_argument(caller + ": a field is null");
        if (&f->Mesh() != &mesh) throw std::invalid_argument(caller + ": " + f->VarName() + " is not on the mesh");
    }
}

void CheckFields2D(const std::string& caller, const mesh::MeshBase3D& mesh,
                   const std::vector<const MeshField2D*>& fields)
{
    for (const MeshField2D* f : fields) {
        if (&f->Mesh() != &mesh.Mesh2D()) {
            throw std::invalid_argument(caller + ": " + f->VarName() + " is not on the 2D mesh");
        }
    }
}

void CheckDriverFields(const std::string& caller, const mesh::MeshBase3D& mesh, int tracer_num, const CloudTends& tend,
                       const CloudSfcFluxes& sflx, const CloudInput& in)
{
    const size_t QA = tracer_num;
    if (in.Q.size() != QA || tend.RHOQ_t.size() != QA) {
        throw std::invalid_argument(caller + ": the number of the fields is not that of the tracers");
    }
    CheckFields(caller, mesh, in.Q);
    CheckFields(caller, mesh, {tend.RHOQ_t.begin(), tend.RHOQ_t.end()});
    CheckFields(caller, mesh, {&in.DDENS, &in.MOMX, &in.MOMY, &in.MOMZ, &in.DENS_hyd, &in.PRES, &in.Rtot, &in.CVtot,
                               &in.CPtot});
    CheckFields(caller, mesh, {&tend.DENS_t, &tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t, &tend.RHOH, &tend.EVAPORATE});
    CheckFields2D(caller, mesh, {&sflx.RAIN, &sflx.SNOW, &sflx.ENGI});
}

void SetZero(MeshField3D& f)
{
    for (int n = 0; n < f.Mesh().LocalMeshNum(); ++n) {
        Real* const val = Val(f, n);
        utility::ParallelFor(NodeNum(f.Mesh(), n), [=](size_t i) { val[i] = 0.0; });
    }
}

void SetZero(const CloudSfcFluxes& sflx, const mesh::MeshBase3D& mesh)
{
    const size_t Nfp_v = mesh.RefElem3D().Nfp_v();
    for (MeshField2D* f : {&sflx.RAIN, &sflx.SNOW, &sflx.ENGI}) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            Real* const val = Val(*f, n);
            utility::ParallelFor(Nfp_v * mesh.LocalMesh(n).Ne2D(), [=](size_t i) { val[i] = 0.0; });
        }
    }
}

void MultiplyHeatByDens(MassViews s, size_t len)
{
    utility::ParallelFor(len, [=](size_t i) {
        s.CPtot[i] *= s.DENS[i];
        s.CVtot[i] *= s.DENS[i];
    });
}

void DivideHeatByDens(MassViews s, size_t len)
{
    utility::ParallelFor(len, [=](size_t i) {
        s.CPtot[i] /= s.DENS[i];
        s.CVtot[i] /= s.DENS[i];
    });
}

}  // namespace kernel

PrecipState::PrecipState(const std::string& prefix, const mesh::MeshBase3D& mesh)
    : DENS(prefix + "DENS", "kg/m3", mesh),
      TEMP(prefix + "TEMP", "K", mesh),
      CPtot(prefix + "CPtot", "J/kg/K", mesh),
      CVtot(prefix + "CVtot", "J/kg/K", mesh),
      RHOE(prefix + "RHOE", "J/m3", mesh)
{
}

// ---------------------------------------------------------------------------
// Negative fixer
// ---------------------------------------------------------------------------

NegativeFixer::NegativeFixer(const mesh::MeshBase3D& mesh, const std::vector<atmosphere::TracerThermo>& thermo)
    : mesh_(&mesh),
      thermo_(thermo),
      DDENS0_("NEGFIX_DDENS0", "kg/m3", mesh),
      InternalEn0_("NEGFIX_ENGI0", "J/m3", mesh),
      InternalEn_("NEGFIX_ENGI", "J/m3", mesh)
{
}

void NegativeFixer::Apply(const std::vector<MeshField3D*>& QTRC, const NegativeFixerFields& f)
{
    const std::string caller = "NegativeFixer";
    if (QTRC.size() != thermo_.size()) {
        throw std::invalid_argument(caller + ": the number of the fields is not that of the tracers");
    }
    kernel::CheckFields(caller, *mesh_, {QTRC.begin(), QTRC.end()});
    kernel::CheckFields(caller, *mesh_,
                        {&f.DDENS, &f.PRES, &f.Rtot, &f.CVtot, &f.CPtot, &f.Qdry, &f.DENS_hyd, &f.THERM_hyd});
    if (f.DRHOT != nullptr) kernel::CheckFields(caller, *mesh_, {f.DRHOT});

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) FixTracerMass(QTRC, f, n);
    atmosphere::CalcSpecificHeat(f.Qdry, f.Rtot, f.CVtot, f.CPtot, {QTRC.begin(), QTRC.end()}, thermo_);
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) CalcPressure(f, n);
    utility::Fence();
}

void NegativeFixer::FixTracerMass(const std::vector<MeshField3D*>& QTRC, const NegativeFixerFields& f, int n)
{
    constexpr Real TRC_EPS = 1.0e-128;
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const size_t Np = mesh_->RefElem3D().Np(), Ne = lmesh.Ne;
    const Real *const Gsqrt = lmesh.Gsqrt.data(), *const J = lmesh.J.data();
    const Real* const IntWeight_lgl = mesh_->RefElem3D().DeviceData().IntWeightLgl.data();
    const Real *const PRES = Val(f.PRES, n), *const Rtot = Val(f.Rtot, n), *const CVtot = Val(f.CVtot, n);
    const Real* const DENS_hyd = Val(f.DENS_hyd, n);
    Real *const DDENS = Val(f.DDENS, n), *const DDENS0 = Val(DDENS0_, n);
    Real *const InternalEn0 = Val(InternalEn0_, n), *const InternalEn = Val(InternalEn_, n);

    utility::ParallelFor(Np * Ne, [=](size_t i) {
        DDENS0[i] = DDENS[i];
        InternalEn0[i] = CVtot[i] * PRES[i] / Rtot[i];
        InternalEn[i] = InternalEn0[i];
    });
    // One kernel for each tracer: the number of the tracers is not known at compile time. The fields of the tracers
    // hold rho q until the density is final.
    for (size_t iq = 0; iq < QTRC.size(); ++iq) {
        Real* const q = Val(*QTRC[iq], n);
        const bool has_mass = thermo_[iq].mass;
        const Real CV = thermo_[iq].CV;
        utility::ParallelForWithSums(
            Np, Ne,
            [=](size_t p, size_t ke, Real& MASS0, Real& MASS1) {
                const size_t i = p + Np * ke;
                const Real int_w = Gsqrt[i] * J[i] * IntWeight_lgl[p], TRCMASS0 = (DENS_hyd[i] + DDENS0[i]) * q[i];
                MASS0 = int_w * TRCMASS0;
                MASS1 = int_w * std::max(TRC_EPS, TRCMASS0);
            },
            [=](size_t p, size_t ke, Real MASS0_elem, Real MASS1_elem) {
                const Real fac = std::max(MASS0_elem, 0.0) / MASS1_elem;
                const size_t i = p + Np * ke;
                const Real DENS = DENS_hyd[i] + DDENS0[i], TRCMASS0 = DENS * q[i];
                const Real TRCMASS1 = fac * std::max(TRC_EPS, TRCMASS0);
                q[i] = TRCMASS1;
                if (has_mass) {
                    const Real TEMP = InternalEn0[i] / (DENS * CVtot[i]);
                    DDENS[i] += TRCMASS1 - TRCMASS0;
                    InternalEn[i] += (TRCMASS1 - TRCMASS0) * CV * TEMP;
                }
            });
    }
    for (MeshField3D* tracer : QTRC) {
        Real* const q = Val(*tracer, n);
        utility::ParallelFor(Np * Ne, [=](size_t i) { q[i] /= DENS_hyd[i] + DDENS[i]; });
    }
}

void NegativeFixer::CalcPressure(const NegativeFixerFields& f, int n)
{
    const Real GRAV = common::Const().GRAV, PRES00 = common::Const().PRE00;
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const size_t Np = mesh_->RefElem3D().Np(), Ne = lmesh.Ne;
    const Real *const Gsqrt = lmesh.Gsqrt.data(), *const J = lmesh.J.data(), *const zlev = lmesh.zlev.data();
    const Real* const IntWeight_lgl = mesh_->RefElem3D().DeviceData().IntWeightLgl.data();
    const Real *const DDENS = Val(f.DDENS, n), *const DDENS0 = Val(DDENS0_, n);
    const Real *const InternalEn0 = Val(InternalEn0_, n), *const InternalEn = Val(InternalEn_, n);
    const Real *const Rtot = Val(f.Rtot, n), *const CVtot = Val(f.CVtot, n), *const CPtot = Val(f.CPtot, n);
    Real* const PRES = Val(f.PRES, n);

    utility::ParallelForWithSums(
        Np, Ne,
        [=](size_t p, size_t ke, Real& IntEn0, Real& IntEn) {
            const size_t i = p + Np * ke;
            const Real int_w = Gsqrt[i] * J[i] * IntWeight_lgl[p];
            IntEn0 = int_w * InternalEn0[i];
            IntEn = int_w * InternalEn[i];
        },
        [=](size_t p, size_t ke, Real IntEn0_elem, Real IntEn_elem) {
            const Real fac = IntEn0_elem / IntEn_elem;
            const size_t i = p + Np * ke;
            const Real PotentialEn_change = (DDENS[i] - DDENS0[i]) * GRAV * zlev[i];
            PRES[i] = (fac * InternalEn[i] - PotentialEn_change) * Rtot[i] / CVtot[i];
        });

    if (f.DRHOT == nullptr) return;
    Real* const DRHOT = Val(*f.DRHOT, n);
    const Real* const THERM_hyd = Val(f.THERM_hyd, n);
    utility::ParallelFor(Np * Ne, [=](size_t i) {
        DRHOT[i] = PRES00 / Rtot[i] * std::pow(PRES[i] / PRES00, CVtot[i] / CPtot[i]) - THERM_hyd[i];
    });
}

}  // namespace cloud
}  // namespace FElib
