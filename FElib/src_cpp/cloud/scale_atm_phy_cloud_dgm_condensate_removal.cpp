#include "cloud/scale_atm_phy_cloud_dgm_condensate_removal.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "cloud/scale_atm_phy_cloud_dgm_kernel.hpp"
#include "element/scale_element_line.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using kernel::CheckFields;
using kernel::HeatCapacity;
using kernel::MassViews;
using kernel::Val;
using std::size_t;

CondensateRemoval::CondensateRemoval(const mesh::MeshBase3D& mesh, const atmosphere::HydrometeorTable& hydro,
                                     int nwaters, int nices)
    : mesh_(&mesh), hydro_(hydro), nwaters_(nwaters), nices_(nices)
{
    if (nwaters < 0 || nices < 0) {
        throw std::invalid_argument("CondensateRemoval: wrong number of the hydrometeors");
    }
    const element::LineElement elem1D(mesh.RefElem3D().PolyOrder_v(), true);
    IntWeight_v_ = utility::DualArray<Real>(elem1D.Np());
    for (int pz = 0; pz < elem1D.Np(); ++pz) IntWeight_v_.HostData()[pz] = elem1D.IntWeightLgl()(pz);
    IntWeight_v_.UpdateDevice();
}

void CondensateRemoval::Apply(const SedimentationState& s, MeshField2D& SFLX_rain, MeshField2D& SFLX_snow,
                              MeshField2D& SFLX_ENGI, const MeshField3D& TEMP, Real dt) const
{
    const std::string caller = "CondensateRemoval";
    const int QHA = nwaters_ + nices_;
    if (s.RHOQ.size() != size_t(QHA)) {
        throw std::invalid_argument(caller + ": the number of the fields is not that of the hydrometeors");
    }
    CheckFields(caller, *mesh_, {s.RHOQ.begin(), s.RHOQ.end()});
    CheckFields(caller, *mesh_, {&s.DENS, &s.CPtot, &s.CVtot, &s.RHOE, &TEMP});
    kernel::CheckFields2D(caller, *mesh_, {&SFLX_rain, &SFLX_snow, &SFLX_ENGI});

    const auto& elem = mesh_->RefElem3D();
    const size_t Nfp_v = elem.Nfp_v(), Nnode_v = elem.Nnode_v(), Np = elem.Np();
    const Real* const IntWeight_v = IntWeight_v_.DeviceData();
    const Real rdt = 1.0 / dt;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto lmesh = mesh_->LocalMesh(n).DeviceData();
        const auto zlev = lmesh.zlev;
        const size_t Ne2D = lmesh.Ne2D, NeZ = lmesh.NeZ, len = Np * lmesh.Ne;
        const MassViews mass{Val(s.DENS, n), Val(s.CPtot, n), Val(s.CVtot, n)};
        const Real* const temp = Val(TEMP, n);
        Real *const RHOE = Val(s.RHOE, n), *const sflx_engi = Val(SFLX_ENGI, n);

        kernel::MultiplyHeatByDens(mass, len);
        for (int iq = 0; iq < QHA; ++iq) {
            const bool is_ice = iq >= nwaters_;
            const HeatCapacity heat = kernel::GetHeatCapacity(hydro_, is_ice);
            Real *const RHOQ = Val(*s.RHOQ[iq], n), *const sflx = Val(is_ice ? SFLX_snow : SFLX_rain, n);

            // the vertical integrals of the mass and the internal energy, from the top
            utility::ParallelFor(Nfp_v, Ne2D, [=](size_t p2D, size_t ke2D) {
                Real precip_mass = 0.0, precip_energy = 0.0;
                for (size_t ke_z = NeZ; ke_z-- > 0;) {
                    const size_t ke = ke2D + Ne2D * ke_z;
                    const Real dz = zlev(p2D + Nfp_v * (Nnode_v - 1), ke) - zlev(p2D, ke);
                    for (size_t pz = Nnode_v; pz-- > 0;) {
                        const size_t i = p2D + Nfp_v * pz + Np * ke;
                        const Real dmass = 0.5 * IntWeight_v[pz] * dz * RHOQ[i];
                        precip_mass += dmass;
                        precip_energy += dmass * heat.CV * temp[i];
                    }
                }
                sflx[p2D + Nfp_v * ke2D] -= precip_mass * rdt;
                sflx_engi[p2D + Nfp_v * ke2D] -= precip_energy * rdt;
            });
            utility::ParallelFor(len, [=](size_t i) {
                const Real dDENS = -RHOQ[i];
                RHOQ[i] = 0.0;
                mass.Add(i, dDENS, heat);
                RHOE[i] += dDENS * heat.CV * temp[i];
            });
        }
        kernel::DivideHeatByDens(mass, len);
    }
    utility::Fence();
}

void CondensateRemoval::CalcMomentumTendency(const MomentumTends& tend, const MomentumFields& mom,
                                             const MeshField3D& DENS_t, const MeshField3D& DENS) const
{
    const std::vector<MeshField3D*> MOM_t{&tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t};
    const std::vector<const MeshField3D*> MOM{&mom.MOMX, &mom.MOMY, &mom.MOMZ};
    CheckFields("CondensateRemoval", *mesh_, {MOM_t.begin(), MOM_t.end()});
    CheckFields("CondensateRemoval", *mesh_, MOM);
    CheckFields("CondensateRemoval", *mesh_, {&DENS_t, &DENS});

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const Real *const dens_t = Val(DENS_t, n), *const dens = Val(DENS, n);
        for (int c = 0; c < 3; ++c) {
            Real* const mom_t = Val(*MOM_t[c], n);
            const Real* const mom_c = Val(*MOM[c], n);
            utility::ParallelFor(kernel::NodeNum(*mesh_, n),
                                 [=](size_t i) { mom_t[i] = dens_t[i] / dens[i] * mom_c[i]; });
        }
    }
    utility::Fence();
}

}  // namespace cloud
}  // namespace FElib
