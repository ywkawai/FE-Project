#include "cloud/scale_atm_phy_cloud_dgm_condensate_removal.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "element/scale_element_line.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("CondensateRemoval: " + msg); }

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

void Check(const mesh::MeshBase3D& mesh, const std::vector<const MeshField3D*>& fields)
{
    for (const MeshField3D* f : fields) {
        if (f == nullptr || &f->Mesh() != &mesh) Invalid("a field is not on the mesh");
    }
}

}  // namespace

CondensateRemoval::CondensateRemoval(const mesh::MeshBase3D& mesh, const atmosphere::HydrometeorTable& hydro,
                                     int nwaters, int nices)
    : mesh_(&mesh), hydro_(hydro), nwaters_(nwaters), nices_(nices)
{
    if (nwaters < 0 || nices < 0) Invalid("wrong number of the hydrometeors");
    const element::LineElement line(mesh.RefElem3D().PolyOrder_v(), true);
    const size_t nv = static_cast<size_t>(line.Np());
    wv_ = utility::DualArray<Real>(nv);
    for (size_t v = 0; v < nv; ++v) wv_.HostData()[v] = line.IntWeightLgl()(v);
    wv_.UpdateDevice();
}

void CondensateRemoval::Apply(const SedimentationState& s, MeshField2D& SFLX_rain, MeshField2D& SFLX_snow,
                              MeshField2D& SFLX_ENGI, const MeshField3D& TEMP, Real dt) const
{
    const size_t nq = static_cast<size_t>(nwaters_ + nices_);
    if (s.RHOQ.size() != nq) Invalid("the number of the fields is not that of the hydrometeors");
    Check(*mesh_, {s.RHOQ.begin(), s.RHOQ.end()});
    Check(*mesh_, {&s.DENS, &s.CPtot, &s.CVtot, &s.RHOE, &TEMP});
    for (const MeshField2D* f : {&SFLX_rain, &SFLX_snow, &SFLX_ENGI}) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }

    const auto& elem = mesh_->RefElem3D();
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v()), np = nh * nv;
    const Real* const wv = wv_.DeviceData();
    const Real rdt = 1.0 / dt;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto m = mesh_->LocalMesh(n).DeviceData();
        const auto zlev = m.zlev;
        const size_t ne = m.Ne, ne2d = m.Ne2D, nez = m.NeZ;
        Real *const dens = Val(s.DENS, n), *const rhoe = Val(s.RHOE, n);
        Real *const cptot = Val(s.CPtot, n), *const cvtot = Val(s.CVtot, n);  // times the density in the loop
        Real* const sflx_e = Val(SFLX_ENGI, n);
        const Real* const temp = Val(TEMP, n);
        utility::ParallelFor(np * ne, [=](size_t i) {
            cptot[i] *= dens[i];
            cvtot[i] *= dens[i];
        });
        for (size_t iq = 0; iq < nq; ++iq) {
            const bool ice = iq >= static_cast<size_t>(nwaters_);
            const Real cp = ice ? hydro_.CP_ICE : hydro_.CP_WATER, cv = ice ? hydro_.CV_ICE : hydro_.CV_WATER;
            Real* const rhoq = Val(*s.RHOQ[iq], n);
            Real* const sflx = Val(ice ? SFLX_snow : SFLX_rain, n);
            utility::ParallelFor(nh, ne2d, [=](size_t h, size_t ke2) {
                Real mass = 0.0, engi = 0.0;
                for (size_t kz = nez; kz-- > 0;) {
                    const size_t ke = ke2 + ne2d * kz;
                    const Real dz = zlev(h + nh * (nv - 1), ke) - zlev(h, ke);
                    for (size_t v = nv; v-- > 0;) {
                        const size_t i = h + nh * v + np * ke;
                        const Real w = 0.5 * wv[v] * dz * rhoq[i];
                        mass += w;
                        engi += w * cv * temp[i];
                    }
                }
                sflx[h + nh * ke2] -= mass * rdt;
                sflx_e[h + nh * ke2] -= engi * rdt;
            });
            utility::ParallelFor(np * ne, [=](size_t i) {
                const Real q = rhoq[i];
                rhoq[i] = 0.0;
                dens[i] -= q;
                cptot[i] -= cp * q;
                cvtot[i] -= cv * q;
                rhoe[i] -= q * cv * temp[i];
            });
        }
        utility::ParallelFor(np * ne, [=](size_t i) {
            cptot[i] /= dens[i];
            cvtot[i] /= dens[i];
        });
    }
    utility::Fence();
}

void CondensateRemoval::CalcMomentumTendency(MeshField3D& MOMX_t, MeshField3D& MOMY_t, MeshField3D& MOMZ_t,
                                             const MeshField3D& DENS_t, const MeshField3D& DENS,
                                             const MeshField3D& MOMX, const MeshField3D& MOMY,
                                             const MeshField3D& MOMZ) const
{
    Check(*mesh_, {&MOMX_t, &MOMY_t, &MOMZ_t, &DENS_t, &DENS, &MOMX, &MOMY, &MOMZ});
    MeshField3D* const out[3] = {&MOMX_t, &MOMY_t, &MOMZ_t};
    const MeshField3D* const in[3] = {&MOMX, &MOMY, &MOMZ};
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const size_t len = static_cast<size_t>(mesh_->RefElem3D().Np() * mesh_->LocalMesh(n).Ne());
        const Real *const dens_t = Val(DENS_t, n), *const dens = Val(DENS, n);
        for (int c = 0; c < 3; ++c) {
            Real* const mom_t = Val(*out[c], n);
            const Real* const mom = Val(*in[c], n);
            utility::ParallelFor(len, [=](size_t i) { mom_t[i] = dens_t[i] / dens[i] * mom[i]; });
        }
    }
    utility::Fence();
}

}  // namespace cloud
}  // namespace FElib
