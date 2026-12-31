#include "surface/scale_atm_phy_sf_simple_2d.hpp"

#include <stdexcept>

#include "mesh/scale_mesh_cubedspheredom2d.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace surface {

using std::size_t;

SfSimpleFlux2D::SfSimpleFlux2D(const mesh::MeshBase2D& mesh, const SfSimpleParams& params,
                               const atmosphere::HydrometeorTable& hydro,
                               const atmosphere::SaturationParams& saturation)
    : mesh_(&mesh), cubed_sphere_(false), rplanet_(0.0),
      scheme_(params, hydro, atmosphere::Saturation(hydro.Type(), saturation))
{
    if (const auto* gm = dynamic_cast<const mesh::MeshCubedSphereDom2D*>(&mesh)) {
        cubed_sphere_ = true;
        rplanet_ = gm->RPlanet();
    }
}

void SfSimpleFlux2D::CalcFlux(const SfFluxes& flux, MeshField2D& MW, const MeshField2D& SFC_TEMP,
                              const SfInput2D& in) const
{
    for (const MeshField2D* f : {&in.U, &in.V, &in.W, &in.TEMP, &in.QV, &in.SFC_DENS, &in.SFC_PRES, &in.ZLEV,
                                 &SFC_TEMP}) {
        if (&f->Mesh() != mesh_) throw std::invalid_argument("SfSimpleFlux2D: an input field is not on the mesh");
    }
    for (const MeshField2D* f : {&flux.MU, &flux.MV, &flux.SH, &flux.LH, &flux.QV, &MW}) {
        if (&f->Mesh() != mesh_) throw std::invalid_argument("SfSimpleFlux2D: a flux is not on the mesh");
    }
    const SfSimpleFlux scheme = scheme_;
    const bool cubed_sphere = cubed_sphere_;
    const Real rplanet = rplanet_;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val; };
        const auto u = val(in.U), v = val(in.V), w = val(in.W), temp = val(in.TEMP), qv = val(in.QV),
                   sfc_dens = val(in.SFC_DENS), sfc_pres = val(in.SFC_PRES), zlev = val(in.ZLEV),
                   sfc_temp = val(SFC_TEMP);
        const auto mu = val(flux.MU), mv = val(flux.MV), sh = val(flux.SH), lh = val(flux.LH), fqv = val(flux.QV),
                   mw = val(MW);
        const auto pos_en = mesh_->LocalMesh(n).DeviceData().pos_en;
        utility::ParallelFor(mu.extent(0), static_cast<size_t>(mesh_->LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            const SfNodeState s{u(p, ke),        v(p, ke),  temp(p, ke),     sfc_dens(p, ke),
                                sfc_temp(p, ke), qv(p, ke), sfc_pres(p, ke), w(p, ke)};
            const SfNodeFlux f = cubed_sphere ? CalcSfFluxCubedSphere(scheme, s, pos_en(p, ke, 0), pos_en(p, ke, 1),
                                                                      rplanet + zlev(p, ke))
                                              : scheme(s);
            mu(p, ke) = f.MU;
            mv(p, ke) = f.MV;
            sh(p, ke) = f.SH;
            lh(p, ke) = f.LH;
            fqv(p, ke) = f.QV;
            mw(p, ke) = f.MW;
        });
    }
    utility::Fence();
}

}  // namespace surface
}  // namespace FElib
