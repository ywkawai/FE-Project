#include "surface/scale_atm_phy_sf_simple_2d.hpp"

#include <stdexcept>

#include "mesh/scale_mesh_cubedspheredom2d.hpp"
#include "surface/scale_atm_phy_sf_kernel.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace surface {

using std::size_t;

namespace {

//! The state of the air and the surface in a local mesh, used in the kernel.
struct InputViews {
    kernel::FieldView U, V, W, TEMP, QV, SFC_DENS, SFC_PRES, ZLEV, SFC_TEMP;

    InputViews(const SfInput2D& in, const MeshField2D& SFC_TEMP_, int n)
        : U(in.U.Local(n).DeviceVal()),
          V(in.V.Local(n).DeviceVal()),
          W(in.W.Local(n).DeviceVal()),
          TEMP(in.TEMP.Local(n).DeviceVal()),
          QV(in.QV.Local(n).DeviceVal()),
          SFC_DENS(in.SFC_DENS.Local(n).DeviceVal()),
          SFC_PRES(in.SFC_PRES.Local(n).DeviceVal()),
          ZLEV(in.ZLEV.Local(n).DeviceVal()),
          SFC_TEMP(SFC_TEMP_.Local(n).DeviceVal())
    {
    }

    inline SfNodeState NodeState(size_t p, size_t ke) const
    {
        SfNodeState s;
        s.ATM_U = U(p, ke);
        s.ATM_V = V(p, ke);
        s.ATM_W = W(p, ke);
        s.ATM_TEMP = TEMP(p, ke);
        s.ATM_QV = QV(p, ke);
        s.SFC_DENS = SFC_DENS(p, ke);
        s.SFC_PRES = SFC_PRES(p, ke);
        s.SFC_TEMP = SFC_TEMP(p, ke);
        return s;
    }
};

}  // namespace

SfSimpleFlux2D::SfSimpleFlux2D(const mesh::MeshBase2D& mesh, const SfSimpleParams& params,
                               const atmosphere::HydrometeorTable& hydro,
                               const atmosphere::SaturationParams& saturation)
    : mesh_(&mesh), is_cubed_sphere_(false), RPlanet_(0.0),
      scheme_(params, hydro, atmosphere::Saturation(hydro.Type(), saturation))
{
    if (const auto* gm = dynamic_cast<const mesh::MeshCubedSphereDom2D*>(&mesh)) {
        is_cubed_sphere_ = true;
        RPlanet_ = gm->RPlanet();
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
    const bool is_cubed_sphere = is_cubed_sphere_;
    const Real RPlanet = RPlanet_;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const InputViews atm(in, SFC_TEMP, n);
        const kernel::FluxViews SFLX(flux, n);
        const auto SFLX_MW = MW.Local(n).DeviceVal();
        const auto pos_en = lmesh.DeviceData().pos_en;
        utility::ParallelFor(mesh_->RefElem2D().Np(), lmesh.Ne(), [=](size_t p, size_t ke) {
            const SfNodeState s = atm.NodeState(p, ke);
            const SfNodeFlux f = is_cubed_sphere
                                     ? CalcSfFluxCubedSphere(scheme, s, pos_en(p, ke, 0), pos_en(p, ke, 1),
                                                             RPlanet + atm.ZLEV(p, ke))
                                     : scheme(s);
            SFLX.Set(p, ke, f);
            SFLX_MW(p, ke) = f.MW;
        });
    }
    utility::Fence();
}

}  // namespace surface
}  // namespace FElib
