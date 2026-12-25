#include "scale_atm_phy_sf_dgm_driver.hpp"

#include <stdexcept>

#include "mesh/scale_localmesh_3d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace surface {

using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("AtmPhySfDGMDriver: " + msg); }

}  // namespace

AtmPhySfDGMDriver::AtmPhySfDGMDriver(const mesh::MeshCubeDom3D& mesh, const DriverSfParams& params)
    : mesh_(&mesh), params_(params), lift_(static_cast<size_t>(mesh.RefElem3D().Np()))
{
    if (params.sfcflx_type == "CONST") {
        SfConstFlux(params.constant, 0.0);  // checks the parameters
    } else if (params.sfcflx_type != "SIMPLE") {
        Invalid("SFCFLX_TYPE is not supported: " + params.sfcflx_type);
    }
    const auto& elem = mesh.RefElem3D();
    const auto h2d = elem.IndexH2Dto3D();
    const size_t fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    const auto l = lift_.HostView();
    for (size_t p = 0; p < l.extent(0); ++p) l(p) = elem.Lift()(p, fp_btm + static_cast<size_t>(h2d(p)));
    lift_.UpdateDevice();
}

template <typename Scheme>
void AtmPhySfDGMDriver::CalcFluxImpl(const Scheme& scheme, const SfFluxes& flux, const MeshField2D& SFC_TEMP,
                                     const SfInput& in) const
{
    const auto elem = mesh_->RefElem3D().DeviceData();
    const auto hslice = elem.Hslice;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val; };
        const auto ddens = val(in.DDENS), momx = val(in.MOMX), momy = val(in.MOMY), dens_hyd = val(in.DENS_hyd),
                   pres = val(in.PRES), rtot = val(in.Rtot);
        const auto mu = val(flux.MU), mv = val(flux.MV), sh = val(flux.SH);
        const auto sfc_temp = val(SFC_TEMP);
        const size_t ne2d = static_cast<size_t>(mesh_->LocalMesh(n).Ne2D());
        // the elements at the surface are the first Ne2D ones
        utility::ParallelFor(elem.Nfp_v, ne2d, [=](size_t h, size_t ke) {
            const size_t p0 = static_cast<size_t>(hslice(h, 0)), p1 = static_cast<size_t>(hslice(h, 1));
            const Real dens0 = dens_hyd(p0, ke) + ddens(p0, ke), dens1 = dens_hyd(p1, ke) + ddens(p1, ke);
            const SfNodeState s{momx(p1, ke) / dens1, momy(p1, ke) / dens1, pres(p0, ke) / (rtot(p0, ke) * dens0),
                                dens0, sfc_temp(h, ke)};
            const SfNodeFlux f = scheme(s);
            mu(h, ke) = f.MU;
            mv(h, ke) = f.MV;
            sh(h, ke) = f.SH;
        });
    }
    utility::Fence();
}

void AtmPhySfDGMDriver::CalcFlux(const SfFluxes& flux, const MeshField2D& SFC_TEMP, const SfInput& in,
                                 Real nowsec) const
{
    for (const auto* f : {&in.DDENS, &in.MOMX, &in.MOMY, &in.DENS_hyd, &in.PRES, &in.Rtot}) {
        if (&f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
    if (&SFC_TEMP.Mesh() != &mesh_->Mesh2D()) Invalid("SFC_TEMP is not on the mesh");
    for (const auto* f : {&flux.MU, &flux.MV, &flux.SH}) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }
    if (params_.sfcflx_type == "CONST") {
        CalcFluxImpl(SfConstFlux(params_.constant, nowsec), flux, SFC_TEMP, in);
    } else {
        CalcFluxImpl(SfSimpleFlux(params_.simple), flux, SFC_TEMP, in);
    }
}

void AtmPhySfDGMDriver::AddTendency(MeshField3D& MOMX_tp, MeshField3D& MOMY_tp, MeshField3D& RHOH_p,
                                    const SfFluxes& flux) const
{
    for (const auto* f : {&MOMX_tp, &MOMY_tp, &RHOH_p}) {
        if (&f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
    for (const auto* f : {&flux.MU, &flux.MV, &flux.SH}) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }
    const auto elem = mesh_->RefElem3D().DeviceData();
    const auto h2d = elem.IndexH2Dto3D;
    const size_t fp_btm = elem.Nfp_h * elem.Nfaces_h;
    const Real* const lift = lift_.DeviceView().data();
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val; };
        const auto momx = val(MOMX_tp), momy = val(MOMY_tp), rhoh = val(RHOH_p);
        const auto mu = val(flux.MU), mv = val(flux.MV), sh = val(flux.SH);
        const auto m = mesh_->LocalMesh(n).DeviceData();
        const auto fscale = m.Fscale;
        const auto normal = m.normal_fn;
        const size_t ne2d = static_cast<size_t>(mesh_->LocalMesh(n).Ne2D());
        utility::ParallelFor(elem.Np, ne2d, [=](size_t p, size_t ke) {
            const size_t h = static_cast<size_t>(h2d(p));
            const Real c = lift[p] * fscale(fp_btm + h, ke) * normal(fp_btm + h, ke, 2);
            momx(p, ke) -= c * mu(h, ke);
            momy(p, ke) -= c * mv(h, ke);
            rhoh(p, ke) -= c * sh(h, ke);
        });
    }
    utility::Fence();
}

}  // namespace surface
}  // namespace FElib
