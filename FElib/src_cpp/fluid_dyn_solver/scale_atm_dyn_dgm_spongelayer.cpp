#include "scale_atm_dyn_dgm_spongelayer.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using std::size_t;

AtmDynSpongeLayer::AtmDynSpongeLayer(const mesh::MeshBase3D& mesh, const SpongeLayerParams& params, Real dt)
    : mesh_(&mesh), tau_(params.wdamp_tau), height_(params.wdamp_height), hveldamp_(params.hveldamp)
{
    const auto invalid = [](const std::string& msg) { throw std::invalid_argument("AtmDynSpongeLayer: " + msg); };
    if (tau_ < 0.0) tau_ = 10.0 * dt;
    if (!(tau_ >= dt) || !(tau_ > 0.0)) invalid("SL_WDAMP_TAU must not be smaller than the time step");

    // The local meshes are not divided in the vertical: each has all the layers.
    const auto& elem = mesh.RefElem3D();
    const size_t np = static_cast<size_t>(elem.Np());
    const auto hslice = elem.Hslice();
    const size_t nh = hslice.extent(0), nv = hslice.extent(1);
    const Real pi = common::Const().PI;

    coef_.resize(static_cast<size_t>(mesh.LocalMeshNum()));
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lc = mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const size_t ne = static_cast<size_t>(lc.Ne()), nez = static_cast<size_t>(lc.NeZ()), ne2 = ne / nez;
        if (n == 0 && params.wdamp_layer > 0) {
            if (params.wdamp_layer > lc.NeZ()) invalid("SL_WDAMP_LAYER is larger than the number of the layers");
            height_ = pos(0, static_cast<size_t>(params.wdamp_layer - 1) * ne2, 2);
        }

        // the lowest layer of elements with a node above the height
        size_t kz0 = nez;
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t p = 0; p < np && ke / ne2 < kz0; ++p) {
                if (pos(p, ke, 2) > height_) kz0 = ke / ne2;
            }
        }
        auto& l = coef_[static_cast<size_t>(n)];
        l.ke0 = kz0 * ne2;
        l.ne = ne - l.ke0;
        if (l.ne == 0) continue;
        l.c = utility::DualArray<Real>(np * l.ne);
        const auto c = l.c.HostView<2>(np, l.ne);
        for (size_t i = 0; i < l.ne; ++i) {
            const size_t ke = l.ke0 + i, ke_top = (nez - 1) * ne2 + ke % ne2;
            for (size_t k = 0; k < nv; ++k) {
                for (size_t h = 0; h < nh; ++h) {
                    const size_t p = static_cast<size_t>(hslice(h, k));
                    const Real z = pos(p, ke, 2);
                    const Real ztop = pos(static_cast<size_t>(hslice(h, nv - 1)), ke_top, 2);
                    c(p, i) = z > height_
                                  ? 0.5 * (1.0 / tau_) * (1.0 - std::cos(pi * (z - height_) / (ztop - height_)))
                                  : 0.0;
                }
            }
        }
        l.c.UpdateDevice();
    }
}

utility::HostView<const AtmDynSpongeLayer::Real, 2> AtmDynSpongeLayer::Coef(int n) const
{
    const auto& l = coef_.at(static_cast<size_t>(n));
    return l.c.HostView<2>(static_cast<size_t>(mesh_->RefElem3D().Np()), l.ne);
}

void AtmDynSpongeLayer::AddTend(int n, utility::DeviceView<Real, 2> MOMX_dt, utility::DeviceView<Real, 2> MOMY_dt,
                                utility::DeviceView<Real, 2> MOMZ_dt, const data::LocalMeshField3D& MOMX,
                                const data::LocalMeshField3D& MOMY, const data::LocalMeshField3D& MOMZ) const
{
    const auto& l = coef_.at(static_cast<size_t>(n));
    const size_t np = static_cast<size_t>(mesh_->RefElem3D().Np()), ke0 = l.ke0, ne = l.ne;
    const auto add = [&](utility::DeviceView<Real, 2> dt, const data::LocalMeshField3D& mom) {
        if (&mom.Mesh() != &mesh_->LocalMesh(n) || dt.extent(0) != np || dt.extent(1) < ke0 + ne) {
            throw std::invalid_argument("AtmDynSpongeLayer::AddTend: invalid mesh or shape of an argument");
        }
        if (ne == 0) return;
        const auto c = l.c.DeviceView<2>(np, ne);
        const auto q = mom.DeviceData().val;
        utility::ParallelFor(np, ne, [=](size_t p, size_t i) { dt(p, ke0 + i) -= c(p, i) * q(p, ke0 + i); });
    };
    if (hveldamp_) {
        add(MOMX_dt, MOMX);
        add(MOMY_dt, MOMY);
    }
    add(MOMZ_dt, MOMZ);
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
