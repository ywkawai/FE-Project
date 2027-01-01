#include "scale_atm_dyn_dgm_spongelayer.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using std::size_t;

namespace {

[[noreturn]] void Invalid(const std::string& msg) { throw std::invalid_argument("AtmDynSpongeLayer: " + msg); }

Real GetWdampTau(const SpongeLayerParams& params, Real dt)
{
    const Real wdamp_tau = params.wdamp_tau < 0.0 ? 10.0 * dt : params.wdamp_tau;
    if (!(wdamp_tau >= dt) || !(wdamp_tau > 0.0)) Invalid("SL_WDAMP_TAU must not be smaller than the time step");
    return wdamp_tau;
}

//! The local meshes are not divided in the vertical, so any of them has all the layers.
Real GetWdampHeight(const SpongeLayerParams& params, const mesh::MeshBase3D& mesh)
{
    if (params.wdamp_layer <= 0 || mesh.LocalMeshNum() == 0) return params.wdamp_height;
    const mesh::LocalMesh3D& lmesh = mesh.LocalMesh(0);
    if (params.wdamp_layer > lmesh.NeZ()) Invalid("SL_WDAMP_LAYER is larger than the number of the layers");
    return lmesh.pos_en()(0, (params.wdamp_layer - 1) * lmesh.Ne2D(), 2);
}

//! The lowest layer of elements with a node above wdamp_height; NeZ if there is none.
int FindLowestLayer(const mesh::LocalMesh3D& lmesh, Real wdamp_height)
{
    const auto pos_en = lmesh.pos_en();
    for (int ke = 0; ke < lmesh.Ne(); ++ke) {  // from the bottom
        for (int p = 0; p < lmesh.RefElem3D().Np(); ++p) {
            if (pos_en(p, ke, 2) > wdamp_height) return ke / lmesh.Ne2D();
        }
    }
    return lmesh.NeZ();
}

}  // namespace

AtmDynSpongeLayer::AtmDynSpongeLayer(const mesh::MeshBase3D& mesh, const SpongeLayerParams& params, Real dt)
    : mesh_(&mesh),
      wdamp_tau_(GetWdampTau(params, dt)),
      wdamp_height_(GetWdampHeight(params, mesh)),
      hveldamp_flag_(params.hveldamp)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) layer_.push_back(CalcWdampCoef(mesh.LocalMesh(n)));
}

AtmDynSpongeLayer::Layer AtmDynSpongeLayer::CalcWdampCoef(const mesh::LocalMesh3D& lmesh) const
{
    const auto& elem = lmesh.RefElem3D();
    const int Np = elem.Np(), Ne2D = lmesh.Ne2D();
    Layer layer;
    layer.keS = FindLowestLayer(lmesh, wdamp_height_) * Ne2D;
    layer.Ne = lmesh.Ne() - layer.keS;
    if (layer.Ne == 0) return layer;

    const Real PI = common::Const().PI;
    const auto pos_en = lmesh.pos_en();
    const auto Hslice = elem.Hslice();
    layer.wdamp_coef = utility::DualArray<Real>(Np * layer.Ne);
    const auto wdamp_coef = layer.wdamp_coef.HostView<2>(Np, layer.Ne);
    for (int i = 0; i < layer.Ne; ++i) {
        const int ke = layer.keS + i;
        const int keZtop = (lmesh.NeZ() - 1) * Ne2D + ke % Ne2D;
        for (int p_z = 0; p_z < elem.Nnode_v(); ++p_z) {
            for (int p_h = 0; p_h < elem.Nfp_v(); ++p_h) {
                const int p = Hslice(p_h, p_z);
                const Real z = pos_en(p, ke, 2);
                const Real zTop = pos_en(Hslice(p_h, elem.Nnode_v() - 1), keZtop, 2);
                wdamp_coef(p, i) =
                    z > wdamp_height_ ? 0.5 * (1.0 / wdamp_tau_) *
                                            (1.0 - std::cos(PI * (z - wdamp_height_) / (zTop - wdamp_height_)))
                                      : 0.0;
            }
        }
    }
    layer.wdamp_coef.UpdateDevice();
    return layer;
}

utility::HostView<const Real, 2> AtmDynSpongeLayer::Coef(int n) const
{
    const Layer& layer = layer_.at(n);
    return layer.wdamp_coef.HostView<2>(mesh_->RefElem3D().Np(), layer.Ne);
}

void AtmDynSpongeLayer::AddTend(int n, const nonhydro3d::TendViews& dt, const nonhydro3d::PrgFields& prg) const
{
    const Layer& layer = layer_.at(n);
    const size_t Np = mesh_->RefElem3D().Np(), keS = layer.keS, Ne = layer.Ne;
    const auto add_damping = [&](utility::DeviceView<Real, 2> MOM_dt, const data::LocalMeshField3D& MOM_) {
        if (&MOM_.Mesh() != &mesh_->LocalMesh(n) || MOM_dt.extent(0) != Np || MOM_dt.extent(1) < keS + Ne) {
            throw std::invalid_argument("AtmDynSpongeLayer::AddTend: invalid mesh or shape of an argument");
        }
        if (Ne == 0) return;
        const auto wdamp_coef = layer.wdamp_coef.DeviceView<2>(Np, Ne);
        const auto MOM = MOM_.DeviceVal();
        utility::ParallelFor(Np, Ne, [=](size_t p, size_t i) {
            MOM_dt(p, keS + i) -= wdamp_coef(p, i) * MOM(p, keS + i);
        });
    };
    if (hveldamp_flag_) {
        add_damping(dt.MOMX_dt, prg.MOMX);
        add_damping(dt.MOMY_dt, prg.MOMY);
    }
    add_damping(dt.MOMZ_dt, prg.MOMZ);
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
