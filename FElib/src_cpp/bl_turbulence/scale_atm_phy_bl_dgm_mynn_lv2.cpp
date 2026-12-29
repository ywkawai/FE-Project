#include "bl_turbulence/scale_atm_phy_bl_dgm_mynn_lv2.hpp"

#include <algorithm>
#include <cstddef>
#include <variant>

#include "common/scale_const.hpp"
#include "element/scale_element_operation.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace bl_turbulence {

using std::size_t;

namespace {

//! The variables whose vertical gradients are needed, in this order.
enum Var { kDENS, kMOMX, kMOMY, kRHOT, kRTOT, kVarNum };

//! The variable v at the node i of a local mesh.
struct NodeVars {
    const Real *ddens, *dens_hyd, *momx, *momy, *pt, *rtot;

    inline Real Dens(size_t i) const { return dens_hyd[i] + ddens[i]; }
};
struct DensAt {
    NodeVars q;
    size_t offset;
    inline Real operator()(size_t n) const { return q.Dens(offset + n); }
};
struct RhotAt {
    NodeVars q;
    size_t offset;
    inline Real operator()(size_t n) const { return q.Dens(offset + n) * q.pt[offset + n]; }
};
struct At {
    const Real* q;
    inline Real operator()(size_t n) const { return q[n]; }
};
//! The face terms of an element: those of the bottom and top faces begin at the face node is.
struct FaceAt {
    const Real* del;
    size_t is;
    inline Real operator()(size_t fp) const { return del[fp - is]; }
};

}  // namespace

AtmPhyBlDgmMynnLv2::AtmPhyBlDgmMynnLv2(const mesh::MeshBase3D& mesh, const MynnLv2Params& params)
    : mesh_(&mesh), params_(params)
{
    int ne_max = 0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) ne_max = std::max(ne_max, mesh.LocalMesh(n).Ne());
    jump_ = utility::DualArray<Real>(2 * static_cast<size_t>(mesh.RefElem3D().Nfp_v()) * kVarNum *
                                     static_cast<size_t>(ne_max));
}

void AtmPhyBlDgmMynnLv2::CalVViscDiffCoef(data::MeshField3D& Nu, data::MeshField3D& Kh, data::MeshField3D& TKE,
                                          const MynnLv2Input& in, fluid_dyn_solver::ElemOpRef op)
{
    const auto& c = common::Const();
    const Real grav = c.GRAV, eps = c.EPS, karman = c.KARMAN, l_inf = params_.L_INF, l_min = params_.L_MIN;
    const MynnLv2Closure closure;
    const auto& elem = mesh_->RefElem3D();
    const size_t nh2 = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v()), np = nh2 * nv;
    const size_t is = static_cast<size_t>(elem.NfpTot()) - 2 * nh2;  // the first node of the bottom face
    const size_t nfpv = 2 * nh2;
    Real* const jump = jump_.DeviceData();

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val.data(); };
        const NodeVars q{val(in.DDENS), val(in.DENS_hyd), val(in.MOMX), val(in.MOMY), val(in.PT), val(in.Rtot)};
        Real *const nu = Nu.Local(n).DeviceData().val.data(), *const kh = Kh.Local(n).DeviceData().val.data(),
                    *const tke = TKE.Local(n).DeviceData().val.data();
        const auto m = mesh_->LocalMesh(n).DeviceData();
        const size_t ne2d = m.Ne2D;

        // (the central value - the inner value) of the variables at the bottom and top faces
        utility::ParallelFor(nfpv, m.Ne, [=](size_t h, size_t ke) {
            const size_t fp = is + h;
            const size_t iM = static_cast<size_t>(m.VMapM(fp, ke)), iP = static_cast<size_t>(m.VMapP(fp, ke));
            const Real f = 0.5 * m.Fscale(fp, ke) * m.normal_fn(fp, ke, 2);
            const Real densM = q.Dens(iM), densP = q.Dens(iP);
            Real* const d = jump + h + nfpv * kVarNum * ke;
            d[nfpv * kDENS] = f * (densP - densM);
            d[nfpv * kMOMX] = f * (q.momx[iP] - q.momx[iM]);
            d[nfpv * kMOMY] = f * (q.momy[iP] - q.momy[iM]);
            d[nfpv * kRHOT] = f * (densP * q.pt[iP] - densM * q.pt[iM]);
            d[nfpv * kRTOT] = f * (q.rtot[iP] - q.rtot[iM]);
        });

        const auto body = [=](const auto& o, size_t ij, size_t k, size_t ke) {
            const size_t i = ij % o.nh, j = ij / o.nh, p = ij + k * nh2, e = np * ke, a = p + e;
            const Real e33 = m.Escale(p, ke, 2, 2);
            const Real* const d = jump + nfpv * kVarNum * ke;
            const Real dens_z =
                e33 * o.Dz(DensAt{q, e}, i, j, k) + o.LiftVertical(FaceAt{d + nfpv * kDENS, is}, i, j, k);
            const Real momx_z =
                e33 * o.Dz(At{q.momx + e}, i, j, k) + o.LiftVertical(FaceAt{d + nfpv * kMOMX, is}, i, j, k);
            const Real momy_z =
                e33 * o.Dz(At{q.momy + e}, i, j, k) + o.LiftVertical(FaceAt{d + nfpv * kMOMY, is}, i, j, k);
            const Real rhot_z =
                e33 * o.Dz(RhotAt{q, e}, i, j, k) + o.LiftVertical(FaceAt{d + nfpv * kRHOT, is}, i, j, k);
            const Real rtot_z =
                e33 * o.Dz(At{q.rtot + e}, i, j, k) + o.LiftVertical(FaceAt{d + nfpv * kRTOT, is}, i, j, k);

            const Real rdens = 1.0 / q.Dens(a);
            const Real u_z = (momx_z - q.momx[a] * rdens * dens_z) * rdens;
            const Real v_z = (momy_z - q.momy[a] * rdens * dens_z) * rdens;
            const Real pt_z = (rhot_z - q.pt[a] * dens_z) * rdens;
            const Real N2 = grav * (pt_z / q.pt[a] + rtot_z / q.rtot[a]);
            const size_t ke2 = ke % ne2d;
            const Real g11 = m.G_ij(ij, ke2, 0, 0), g12 = m.G_ij(ij, ke2, 0, 1), g22 = m.G_ij(ij, ke2, 1, 1);
            const Real gam = m.gam(p, ke);
            const Real S2 = gam * gam * (g11 * u_z * u_z + 2.0 * g12 * u_z * v_z + g22 * v_z * v_z);
            const auto s = closure.Calc(N2 / (S2 > eps ? S2 : eps));

            // the mixing length; the height is at least a half of the mean node spacing of the lowest element
            const Real zsfc = m.zlev(ij, ke2), z = m.zlev(p, ke) - zsfc;
            const Real zmin = (m.zlev(ij + nh2 * (nv - 1), ke2) - zsfc) / static_cast<Real>(nv) * 0.5;
            const Real kz = karman * (z > zmin ? z : zmin);
            const Real l = kz * l_inf / (kz + l_inf > l_min ? kz + l_inf : l_min);

            const Real q2 = MynnLv2Closure::B1 * l * l * s.S_M * (1.0 - s.Rf > 0.0 ? 1.0 - s.Rf : 0.0) * S2;
            const Real lq = l * std::sqrt(q2);
            tke[a] = 0.5 * q2;
            nu[a] = lq * s.S_M;
            kh[a] = lq * s.S_H;
        };
        std::visit(
            [&](const auto* o) {
                element::operation_detail::ForEachNode(o->DeviceOp(), m.Ne, utility::kQueueDefault, body);
            },
            op);
    }
    utility::Fence();
}

}  // namespace bl_turbulence
}  // namespace FElib
