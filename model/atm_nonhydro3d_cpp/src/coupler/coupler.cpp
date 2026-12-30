/*
 * @par Description
 * See coupler.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "coupler/coupler.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField2D;
using data::VariableInfo;
using std::size_t;

namespace {

using V = OceanVars;

std::vector<VariableInfo> AtmBufferInfo()
{
    std::vector<VariableInfo> l;
    for (int i = 0; i < V::kAtmNum; ++i) l.push_back({i, "ATM" + std::to_string(i), "", "", 2, "XY", ""});
    return l;
}
std::vector<VariableInfo> OcnBufferInfo(int num)
{
    std::vector<VariableInfo> l;
    for (int i = 0; i < num; ++i) l.push_back({i, "OCN" + std::to_string(i), "", "", 2, "XY", ""});
    return l;
}

void CheckSameMesh(const mesh::MeshBase2D& a, const mesh::MeshBase2D& b)
{
    bool same = a.LocalMeshNum() == b.LocalMeshNum();
    for (int n = 0; same && n < a.LocalMeshNum(); ++n) {
        const auto pa = a.LocalMesh(n).pos_en(), pb = b.LocalMesh(n).pos_en();
        same = a.LocalMesh(n).Ne() == b.LocalMesh(n).Ne() && pa.extent(0) == pb.extent(0);
        if (!same) break;
        const size_t ne = static_cast<size_t>(a.LocalMesh(n).Ne());
        for (size_t d = 0; d < 2; ++d) {
            double scale = 0.0, diff = 0.0;
            for (size_t ke = 0; ke < ne; ++ke) {
                for (size_t p = 0; p < pa.extent(0); ++p) {
                    scale = std::max(scale, std::abs(pa(p, ke, d)));
                    diff = std::max(diff, std::abs(pa(p, ke, d) - pb(p, ke, d)));
                }
            }
            same = same && diff <= 1.0e-10 * scale;
        }
    }
    if (!same) {
        throw std::invalid_argument("Coupler: the horizontal meshes of the atmosphere (PARAM_ATMOS_MESH) and the ocean "
                                    "(PARAM_OCEAN_MESH) must be the same");
    }
}

//! Copies the interior, without a fence. The meshes may be different objects.
void Copy(MeshField2D& to, const MeshField2D& from)
{
    for (int n = 0; n < to.LocalMeshNum(); ++n) {
        const auto d = to.Local(n).DeviceData().val;
        const auto s = from.Local(n).DeviceData().val;
        utility::ParallelFor(d.extent(0), static_cast<size_t>(to.Local(n).Mesh().Ne()),
                             [=](size_t p, size_t ke) { d(p, ke) = s(p, ke); });
    }
}

}  // namespace

Coupler::Coupler(const mesh::MeshBase3D& atm_mesh, const mesh::MeshBase3D& ocn_mesh)
    : atm_mesh_(&atm_mesh), atm_(atm_mesh.Mesh2D(), AtmBufferInfo()), ocn_(ocn_mesh.Mesh2D(), OcnBufferInfo(kOcnNum))
{
    CheckSameMesh(atm_mesh.Mesh2D(), ocn_mesh.Mesh2D());
}

void Coupler::PutAtm(const AtmState& atm, bool countup)
{
    // the mean of the states: (mean * c1 + state) * c2
    const double c1 = atm_count_, c2 = 1.0 / (1.0 + c1);
    const auto hslice = atm_mesh_->RefElem3D().DeviceData().Hslice;
    for (int n = 0; n < atm_mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val; };
        const auto ddens = val(atm.DDENS), dens_hyd = val(atm.DENS_hyd), pres = val(atm.PRES), rtot = val(atm.Rtot);
        const auto momx = val(atm.MOMX), momy = val(atm.MOMY), momz = val(atm.MOMZ), qv = val(atm.QV);
        const auto sw = val(atm.SW_dn), lw = val(atm.LW_dn);
        const auto o_dens = val(atm_[V::ATM_SFC_DENS]), o_pres = val(atm_[V::ATM_SFC_PRES]);
        const auto o_temp = val(atm_[V::ATM_TEMP]), o_qv = val(atm_[V::ATM_QV]);
        const auto o_u = val(atm_[V::ATM_U]), o_v = val(atm_[V::ATM_V]), o_w = val(atm_[V::ATM_W]);
        const auto o_sw = val(atm_[V::ATM_SW_dn]), o_lw = val(atm_[V::ATM_LW_dn]), o_zlev = val(atm_[V::ATM_ZLEV]);
        const auto& lc = atm_mesh_->LocalMesh(n);
        const auto zlev = lc.DeviceData().zlev;
        utility::ParallelFor(o_dens.extent(0), static_cast<size_t>(lc.Ne2D()), [=](size_t h, size_t ke) {
            const size_t p0 = static_cast<size_t>(hslice(h, 0)), p1 = static_cast<size_t>(hslice(h, 1));
            const double dens = dens_hyd(p0, ke) + ddens(p0, ke);
            o_dens(h, ke) = (o_dens(h, ke) * c1 + dens) * c2;
            o_pres(h, ke) = (o_pres(h, ke) * c1 + pres(p0, ke)) * c2;
            o_temp(h, ke) = (o_temp(h, ke) * c1 + pres(p0, ke) / (dens * rtot(p0, ke))) * c2;
            o_w(h, ke) = (o_w(h, ke) * c1 + momz(p1, ke) / dens) * c2;
            o_u(h, ke) = (o_u(h, ke) * c1 + momx(p0, ke) / dens) * c2;
            o_v(h, ke) = (o_v(h, ke) * c1 + momy(p0, ke) / dens) * c2;
            o_qv(h, ke) = (o_qv(h, ke) * c1 + qv(p0, ke)) * c2;
            o_sw(h, ke) = (o_sw(h, ke) * c1 + sw(h, ke)) * c2;
            o_lw(h, ke) = (o_lw(h, ke) * c1 + lw(h, ke)) * c2;
            o_zlev(h, ke) = zlev(p1, ke) - zlev(p0, ke);
        });
    }
    utility::Fence();
    if (countup) ++atm_count_;
}

void Coupler::GetAtm(OceanVars& ocn)
{
    for (int i = 0; i < V::kAtmNum; ++i) Copy(ocn.AtmVars()[i], atm_[i]);
    utility::Fence();
    atm_count_ = 0;
}

void Coupler::PutOcean(OceanVars& ocn, bool countup)
{
    auto& f = ocn.SfcFluxes();
    // in the order of Ocn
    const MeshField2D* const state[kOcnNum] = {
        &ocn.Aux2DVars()[V::SFC_TEMP], &ocn.Aux2DVars()[V::SFC_ALB_VIS_dir], &f[V::SFLX_MW], &f[V::SFLX_MU],
        &f[V::SFLX_MV], &f[V::SFLX_SH], &f[V::SFLX_LH], &f[V::SFLX_QV]};
    const double c1 = ocn_count_, c2 = 1.0 / (1.0 + c1);
    for (int i = 0; i < kOcnNum; ++i) {
        for (int n = 0; n < ocn_[i].LocalMeshNum(); ++n) {
            const auto mean = ocn_[i].Local(n).DeviceData().val;
            const auto s = state[i]->Local(n).DeviceData().val;
            utility::ParallelFor(mean.extent(0), static_cast<size_t>(ocn_[i].Local(n).Mesh().Ne()),
                                 [=](size_t p, size_t ke) { mean(p, ke) = (mean(p, ke) * c1 + s(p, ke)) * c2; });
        }
    }
    utility::Fence();
    if (countup) ++ocn_count_;
}

void Coupler::GetSfc(const SfcState& sfc)
{
    // in the order of Ocn
    MeshField2D* const to[kOcnNum] = {&sfc.SFC_TEMP, &sfc.SFC_ALB, &sfc.MW, &sfc.MU,
                                      &sfc.MV,       &sfc.SH,      &sfc.LH, &sfc.QV};
    for (int i = 0; i < kOcnNum; ++i) Copy(*to[i], ocn_[i]);
    utility::Fence();
    ocn_count_ = 0;
}

}  // namespace ScaleDG
