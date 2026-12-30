#include "radiation/scale_atm_phy_rd_dgm_simple.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <stdexcept>

#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace radiation {

using std::size_t;

namespace {

constexpr Real kP0 = 1.0e5;  //< of sigma in the optical depths [Pa]

void Invalid(const std::string& msg) { throw std::invalid_argument("RdSimple: " + msg); }

//! The coefficient of QV in the shortwave optical depth, for the optical depth tau above.
Real CoefSwQv(Real tau)
{
    const Real t = tau + 5.194e-1;
    return std::exp(1.887e-2 / (tau + 9.522e-3) + 1.603 / (t * t));
}

//! The node v of the element kz in a column.
struct ColumnNode {
    size_t base, Nh, NpNe2D;
    size_t operator()(size_t v, size_t kz) const { return base + Nh * v + NpNe2D * kz; }
};

template <typename Field>
auto Val(Field& f, int n)
{
    return f.Local(n).DeviceData().val.data();
}

}  // namespace

RdSimple::RdSimple(const mesh::MeshBase3D& mesh, const RdSimpleParams& p) : mesh_(&mesh), coef_{}
{
    if (!(p.pCO2 > 0.0)) Invalid("pCO2 must be positive");
    const Real ln_co2 = std::log(p.pCO2 / 360.0);
    coef_.diffusivity = p.diffusivity_factor;
    if (p.simple_rd_type == "Gray") {
        std::array<Real, 4> c;
        if (p.gray_params_type == "BO2013") {
            c = {0.8678, 1.0, 1997.9, 0.0};
        } else if (p.gray_params_type == "V2018") {
            c = {0.1627, 1.0, 1997.9, 0.17};
        } else if (p.gray_params_type == "USER") {
            c = p.gray_optdepth_lw;
        } else {
            Invalid("V2018_GRAY_OPTDEPTH_PARAMS_TYPE is not supported: " + p.gray_params_type);
        }
        coef_.gray = true;
        coef_.a_lw = c[0] * c[1] + c[3] * ln_co2;
        coef_.b_lw = c[2];
        coef_.frac[0] = 1.0;
    } else if (p.simple_rd_type == "LWbnd2+SWbnd1") {
        std::array<Real, 2> sw{5.96e-2, 2.9e-3};
        std::array<Real, 4> lw{0.1, 23.8, 254.0, 0.2023}, win{0.215, 1.4711e2, 1.0814e4, 0.0954};
        coef_.frac[0] = 0.6268;
        coef_.frac[1] = 0.3732;
        if (p.bnd_params_type == "USER") {
            sw = p.bnd_optdepth_sw;
            lw = p.bnd_optdepth_lw;
            win = p.bnd_optdepth_lw_window;
            coef_.frac[0] = 1.0 - p.bnd_lw_window_frac;
            coef_.frac[1] = p.bnd_lw_window_frac;
        } else if (p.bnd_params_type != "V2018") {
            Invalid("V2018_LWbnd2SWbnd1_OPTDEPTH_PARAMS_TYPE is not supported: " + p.bnd_params_type);
        }
        if (p.bnd_sw_kadd < 1) Invalid("V2018_LWbnd2SWbnd1_OPTDEPTH_SW_kadd must be positive");
        coef_.a_sw = sw[0] + sw[1] * ln_co2;
        coef_.a_lw = lw[0] + lw[3] * ln_co2;
        coef_.b_lw = lw[1];
        coef_.c_lw = lw[2];
        coef_.a_win = win[0] + win[3] * ln_co2;
        coef_.b_win = win[1];
        coef_.c_win = win[2];
        coef_.kadd = p.bnd_sw_kadd;
        coef_.qv_above = p.bnd_sw_qv_above_mot;
    } else {
        Invalid("SIMPLE_RD_TYPE is not supported: " + p.simple_rd_type);
    }
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        work_.emplace_back(static_cast<size_t>(mesh.RefElem3D().Np()) *
                           static_cast<size_t>(mesh.LocalMesh(n).Ne()) * 3);
    }
}

void RdSimple::CalcFlux(MeshField3D& FLX_net, const RdFluxes2D& sfc, const RdFluxes2D& toa, const RdInput& in,
                        const MeshField2D& SOLINS, const MeshField2D& SFC_TEMP, const MeshField2D& SFC_ALB)
{
    for (const MeshField3D* f : std::initializer_list<const MeshField3D*>{&FLX_net, &in.DDENS, &in.DENS_hyd,
                                                                          &in.PRES, &in.Rtot, in.QV}) {
        if (f != nullptr && &f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
    for (const MeshField2D* f : std::initializer_list<const MeshField2D*>{
             &sfc.LW_up, &sfc.LW_dn, &sfc.SW_up, &sfc.SW_dn, &toa.LW_up, &toa.LW_dn, &toa.SW_up, &toa.SW_dn, &SOLINS,
             &SFC_TEMP, &SFC_ALB}) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }

    const size_t nh = static_cast<size_t>(mesh_->RefElem3D().Nfp_v()),
                 nv = static_cast<size_t>(mesh_->RefElem3D().Nnode_v()), np = nh * nv;
    const Coef c = coef_;
    const int nbnd = c.gray ? 1 : 2;
    const Real stb = common::Const().STB;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lc = mesh_->LocalMesh(n);
        const size_t ne = static_cast<size_t>(lc.Ne()), ne2d = static_cast<size_t>(lc.Ne2D()), len = np * ne;
        const size_t nez = static_cast<size_t>(lc.NeZ());
        const Real *const ddens = Val(in.DDENS, n), *const dens_hyd = Val(in.DENS_hyd, n),
                   *const pres = Val(in.PRES, n), *const rtot = Val(in.Rtot, n),
                   *const qv = in.QV != nullptr ? Val(*in.QV, n) : nullptr;
        const Real *const solins = Val(SOLINS, n), *const sfc_temp = Val(SFC_TEMP, n), *const alb = Val(SFC_ALB, n);
        Real* const flx = Val(FLX_net, n);
        // of the layer between the nodes i and i + nh: transmissions in the longwave bands, and the source
        Real* const trans = work_[static_cast<size_t>(n)].DeviceData();
        Real* const src = trans + 2 * len;

        utility::ParallelFor(nh * (nv - 1), ne, [=](size_t p, size_t ke) {
            const size_t i = p + np * ke, j = i + nh;
            const Real t = 0.5 * (pres[i] / (rtot[i] * (dens_hyd[i] + ddens[i])) +
                                  pres[j] / (rtot[j] * (dens_hyd[j] + ddens[j])));
            const Real q = qv != nullptr ? 0.5 * (qv[i] + qv[j]) : 0.0;
            const Real dsig = std::max(pres[i] - pres[j], 0.0) / kP0;
            src[i] = stb * (t * t) * (t * t);
            if (c.gray) {
                trans[i] = std::exp(-c.diffusivity * ((c.a_lw + c.b_lw * q) * dsig));
            } else {
                trans[i] = std::exp(-c.diffusivity * ((c.a_lw + c.b_lw * std::log(c.c_lw * q + 1.0)) * dsig));
                trans[i + len] = std::exp(-c.diffusivity * ((c.a_win + q * (c.b_win + c.c_win * q)) * dsig));
            }
        });

        Real *const sfc_lw_up = Val(sfc.LW_up, n), *const sfc_lw_dn = Val(sfc.LW_dn, n),
             *const sfc_sw_up = Val(sfc.SW_up, n), *const sfc_sw_dn = Val(sfc.SW_dn, n);
        Real *const toa_lw_up = Val(toa.LW_up, n), *const toa_lw_dn = Val(toa.LW_dn, n),
             *const toa_sw_up = Val(toa.SW_up, n), *const toa_sw_dn = Val(toa.SW_dn, n);
        utility::ParallelFor(nh, ne2d, [=](size_t h, size_t ke2d) {
            const size_t h2d = h + nh * ke2d;
            const ColumnNode node{h + np * ke2d, nh, np * ne2d};

            // downward, from the top; flx is minus the downward flux
            Real lw[2] = {0.0, 0.0}, sw = solins[h2d], tau = 0.0;
            if (!c.gray) {
                const Real dsig = pres[node(nv - 1, nez - 1)] / kP0 / static_cast<Real>(c.kadd);
                for (int k = 0; k < c.kadd; ++k) tau += (c.a_sw + CoefSwQv(tau) * c.qv_above) * dsig;
                sw *= std::exp(-tau);
            }
            toa_lw_dn[h2d] = 0.0;
            toa_sw_dn[h2d] = sw;
            for (size_t kz = nez; kz-- > 0;) {
                flx[node(nv - 1, kz)] = -(lw[0] + lw[1] + sw);
                for (size_t v = nv - 1; v-- > 0;) {
                    const size_t i = node(v, kz);
                    for (int b = 0; b < nbnd; ++b) {
                        const Real tr = trans[i + len * static_cast<size_t>(b)];
                        lw[b] = lw[b] * tr + c.frac[b] * src[i] * (1.0 - tr);
                    }
                    if (!c.gray) {
                        const Real q = qv != nullptr ? 0.5 * (qv[i] + qv[i + nh]) : 0.0;
                        const Real dtau =
                            (c.a_sw + CoefSwQv(tau) * q) * (std::max(pres[i] - pres[i + nh], 0.0) / kP0);
                        sw *= std::exp(-dtau);
                        tau += dtau;
                    }
                    flx[i] = -(lw[0] + lw[1] + sw);
                }
            }
            sfc_lw_dn[h2d] = lw[0] + lw[1];
            sfc_sw_dn[h2d] = sw;

            // upward, from the surface; the shortwave radiation is not absorbed
            const Real ts = sfc_temp[h2d], emit = stb * (ts * ts) * (ts * ts);
            for (int b = 0; b < 2; ++b) lw[b] = c.frac[b] * emit;
            sw *= alb[h2d];
            sfc_lw_up[h2d] = lw[0] + lw[1];
            sfc_sw_up[h2d] = sw;
            for (size_t kz = 0; kz < nez; ++kz) {
                flx[node(0, kz)] += lw[0] + lw[1] + sw;
                for (size_t v = 0; v + 1 < nv; ++v) {
                    const size_t i = node(v, kz);
                    for (int b = 0; b < nbnd; ++b) {
                        const Real tr = trans[i + len * static_cast<size_t>(b)];
                        lw[b] = lw[b] * tr + c.frac[b] * src[i] * (1.0 - tr);
                    }
                    flx[i + nh] += lw[0] + lw[1] + sw;
                }
            }
            toa_lw_up[h2d] = lw[0] + lw[1];
            toa_sw_up[h2d] = sw;
        });
    }
    utility::Fence();
}

}  // namespace radiation
}  // namespace FElib
