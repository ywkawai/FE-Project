#include "radiation/scale_atm_phy_rd_dgm_simple.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "common/scale_const.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace radiation {

using std::size_t;

namespace {

constexpr Real P0 = 1.0e5;  // of sigma in the optical depths [Pa]

void Invalid(const std::string& msg) { throw std::invalid_argument("RdSimple: " + msg); }

RdOptDepth GetOptDepthGray(const RdSimpleParams& params)
{
    std::array<Real, 4> eq5;  // A, mu, B, C
    if (params.gray_params_type == "BO2013") {
        eq5 = {0.8678, 1.0, 1997.9, 0.0};
    } else if (params.gray_params_type == "V2018") {
        eq5 = {0.1627, 1.0, 1997.9, 0.17};
    } else if (params.gray_params_type == "USER") {
        eq5 = params.gray_optdepth_lw;
    } else {
        Invalid("V2018_GRAY_OPTDEPTH_PARAMS_TYPE is not supported: " + params.gray_params_type);
    }
    const Real ln_CO2ov360ppm = std::log(params.pCO2 / 360.0);

    RdOptDepth optdep{};
    optdep.is_gray = true;
    optdep.a_lw = eq5[0] * eq5[1] + eq5[3] * ln_CO2ov360ppm;
    optdep.b_lw = eq5[2];
    optdep.FRAC_LW[0] = 1.0;
    optdep.diffFactor = params.diffusivity_factor;
    return optdep;
}

RdOptDepth GetOptDepthLWbnd2SWbnd1(const RdSimpleParams& params)
{
    std::array<Real, 2> eq6a{5.96e-2, 2.9e-3};                       // a_sw, c_sw
    std::array<Real, 4> eq7a{0.1, 23.8, 254.0, 0.2023};              // a_lw, b_lw, c_lw, d_lw
    std::array<Real, 4> eq7b{0.215, 1.4711e2, 1.0814e4, 0.0954};     // a_win, b_win, c_win, d_win
    std::array<Real, 2> FRAC_LW{0.6268, 0.3732};
    if (params.bnd_params_type == "USER") {
        eq6a = params.bnd_optdepth_sw;
        eq7a = params.bnd_optdepth_lw;
        eq7b = params.bnd_optdepth_lw_window;
        FRAC_LW = {1.0 - params.bnd_lw_window_frac, params.bnd_lw_window_frac};
    } else if (params.bnd_params_type != "V2018") {
        Invalid("V2018_LWbnd2SWbnd1_OPTDEPTH_PARAMS_TYPE is not supported: " + params.bnd_params_type);
    }
    if (params.bnd_sw_kadd < 1) Invalid("V2018_LWbnd2SWbnd1_OPTDEPTH_SW_kadd must be positive");
    const Real ln_CO2ov360ppm = std::log(params.pCO2 / 360.0);

    RdOptDepth optdep{};
    optdep.is_gray = false;
    optdep.a_sw = eq6a[0] + eq6a[1] * ln_CO2ov360ppm;
    optdep.a_lw = eq7a[0] + eq7a[3] * ln_CO2ov360ppm;
    optdep.b_lw = eq7a[1];
    optdep.c_lw = eq7a[2];
    optdep.a_win = eq7b[0] + eq7b[3] * ln_CO2ov360ppm;
    optdep.b_win = eq7b[1];
    optdep.c_win = eq7b[2];
    optdep.FRAC_LW[0] = FRAC_LW[0];
    optdep.FRAC_LW[1] = FRAC_LW[1];
    optdep.diffFactor = params.diffusivity_factor;
    optdep.kadd = params.bnd_sw_kadd;
    optdep.QV_above_MOT = params.bnd_sw_qv_above_mot;
    return optdep;
}

RdOptDepth GetOptDepth(const RdSimpleParams& params)
{
    if (!(params.pCO2 > 0.0)) Invalid("pCO2 must be positive");
    if (params.simple_rd_type == "Gray") return GetOptDepthGray(params);
    if (params.simple_rd_type != "LWbnd2+SWbnd1") {
        Invalid("SIMPLE_RD_TYPE is not supported: " + params.simple_rd_type);
    }
    return GetOptDepthLWbnd2SWbnd1(params);
}

template <typename Field>
auto Val(Field& f, int n)
{
    return f.Local(n).DeviceVal().data();
}

struct MeshSizes {
    size_t Nfp_v, Nnode_v, Np, Ne2D, NeZ, Ne;
};

//! The state in a local mesh. The index i is that of a node, p + Np * ke.
struct AtmosViews {
    const Real *DDENS, *DENS_hyd, *PRES, *Rtot;
    const Real* QV;  // nullptr: dry

    inline Real TEMP(size_t i) const { return PRES[i] / (Rtot[i] * (DENS_hyd[i] + DDENS[i])); }
};

//! The layer between the nodes i (bottom) and i + Nfp_v (top) has the index i.
struct LayerViews {
    AtmosViews atm;
    Real* trans_lw[2];  // transmission in the longwave bands
    Real* Src;          // source of the longwave radiation, sigma_SB T^4
    size_t Nfp_v;

    inline Real QV(size_t i) const { return atm.QV != nullptr ? 0.5 * (atm.QV[i] + atm.QV[i + Nfp_v]) : 0.0; }
    inline Real TEMP(size_t i) const { return 0.5 * (atm.TEMP(i) + atm.TEMP(i + Nfp_v)); }
    inline Real dsig(size_t i) const { return std::max(atm.PRES[i] - atm.PRES[i + Nfp_v], 0.0) / P0; }
};

//! The node p_z of the element ke_z in a column.
struct ColumnNode {
    size_t base, Nfp_v, NpNe2D;
    inline size_t operator()(size_t p_z, size_t ke_z) const { return base + Nfp_v * p_z + NpNe2D * ke_z; }
};

//! The fluxes in one direction at a level of a column.
struct ColumnFlux {
    Real lw[2];  // in the longwave bands
    Real sw;

    inline Real lw_tot() const { return lw[0] + lw[1]; }
    inline Real tot() const { return lw[0] + lw[1] + sw; }

    //! The longwave fluxes after the layer i.
    inline void PassLayerLW(const LayerViews& layer, size_t i, const RdOptDepth& optdep)
    {
        for (int bnd_i = 0; bnd_i < (optdep.is_gray ? 1 : 2); ++bnd_i) {
            const Real trans_lw = layer.trans_lw[bnd_i][i];
            lw[bnd_i] = lw[bnd_i] * trans_lw + optdep.FRAC_LW[bnd_i] * layer.Src[i] * (1.0 - trans_lw);
        }
    }
};

//! The transmissions and the source of the longwave radiation.
void CalcLayersLW(const LayerViews& layer, const RdOptDepth& optdep, const MeshSizes& size)
{
    const Real STB = common::Const().STB, D = optdep.diffFactor;
    const size_t Np = size.Np;
    utility::ParallelFor(size.Nfp_v * (size.Nnode_v - 1), size.Ne, [=](size_t p, size_t ke) {
        const size_t i = p + Np * ke;
        const Real temp = layer.TEMP(i), qv = layer.QV(i), dsig = layer.dsig(i);
        layer.Src[i] = STB * (temp * temp) * (temp * temp);
        if (optdep.is_gray) {
            layer.trans_lw[0][i] = std::exp(-D * optdep.DtauGray(qv, dsig));
        } else {
            layer.trans_lw[0][i] = std::exp(-D * optdep.DtauLW(qv, dsig));
            layer.trans_lw[1][i] = std::exp(-D * optdep.DtauWindow(qv, dsig));
        }
    });
}

//! The arguments of CalcColumns in a local mesh.
struct ColumnViews {
    LayerViews layer;
    RdOptDepth optdep;
    MeshSizes size;
    Real* FLX_net;

    //! Integrates the downward fluxes from the top; FLX_net = - (downward flux).
    //! @param flux (in) at the top of the atmosphere, (out) at the surface.
    //! @return the shortwave flux at the model top.
    inline Real CalcDownward(const ColumnNode& node, ColumnFlux& flux) const
    {
        Real tau_sw = 0.0;
        if (!optdep.is_gray) {  // the layers above the model top
            const Real dsig_above_MOT = layer.atm.PRES[node(size.Nnode_v - 1, size.NeZ - 1)] / P0;
            const Real dsig = dsig_above_MOT / static_cast<Real>(optdep.kadd);
            for (int k = 0; k < optdep.kadd; ++k) tau_sw += optdep.DtauSW(tau_sw, optdep.QV_above_MOT, dsig);
            flux.sw *= std::exp(-tau_sw);
        }
        const Real sw_top = flux.sw;
        for (size_t ke_z = size.NeZ; ke_z-- > 0;) {
            FLX_net[node(size.Nnode_v - 1, ke_z)] = -flux.tot();
            for (size_t p_z = size.Nnode_v - 1; p_z-- > 0;) {
                const size_t i = node(p_z, ke_z);
                flux.PassLayerLW(layer, i, optdep);
                if (!optdep.is_gray) {
                    const Real dtau_sw = optdep.DtauSW(tau_sw, layer.QV(i), layer.dsig(i));
                    flux.sw *= std::exp(-dtau_sw);
                    tau_sw += dtau_sw;
                }
                FLX_net[i] = -flux.tot();
            }
        }
        return sw_top;
    }

    //! Integrates the upward fluxes from the surface, and adds them to FLX_net. The shortwave one is not absorbed.
    //! @param flux (in) at the surface, (out) at the model top.
    inline void CalcUpward(const ColumnNode& node, ColumnFlux& flux) const
    {
        for (size_t ke_z = 0; ke_z < size.NeZ; ++ke_z) {
            FLX_net[node(0, ke_z)] += flux.tot();
            for (size_t p_z = 0; p_z + 1 < size.Nnode_v; ++p_z) {
                const size_t i = node(p_z, ke_z);
                flux.PassLayerLW(layer, i, optdep);
                FLX_net[i + size.Nfp_v] += flux.tot();
            }
        }
    }
};

//! RdFluxes2D in a local mesh.
struct Flux2DViews {
    Real *LW_up, *LW_dn, *SW_up, *SW_dn;

    Flux2DViews(const RdFluxes2D& f, int n)
        : LW_up(Val(f.LW_up, n)), LW_dn(Val(f.LW_dn, n)), SW_up(Val(f.SW_up, n)), SW_dn(Val(f.SW_dn, n))
    {
    }
};

//! The fluxes in the columns at the horizontal nodes.
void CalcColumns(const ColumnViews& col, const Flux2DViews& sfc, const Flux2DViews& toa, const Real* SOLINS,
                 const Real* SFC_TEMP, const Real* SFC_ALB)
{
    const Real STB = common::Const().STB;
    utility::ParallelFor(col.size.Nfp_v, col.size.Ne2D, [=](size_t p2D, size_t ke2D) {
        const MeshSizes& size = col.size;
        const size_t i2D = p2D + size.Nfp_v * ke2D;
        const ColumnNode node{p2D + size.Np * ke2D, size.Nfp_v, size.Np * size.Ne2D};

        ColumnFlux flux{{0.0, 0.0}, SOLINS[i2D]};
        toa.LW_dn[i2D] = 0.0;
        toa.SW_dn[i2D] = col.CalcDownward(node, flux);
        sfc.LW_dn[i2D] = flux.lw_tot();
        sfc.SW_dn[i2D] = flux.sw;

        const Real temp = SFC_TEMP[i2D], emission = STB * (temp * temp) * (temp * temp);
        flux.lw[0] = col.optdep.FRAC_LW[0] * emission;
        flux.lw[1] = col.optdep.FRAC_LW[1] * emission;
        flux.sw *= SFC_ALB[i2D];
        sfc.LW_up[i2D] = flux.lw_tot();
        sfc.SW_up[i2D] = flux.sw;
        col.CalcUpward(node, flux);
        toa.LW_up[i2D] = flux.lw_tot();
        toa.SW_up[i2D] = flux.sw;
    });
}

}  // namespace

RdSimple::RdSimple(const mesh::MeshBase3D& mesh, const RdSimpleParams& params)
    : mesh_(&mesh), optdep_(GetOptDepth(params))
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        work_.emplace_back(size_t(mesh.RefElem3D().Np()) * mesh.LocalMesh(n).Ne() * 3);
    }
}

void RdSimple::CheckFields(const MeshField3D& FLX_net, const RdFluxes2D& sfc, const RdFluxes2D& toa,
                           const RdInput& in, const MeshField2D& SOLINS, const MeshField2D& SFC_TEMP,
                           const MeshField2D& SFC_ALB) const
{
    const std::vector<const MeshField3D*> fields{&FLX_net, &in.DDENS, &in.DENS_hyd, &in.PRES, &in.Rtot, in.QV};
    for (const MeshField3D* f : fields) {
        if (f != nullptr && &f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
    const std::vector<const MeshField2D*> fields2D{&sfc.LW_up, &sfc.LW_dn, &sfc.SW_up, &sfc.SW_dn,
                                                   &toa.LW_up, &toa.LW_dn, &toa.SW_up, &toa.SW_dn,
                                                   &SOLINS,    &SFC_TEMP,  &SFC_ALB};
    for (const MeshField2D* f : fields2D) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }
}

void RdSimple::CalcFlux(MeshField3D& FLX_net, const RdFluxes2D& sfc, const RdFluxes2D& toa, const RdInput& in,
                        const MeshField2D& SOLINS, const MeshField2D& SFC_TEMP, const MeshField2D& SFC_ALB)
{
    CheckFields(FLX_net, sfc, toa, in, SOLINS, SFC_TEMP, SFC_ALB);

    const auto& elem = mesh_->RefElem3D();
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto lmesh = mesh_->LocalMesh(n).DeviceData();
        const MeshSizes size{size_t(elem.Nfp_v()), size_t(elem.Nnode_v()), size_t(elem.Np()),
                             lmesh.Ne2D,           lmesh.NeZ,              lmesh.Ne};
        const AtmosViews atm{Val(in.DDENS, n), Val(in.DENS_hyd, n), Val(in.PRES, n), Val(in.Rtot, n),
                             in.QV != nullptr ? Val(*in.QV, n) : nullptr};
        Real* const work = work_[n].DeviceData();
        const size_t len = size.Np * size.Ne;
        const LayerViews layer{atm, {work, work + len}, work + 2 * len, size.Nfp_v};

        CalcLayersLW(layer, optdep_, size);
        CalcColumns({layer, optdep_, size, Val(FLX_net, n)}, Flux2DViews(sfc, n), Flux2DViews(toa, n),
                    Val(SOLINS, n), Val(SFC_TEMP, n), Val(SFC_ALB, n));
    }
    utility::Fence();
}

}  // namespace radiation
}  // namespace FElib
