/*
 * @par Description
 * The boundary layer mixing of the test case moist_Held_Suarez_TJ2016 (mod_user_sub_BLmixing.F90): the vertical
 * diffusion of the potential temperature, QV and the horizontal wind,
 *   d(rho q)/dt = d/dz (rho C K dq/dz),  K = |v| za exp(-((p_pbl - p) / p_strato)^2)  (the exponential for p < p_pbl),
 * where |v| is the wind at the lowest node, and za is 60 m. Below BL_TAPER_Z, K is reduced to
 * BL_SFC_STAB_VDIFFCoef at the surface. The coefficient of the wind is BL_SFC_STAB_VDIFFCoef there, and zero above:
 * with the default parameters, the wind is not mixed.
 *
 * The gradient at a face between two elements uses the value of the upper element, and the divergence uses the flux of
 * the lower one. The flux is zero at the bottom and the top of the domain. As in Fortran, the metric of the
 * topography is ignored (the test case has none).
 *
 * Differences from the Fortran version:
 *  - The filter of the tendencies (APPLY_NewFilter) is not supported (std::invalid_argument). It was not used in the
 *    configuration files, and with it Fortran does not add the tendencies.
 *  - The derivatives and the lifting are applied to each vertical line, which they do not couple.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "atmos/atmos_vars.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

class BLMixing {
public:
    //! Reads PARAM_USER_BLmixing.
    //! @param mesh mesh; must outlive this object.
    //! @throws std::invalid_argument for an unsupported setting.
    BLMixing(const std::string& conf, const FElib::mesh::MeshBase3D& mesh);

    //! Adds the tendencies to those of vars.
    //! @param PT the potential temperature.
    void AddTendency(AtmosVars& vars, const FElib::data::MeshField3D& PT);

    //! Adds d/dz (coef K dq/dz) of a local mesh to tend. All the arrays are on the device, (Np, Ne).
    void AddDiffusion(int n, const double* q, const double* K, double coef, const double* dens, double* tend);

private:
    using Array = FElib::utility::DualArray<double>;

    struct LocalWork {
        Array kdiff, kvisc;    //< (Np, Ne) the coefficients of the scalars and the wind [m2/s]
        Array dens, q, flux;  //< (Np, Ne)
    };

    const FElib::mesh::MeshBase3D* mesh_;
    double BL_CE_MOM_ = 0.0, BL_CE_PT_ = 0.0044, BL_CE_QV_ = 0.0044;
    double BL_TAPER_Z_ = 600.0;             //< [m]
    double BL_SFC_STAB_VDIFFCoef_ = 0.0;    //< [m2/s]
    Array dmat_;                            //< (Nnode_v, Nnode_v) vertical derivative
    Array lift_;                            //< (Nnode_v, 2) lifting of the bottom and top faces
    std::vector<LocalWork> work_;
};

inline BLMixing::BLMixing(const std::string& conf, const FElib::mesh::MeshBase3D& mesh) : mesh_(&mesh)
{
    bool APPLY_NewFilter = false;
    std::string FilterShape = "GAUSSIAN";
    double FilterWidthFac = 1.0;
    FElib::common::ReadNamelist(
        conf, "PARAM_USER_BLmixing",
        {{"BL_CE_PT", BL_CE_PT_}, {"BL_CE_QV", BL_CE_QV_}, {"BL_CE_MOM", BL_CE_MOM_},
         {"BL_SFC_STAB_VDIFFCoef", BL_SFC_STAB_VDIFFCoef_}, {"BL_TAPER_Z", BL_TAPER_Z_},
         {"APPLY_NewFilter", APPLY_NewFilter}, {"FilterShape", FilterShape}, {"FilterWidthFac", FilterWidthFac}},
        "USER_BLmixing_setup");
    if (APPLY_NewFilter) throw std::invalid_argument("PARAM_USER_BLmixing: APPLY_NewFilter is not supported");

    const auto& elem = mesh.RefElem3D();
    const std::size_t nh = static_cast<std::size_t>(elem.Nfp_v()), nv = static_cast<std::size_t>(elem.Nnode_v());
    const std::size_t fp_btm = static_cast<std::size_t>(elem.Nfp_h()) * static_cast<std::size_t>(elem.Nfaces_h());
    dmat_ = Array(nv * nv);
    lift_ = Array(nv * 2);
    for (std::size_t v = 0; v < nv; ++v) {
        for (std::size_t k = 0; k < nv; ++k) dmat_.HostData()[v + nv * k] = elem.Dx3()(nh * v, nh * k);
        for (std::size_t f = 0; f < 2; ++f) lift_.HostData()[v + nv * f] = elem.Lift()(nh * v, fp_btm + nh * f);
    }
    dmat_.UpdateDevice();
    lift_.UpdateDevice();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const std::size_t len = nh * nv * static_cast<std::size_t>(mesh.LocalMesh(n).Ne());
        work_.push_back({Array(len), Array(len), Array(len), Array(len), Array(len)});
    }
}

inline void BLMixing::AddDiffusion(int n, const double* q, const double* K, double coef, const double* dens,
                                   double* tend)
{
    using std::size_t;
    const auto& elem = mesh_->RefElem3D();
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v()), np = nh * nv;
    const size_t fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    const auto m = mesh_->LocalMesh(n).DeviceData();
    const auto escale = m.Escale;
    const auto fscale = m.Fscale;
    const size_t ne = m.Ne, ne2d = m.Ne2D;
    const double *const dmat = dmat_.DeviceData(), *const lift = lift_.DeviceData();
    double* const flux = work_[static_cast<size_t>(n)].flux.DeviceData();

    // the node h of the lowest or highest level of the element ke: h + np ke, h + nh (nv - 1) + np ke
    FElib::utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
        const size_t h = p % nh, v = p / nh, i = p + np * ke;
        double g = 0.0;
        for (size_t k = 0; k < nv; ++k) g += dmat[v + nv * k] * q[h + nh * k + np * ke];
        g *= escale(p, ke, 2, 2);
        if (ke + ne2d < ne) {
            const size_t im = h + nh * (nv - 1) + np * ke, ip = h + np * (ke + ne2d);
            g += lift[v + nv] * fscale(fp_btm + h + nh, ke) * (q[ip] - q[im]);
        }
        flux[i] = coef * dens[i] * K[i] * g;
    });
    FElib::utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
        const size_t h = p % nh, v = p / nh, btm = h + np * ke, top = btm + nh * (nv - 1);
        double d = 0.0;
        for (size_t k = 0; k < nv; ++k) d += dmat[v + nv * k] * flux[btm + nh * k];
        d *= escale(p, ke, 2, 2);
        const double lower = ke >= ne2d ? flux[h + nh * (nv - 1) + np * (ke - ne2d)] : 0.0;
        d += lift[v] * fscale(fp_btm + h, ke) * (flux[btm] - lower);
        if (ke + ne2d >= ne) d -= lift[v + nv] * fscale(fp_btm + h + nh, ke) * flux[top];
        tend[p + np * ke] += d;
    });
}

inline void BLMixing::AddTendency(AtmosVars& vars, const FElib::data::MeshField3D& PT)
{
    using std::size_t;
    auto& prg = vars.PrgVars();
    auto& aux = vars.AuxVars();
    auto& tp = vars.PhyTends();
    const int iq = vars.IndexQV();
    const bool mix_wind = BL_CE_MOM_ != 0.0 && BL_SFC_STAB_VDIFFCoef_ != 0.0;
    const size_t nh = static_cast<size_t>(mesh_->RefElem3D().Nfp_v());
    const size_t np = static_cast<size_t>(mesh_->RefElem3D().Np());
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto val = [n](auto& f) { return f.Local(n).DeviceData().val.data(); };
        const auto m = mesh_->LocalMesh(n).DeviceData();
        const auto zlev = m.zlev;
        const auto G_ij = m.G_ij;
        const size_t ne = m.Ne, ne2d = m.Ne2D;
        LocalWork& w = work_[static_cast<size_t>(n)];
        double *const kd = w.kdiff.DeviceData(), *const kv = w.kvisc.DeviceData(), *const dens = w.dens.DeviceData();
        const double *const ddens = val(prg[AtmosVars::DDENS]), *const densh = val(aux[AtmosVars::DENS_hyd]);
        const double *const momx = val(prg[AtmosVars::MOMX]), *const momy = val(prg[AtmosVars::MOMY]);
        const double *const momz = val(prg[AtmosVars::MOMZ]), *const pres = val(aux[AtmosVars::PRES]);
        const double taper_z = BL_TAPER_Z_, stab = BL_SFC_STAB_VDIFFCoef_, pi = FElib::common::Const().PI;
        FElib::utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
            constexpr double kZa = 60.0, kPpbl = 850.0e2, kPstrato = 100.0e2;
            const size_t h = p % nh, ke2 = ke % ne2d, i = p + np * ke, s = h + np * ke2;  // s: the lowest node
            const double g12 = G_ij(h, ke2, 1, 0);
            const double vabs = std::sqrt(momx[s] * (G_ij(h, ke2, 0, 0) * momx[s] + g12 * momy[s]) +
                                          momy[s] * (g12 * momx[s] + G_ij(h, ke2, 1, 1) * momy[s]) +
                                          momz[s] * momz[s]) /
                                (densh[s] + ddens[s]);
            const double x = (kPpbl - pres[i]) / kPstrato, z = zlev(p, ke);
            double k = vabs * kZa * (pres[i] > kPpbl ? 1.0 : std::exp(-(x * x))), nu = 0.0;
            if (z < taper_z) {
                const double fac = 0.5 * (1.0 - std::cos(pi * z / taper_z));
                nu = stab * (1.0 - fac);
                k = k * fac + nu;
            }
            kd[i] = k;
            kv[i] = nu;
            dens[i] = densh[i] + ddens[i];
        });
        AddDiffusion(n, val(PT), kd, BL_CE_PT_, dens, val(tp[AtmosVars::RHOT_tp]));
        if (iq >= 0) AddDiffusion(n, val(vars.Tracers()[iq]), kd, BL_CE_QV_, dens, val(vars.TracerTends()[iq]));
        if (!mix_wind) continue;
        double* const u = w.q.DeviceData();
        for (const auto& [mom, t] : {std::pair{momx, AtmosVars::MOMX_tp}, std::pair{momy, AtmosVars::MOMY_tp}}) {
            const double* const a = mom;
            FElib::utility::ParallelFor(np * ne, [=](size_t i) { u[i] = a[i] / dens[i]; });
            AddDiffusion(n, u, kv, BL_CE_MOM_, dens, val(tp[t]));
        }
    }
    FElib::utility::Fence();
}

}  // namespace ScaleDG
