#include "scale_atm_dyn_dgm_trcadvect3d_heve.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "common/scale_const.hpp"
#include "mesh/scale_localmesh_2d.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace trcadvect3d {

namespace {

using CV2 = utility::DeviceView<const Real, 2>;

void CheckFields(const char* who, std::initializer_list<const LocalMeshField3D*> fields)
{
    const mesh::LocalMesh3D* m = &(*fields.begin())->Mesh();
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != m || f->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(std::string("trcadvect3d::") + who +
                                        ": the fields must be kNodesVal fields on one local mesh");
        }
    }
}

//! The views are (n0, n >= ne).
void CheckViews(const char* who, std::size_t n0, std::size_t ne, std::initializer_list<CV2> views)
{
    for (const CV2& v : views) {
        if (v.extent(0) != n0 || v.extent(1) < ne || (ne > 0 && v.data() == nullptr)) {
            throw std::invalid_argument(std::string("trcadvect3d::") + who + ": a view has a wrong shape");
        }
    }
}

const Real* Val(const LocalMeshField3D& f) { return f.DeviceData().val.data(); }
Real* Val(LocalMeshField3D& f) { return f.DeviceData().val.data(); }

std::size_t NpOf(const mesh::LocalMesh3D& lc) { return static_cast<std::size_t>(lc.RefElem3D().Np()); }
std::size_t NfpTotOf(const mesh::LocalMesh3D& lc) { return static_cast<std::size_t>(lc.RefElem3D().NfpTot()); }

void Grow(utility::DualArray<Real>& a, std::size_t n)
{
    if (a.size() < n) a = utility::DualArray<Real>(n);
}

//! Fortran cal_alphdens_dyn: adds the terms of an RK stage to alph_dens_M and alph_dens_P (kFirst, the first
//! stage: overwrites them), beta -/+ hdif.
//!  - beta = alpha {Gsqrt rho} is the diffusion of the tracers. With kHevi, alpha at the top and bottom faces does not
//!    include the sound speed, so that the time step of the tracer advection, explicit also in the vertical, is
//!    not limited by the vertical propagation of the sound waves.
//!  - hdif = alpha_dens [Gsqrt DDENS] / 2 is the stabilization term in the numerical flux of the density. A
//!    uniform tracer stays uniform only if it is the same as in the dynamical core: the jump is that of DDENS,
//!    and with kHevi alpha_dens at the top and bottom faces includes the sound speed and is that at the
//!    beginning of the step (alph_vi, stored at the first stage).
//! The flags are template arguments because GCC does not vectorize the loop with tests of them.
template <bool kHevi, bool kFirst>
void AddAlphDens(BndView alph_dens_M, BndView alph_dens_P, BndView alph_vi, const LocalMeshField3D& DDENS,
                 const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                 const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 Real wh, Real wv)
{
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    const auto m = lc.DeviceData();
    const Real *ddens = Val(DDENS), *momx = Val(MOMX), *momy = Val(MOMY), *momz = Val(MOMZ), *dpres = Val(DPRES);
    const Real *dens_hyd = Val(DENS_hyd), *pres_hyd = Val(PRES_hyd);
    const Real gamm = common::Const().CPdry / common::Const().CVdry;
    const auto h2d = lc.RefElem3D().DeviceData().IndexH2Dto3D_bnd;
    const Real *gsqrt = m.Gsqrt.data(), *gam = m.gam.data(), *g13 = &m.GI3(0, 0, 0), *g23 = &m.GI3(0, 0, 1);
    utility::ParallelFor(NfpTotOf(lc), m.Ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke)), ip = static_cast<std::size_t>(m.VMapP(fp, ke));
        const std::size_t ij = static_cast<std::size_t>(h2d(fp)), ke2d = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real densM = ddens[im] + dens_hyd[im], densP = ddens[ip] + dens_hyd[ip];
        const Real G11 = m.GIJ(ij, ke2d, 0, 0), G12 = m.GIJ(ij, ke2d, 0, 1), G22 = m.GIJ(ij, ke2d, 1, 1);
        const Real gh = m.GsqrtH(ij, ke2d);
        const Real rgam2M = 1.0 / (gam[im] * gam[im]), rgam2P = 1.0 / (gam[ip] * gam[ip]);
        const Real rgvM = gh / (gsqrt[im] * rgam2M), rgvP = gh / (gsqrt[ip] * rgam2P);  // 1 / GsqrtV
        const Real g13M = g13[im], g13P = g13[ip], g23M = g23[im], g23P = g23[ip];
        const Real gh_nn = G11 * std::abs(nx) + G22 * std::abs(ny);
        const Real gv_M = rgvM * rgvM + rgam2M * (g13M * (G11 * g13M + G12 * g23M) + g23M * (G12 * g13M + G22 * g23M));
        const Real gv_P = rgvP * rgvP + rgam2P * (g13P * (G11 * g13P + G12 * g23P) + g23P * (G12 * g13P + G22 * g23P));
        const Real snd_v = kHevi ? 0.0 : std::abs(nz);  // the sound speed in the vertical direction
        const Real gnnM = rgam2M * gh_nn + gv_M * snd_v, gnnP = rgam2P * gh_nn + gv_P * snd_v;
        const Real velM = std::abs(momx[im] * nx + momy[im] * ny +
                                   (momz[im] * rgvM + g13M * momx[im] + g23M * momy[im]) * nz) / densM;
        const Real velP = std::abs(momx[ip] * nx + momy[ip] * ny +
                                   (momz[ip] * rgvP + g13P * momx[ip] + g23P * momy[ip]) * nz) / densP;
        const Real cs2M = gamm * (pres_hyd[im] + dpres[im]) / densM, cs2P = gamm * (pres_hyd[ip] + dpres[ip]) / densP;
        const Real alpha = std::max(std::sqrt(gnnM * cs2M) + velM, std::sqrt(gnnP * cs2P) + velP);
        Real alpha_dens = alpha;
        if constexpr (kHevi) {
            Real vi;
            if constexpr (kFirst) {
                vi = std::max(std::sqrt(gv_M * cs2M) + velM, std::sqrt(gv_P * cs2P) + velP);
                alph_vi(fp, ke) = vi;
            } else {
                vi = alph_vi(fp, ke);
            }
            alpha_dens = std::abs(nz) > 0.5 ? vi : alpha;
        }
        const Real w = wh * (std::abs(nx) + std::abs(ny)) + wv * std::abs(nz);
        const Real beta = 0.5 * alpha * (gsqrt[ip] * densP + gsqrt[im] * densM);
        const Real hdif = 0.5 * alpha_dens * (gsqrt[ip] * ddens[ip] - gsqrt[im] * ddens[im]);
        if constexpr (kFirst) {
            alph_dens_M(fp, ke) = w * (beta - hdif);
            alph_dens_P(fp, ke) = w * (beta + hdif);
        } else {
            alph_dens_M(fp, ke) += w * (beta - hdif);
            alph_dens_P(fp, ke) += w * (beta + hdif);
        }
    });
}

}  // namespace

// ---------------------------------------------------------------------------

void SaveMassFlux(LocalMeshField3D& MFLX_x_tavg, LocalMeshField3D& MFLX_y_tavg, LocalMeshField3D& MFLX_z_tavg,
                  BndView alph_dens_M, BndView alph_dens_P, BndView alph_vi, const LocalMeshField3D& DDENS,
                  const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                  const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                  int rkstage, Real tavg_weight_h, Real tavg_weight_v, bool is_hevi)
{
    CheckFields("SaveMassFlux", {&DDENS, &MFLX_x_tavg, &MFLX_y_tavg, &MFLX_z_tavg, &MOMX, &MOMY, &MOMZ, &DPRES,
                                 &DENS_hyd, &PRES_hyd});
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    const auto m = lc.DeviceData();
    const std::size_t np = NpOf(lc), nfptot = NfpTotOf(lc), ne = m.Ne;
    CheckViews("SaveMassFlux", nfptot, ne, {alph_dens_M, alph_dens_P});
    if (is_hevi) CheckViews("SaveMassFlux", nfptot, ne, {alph_vi});
    if (ne == 0) return;

    const Real *momx = Val(MOMX), *momy = Val(MOMY), *momz = Val(MOMZ);
    Real *mx = Val(MFLX_x_tavg), *my = Val(MFLX_y_tavg), *mz = Val(MFLX_z_tavg);
    const Real wh = tavg_weight_h, wv = tavg_weight_v;
    const bool first = (rkstage == 0);
    if (first) {
        utility::ParallelFor(np * ne, [=](std::size_t i) {
            mx[i] = wh * momx[i];
            my[i] = wh * momy[i];
            mz[i] = wv * momz[i];
        });
    } else {
        utility::ParallelFor(np * ne, [=](std::size_t i) {
            mx[i] += wh * momx[i];
            my[i] += wh * momy[i];
            mz[i] += wv * momz[i];
        });
    }

    const auto add = [&](auto hevi_c, auto first_c) {
        AddAlphDens<decltype(hevi_c)::value, decltype(first_c)::value>(alph_dens_M, alph_dens_P, alph_vi, DDENS, MOMX,
                                                                       MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd, wh, wv);
    };
    if (is_hevi) {
        if (first) {
            add(std::bool_constant<true>(), std::bool_constant<true>());
        } else {
            add(std::bool_constant<true>(), std::bool_constant<false>());
        }
    } else {
        if (first) {
            add(std::bool_constant<false>(), std::bool_constant<true>());
        } else {
            add(std::bool_constant<false>(), std::bool_constant<false>());
        }
    }
    utility::Fence();
}

void CalAlphDensAdvtest(BndView alph_dens_M, BndView alph_dens_P, const LocalMeshField3D& DDENS,
                        const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                        const LocalMeshField3D& DENS_hyd)
{
    CheckFields("CalAlphDensAdvtest", {&DDENS, &MOMX, &MOMY, &MOMZ, &DENS_hyd});
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    const auto m = lc.DeviceData();
    CheckViews("CalAlphDensAdvtest", NfpTotOf(lc), m.Ne, {alph_dens_M, alph_dens_P});
    if (m.Ne == 0) return;

    const Real *ddens = Val(DDENS), *momx = Val(MOMX), *momy = Val(MOMY), *momz = Val(MOMZ), *dens_hyd = Val(DENS_hyd);
    utility::ParallelFor(NfpTotOf(lc), m.Ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke)), ip = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real densM = ddens[im] + dens_hyd[im], densP = ddens[ip] + dens_hyd[ip];
        const Real velM = (momx[im] * nx + momy[im] * ny + momz[im] * nz) / densM;
        const Real velP = (momx[ip] * nx + momy[ip] * ny + momz[ip] * nz) / densP;
        const Real alpha = std::max(std::abs(velM), std::abs(velP));
        alph_dens_M(fp, ke) = alpha * densM * m.Gsqrt.data()[im];
        alph_dens_P(fp, ke) = alpha * densP * m.Gsqrt.data()[ip];
    });
    utility::Fence();
}

void PrepMassFlux(const MassFluxViews& mflx, const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY,
                  const LocalMeshField3D& MOMZ)
{
    CheckFields("PrepMassFlux", {&MOMX, &MOMY, &MOMZ});
    const mesh::LocalMesh3D& lc = MOMX.Mesh();
    const auto m = lc.DeviceData();
    const std::size_t np = NpOf(lc), nfptot = NfpTotOf(lc), ne = m.Ne;
    CheckViews("PrepMassFlux", nfptot, ne, {mflx.momflx_M, mflx.momflx_P, mflx.JFscale});
    CheckViews("PrepMassFlux", np, ne, {mflx.CFLX_x, mflx.CFLX_y, mflx.CFLX_z});
    if (ne == 0) return;

    const Real *momx = Val(MOMX), *momy = Val(MOMY), *momz = Val(MOMZ);
    const Real *gsqrt = m.Gsqrt.data(), *g13 = &m.GI3(0, 0, 0), *g23 = &m.GI3(0, 0, 1), *jac = m.J.data();
    const auto e = lc.RefElem3D().DeviceData();
    const auto o = mflx;

    // Fortran get_momflx_generalhvc
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke)), ip = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real gh = m.GsqrtH(static_cast<std::size_t>(e.IndexH2Dto3D_bnd(fp)), static_cast<std::size_t>(m.EMap3Dto2D(ke)));
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real mxM = gsqrt[im] * momx[im], mxP = gsqrt[ip] * momx[ip];
        const Real myM = gsqrt[im] * momy[im], myP = gsqrt[ip] * momy[ip];
        const Real mzM = gsqrt[im] * momz[im], mzP = gsqrt[ip] * momz[ip];
        o.momflx_M(fp, ke) = mxM * nx + myM * ny + (mzM / (gsqrt[im] / gh) + g13[im] * mxM + g23[im] * myM) * nz;
        o.momflx_P(fp, ke) = mxP * nx + myP * ny + (mzP / (gsqrt[ip] / gh) + g13[ip] * mxP + g23[ip] * myP) * nz;
        o.JFscale(fp, ke) = jac[im] * m.Fscale(fp, ke);
    });
    utility::ParallelFor(np, ne, [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const Real gh = m.GsqrtH(static_cast<std::size_t>(e.IndexH2Dto3D(p)), static_cast<std::size_t>(m.EMap3Dto2D(ke)));
        o.CFLX_x(p, ke) = gsqrt[i] * momx[i];
        o.CFLX_y(p, ke) = gsqrt[i] * momy[i];
        o.CFLX_z(p, ke) = gsqrt[i] * (momz[i] * (gh / gsqrt[i]) + g13[i] * momx[i] + g23[i] * momy[i]);
    });
    utility::Fence();
}

void Tmar(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS)
{
    CheckFields("Tmar", {&QTRC, &DENS_hyd, &DDENS});
    const mesh::LocalMesh3D& lc = QTRC.Mesh();
    const auto m = lc.DeviceData();
    const std::size_t np = NpOf(lc);
    Real* q = Val(QTRC);
    const Real *dens_hyd = Val(DENS_hyd), *ddens = Val(DDENS);
    const Real *gsqrt = m.Gsqrt.data(), *jac = m.J.data(), *w = lc.RefElem3D().DeviceData().IntWeightLgl.data();
    utility::ParallelForWithSums(
        np, m.Ne,
        [=](std::size_t p, std::size_t ke, Real& q0, Real& q1) {
            const std::size_t i = p + np * ke;
            const Real mass = gsqrt[i] * jac[i] * w[p] * (dens_hyd[i] + ddens[i]);
            q0 = mass * q[i];
            q1 = mass * std::max(0.0, q[i]);
        },
        [=](std::size_t p, std::size_t ke, Real q0, Real q1) {
            const std::size_t i = p + np * ke;
            q[i] = q0 / (q1 + 1.0e-32) * std::max(0.0, q[i]);
        });
    utility::Fence();
}

// ---------------------------------------------------------------------------

TrcAdvect3DHeve::TrcAdvect3DHeve(const mesh::MeshBase3D& mesh)
{
    if (mesh.LocalMeshNum() < 1) return;
    const auto& elem = mesh.LocalMesh(0).RefElem3D();
    const std::size_t nf = static_cast<std::size_t>(elem.Nfaces()), nfptot = static_cast<std::size_t>(elem.NfpTot());
    std::vector<Real> mat(nf * nfptot);
    const utility::HostView<Real, 2> fw(mat.data(), nf, nfptot);
    elem.GenFaceIntWeight(fw);
    face_int_weight_ = utility::DualArray<Real>(nfptot);
    for (std::size_t fp = 0; fp < nfptot; ++fp) {
        Real s = 0.0;
        for (std::size_t f = 0; f < nf; ++f) s += fw(f, fp);  // only the face of fp is not zero
        face_int_weight_.HostData()[fp] = s;
    }
    face_int_weight_.UpdateDevice();
}

void TrcAdvect3DHeve::CalcFctCoef(LocalMeshField3D& fct_coef, BndView numflux, BndView upw_sign,
                                  const LocalMeshField3D& QTRC, const MassFluxViews& mflx,
                                  const LocalMeshField3D& RHOQ_tp, ConstBndView alph_dens_M, ConstBndView alph_dens_P,
                                  const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS,
                                  const LocalMeshField3D& DDENS0, Real rk_c, Real dt, bool disable_limiter)
{
    CheckFields("CalcFctCoef", {&fct_coef, &QTRC, &RHOQ_tp, &DENS_hyd, &DDENS, &DDENS0});
    const mesh::LocalMesh3D& lc = QTRC.Mesh();
    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();
    const std::size_t np = NpOf(lc), nfptot = NfpTotOf(lc), ne = m.Ne;
    CheckViews("CalcFctCoef", nfptot, ne,
               {numflux, upw_sign, mflx.momflx_M, mflx.momflx_P, mflx.JFscale, alph_dens_M, alph_dens_P});
    if (face_int_weight_.size() != nfptot) {
        throw std::invalid_argument("trcadvect3d::CalcFctCoef: the element is not that of the constructor");
    }
    if (ne == 0) return;
    Grow(net_outward_flux_, ne);

    const Real* q = Val(QTRC);
    const Real* fw = face_int_weight_.DeviceData();
    Real* net = net_outward_flux_.DeviceData();
    const auto mf = mflx;

    // Fortran get_numflux_generalhvc
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const Real qM = q[m.VMapM(fp, ke)], qP = q[m.VMapP(fp, ke)];
        numflux(fp, ke) = 0.5 * ((qP * mf.momflx_P(fp, ke) + qM * mf.momflx_M(fp, ke)) - alph_dens_P(fp, ke) * qP +
                                 alph_dens_M(fp, ke) * qM);
    });
    const std::size_t nfaces = e.Nfaces, nfaces_h = e.Nfaces_h, nfp_h = e.Nfp_h, nfp_v = e.Nfp_v;
    // for each element, the sum of the outward fluxes of its faces, and the sign of the flux of each face
#ifndef _OPENACC
    utility::ParallelFor(ne, [=](std::size_t ke) {
        Real sum = 0.0;
        for (std::size_t f = 0; f < nfaces; ++f) {
            const std::size_t n = f < nfaces_h ? nfp_h : nfp_v;
            const std::size_t is = f < nfaces_h ? f * nfp_h : nfaces_h * nfp_h + (f - nfaces_h) * nfp_v;
            Real out = 0.0;
            for (std::size_t fp = is; fp < is + n; ++fp) out += fw[fp] * (mf.JFscale(fp, ke) * numflux(fp, ke));
            sum += std::max(0.0, out);
            const Real sgn = std::copysign(1.0, out);
            for (std::size_t fp = is; fp < is + n; ++fp) upw_sign(fp, ke) = sgn;
        }
        net[ke] = sum;
    });
#else
    // face by face, with the nodes in the vector lanes: element by element, only ne threads work
    Grow(face_outflux_, nfaces * ne);
    Real* outflux = face_outflux_.DeviceData();
    utility::ParallelForWithSums(
        std::max(nfp_h, nfp_v), nfaces * ne,
        [=](std::size_t k, std::size_t kf, Real& out, Real&) {
            const std::size_t f = kf % nfaces, ke = kf / nfaces;
            if (k >= (f < nfaces_h ? nfp_h : nfp_v)) return;
            const std::size_t fp = k + (f < nfaces_h ? f * nfp_h : nfaces_h * nfp_h + (f - nfaces_h) * nfp_v);
            out = fw[fp] * (mf.JFscale(fp, ke) * numflux(fp, ke));
        },
        [=](std::size_t k, std::size_t kf, Real out, Real) {
            const std::size_t f = kf % nfaces, ke = kf / nfaces;
            if (k >= (f < nfaces_h ? nfp_h : nfp_v)) return;
            const std::size_t fp = k + (f < nfaces_h ? f * nfp_h : nfaces_h * nfp_h + (f - nfaces_h) * nfp_v);
            upw_sign(fp, ke) = std::copysign(1.0, out);
            if (k == 0) outflux[kf] = std::max(0.0, out);
        });
    utility::ParallelFor(ne, [=](std::size_t ke) {
        Real sum = 0.0;
        for (std::size_t f = 0; f < nfaces; ++f) sum += outflux[f + nfaces * ke];
        net[ke] = sum;
    });
#endif

    Real* fct = Val(fct_coef);
    if (disable_limiter) {
        utility::ParallelFor(np * ne, [=](std::size_t i) { fct[i] = 1.0; });
        utility::Fence();
        return;
    }
    const Real *dens_hyd = Val(DENS_hyd), *ddens = Val(DDENS), *ddens0 = Val(DDENS0), *rhoq_tp = Val(RHOQ_tp);
    const Real *gsqrt = m.Gsqrt.data(), *jac = m.J.data(), *w = e.IntWeightLgl.data();
    utility::ParallelForWithSums(
        np, ne,
        [=](std::size_t p, std::size_t ke, Real& mass, Real&) {  // of the tracer in the element, divided by dt
            const std::size_t i = p + np * ke;
            const Real dens = dens_hyd[i] + (1.0 - rk_c) * ddens0[i] + rk_c * ddens[i];
            mass = gsqrt[i] * jac[i] * w[p] * (dens * q[i] / dt + rhoq_tp[i]);
        },
        [=](std::size_t p, std::size_t ke, Real mass, Real) {
            fct[p + np * ke] = std::max(0.0, std::min(1.0, mass / (net[ke] + 1.0e-10)));
        });
    utility::Fence();
}

template <typename ElemOp>
void TrcAdvect3DHeve::CalTend(utility::DeviceView<Real, 2> RHOQ_dt, const LocalMeshField3D& QTRC,
                              const MassFluxViews& mflx, ConstBndView numflux, ConstBndView upw_sign,
                              const LocalMeshField3D& fct_coef, const LocalMeshField3D& RHOQ_tp, const ElemOp& op)
{
    CheckFields("CalTend", {&QTRC, &fct_coef, &RHOQ_tp});
    const mesh::LocalMesh3D& lc = QTRC.Mesh();
    const auto m = lc.DeviceData();
    const std::size_t np = NpOf(lc), nfptot = NfpTotOf(lc), ne = m.Ne;
    CheckViews("CalTend", nfptot, ne, {numflux, upw_sign, mflx.momflx_M});
    CheckViews("CalTend", np, ne, {RHOQ_dt, mflx.CFLX_x, mflx.CFLX_y, mflx.CFLX_z});
    const auto o = op.DeviceOp();
    if (o.Np() != np || o.NfpTot() != nfptot) {
        throw std::invalid_argument("trcadvect3d::CalTend: the element operator does not match the element");
    }
    if (ne == 0) return;

    // FusedDiv uses the work array on the device only.
    constexpr bool kUseWork = utility::kHasDevice;
    Grow(del_flux_, nfptot * ne);
    if (kUseWork) Grow(work_, np * 3 * ne);
    const auto del_flux = del_flux_.DeviceView<3>(nfptot, std::size_t{1}, ne);
    const auto work = kUseWork ? work_.DeviceView<4>(np, std::size_t{3}, std::size_t{1}, ne)
                               : utility::DeviceView<Real, 4>();

    const Real *q = Val(QTRC), *fct = Val(fct_coef), *tp = Val(RHOQ_tp);
    const auto mf = mflx;
    // Fortran get_delflux_generalhvc: the flux is multiplied by the coefficient of the upwind element
    utility::ParallelFor(nfptot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke));
        const Real rM = fct[im], rP = fct[m.VMapP(fp, ke)];
        del_flux(fp, 0, ke) = m.Fscale(fp, ke) * (numflux(fp, ke) * 0.5 * (rP + rM - (rP - rM) * upw_sign(fp, ke)) -
                                                  q[im] * mf.momflx_M(fp, ke));
    });

    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][1]) {
        const Real qn = q[nd.n + np * nd.ke];
        F[0][0] = mf.CFLX_x(nd.n, nd.ke) * qn;
        F[1][0] = mf.CFLX_y(nd.n, nd.ke) * qn;
        F[2][0] = mf.CFLX_z(nd.n, nd.ke) * qn;
    };
    const auto tend = [=](const auto&, const element::NodeIndex& nd, const Real(&div)[1]) {
        RHOQ_dt(nd.n, nd.ke) = -div[0] + tp[nd.n + np * nd.ke];
    };
    const element::DivMetric metric{CV2(&m.Escale(0, 0, 0, 0), np, ne), CV2(&m.Escale(0, 0, 1, 1), np, ne),
                                    CV2(&m.Escale(0, 0, 2, 2), np, ne), CV2(m.Gsqrt.data(), np, ne)};
    element::FusedDiv<1>(o, ne, flux, del_flux, metric, tend, work);
    utility::Fence();
}

template void TrcAdvect3DHeve::CalTend<element::ElementOperationTensorProd3D>(
    utility::DeviceView<Real, 2>, const LocalMeshField3D&, const MassFluxViews&, ConstBndView, ConstBndView,
    const LocalMeshField3D&, const LocalMeshField3D&, const element::ElementOperationTensorProd3D&);
template void TrcAdvect3DHeve::CalTend<element::ElementOperationGeneral>(
    utility::DeviceView<Real, 2>, const LocalMeshField3D&, const MassFluxViews&, ConstBndView, ConstBndView,
    const LocalMeshField3D&, const LocalMeshField3D&, const element::ElementOperationGeneral&);

}  // namespace trcadvect3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
