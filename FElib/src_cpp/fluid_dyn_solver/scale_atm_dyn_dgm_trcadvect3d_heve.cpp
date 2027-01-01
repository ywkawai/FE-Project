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

using nonhydro3d::CheckFields;
using nonhydro3d::ConstView2D;
using nonhydro3d::ReserveView;
using std::size_t;

namespace {

//! @throws std::invalid_argument unless the views are (n0, n >= Ne).
void CheckViews(const std::string& caller, size_t n0, size_t Ne, std::initializer_list<ConstView2D> views)
{
    for (const ConstView2D& v : views) {
        if (v.extent(0) != n0 || v.extent(1) < Ne || v.data() == nullptr) {
            throw std::invalid_argument(caller + ": a view has a wrong shape");
        }
    }
}

// ---------------------------------------------------------------------------
// The wave speed (SaveMassFlux)
// ---------------------------------------------------------------------------

//! The normal vector of the face and the horizontal metric, common to the two sides.
struct FaceMetric {
    Real nx, ny, nz;
    Real G11, G12, G22, GsqrtH;
};

//! The variables on one side of a face node (M or P) for the coefficients of the stabilization term.
struct WaveSide {
    Real Gsqrt, DDENS, dens, PRES;
    Real abs_mn;      //!< |contravariant mass flux normal to the face|
    Real GnnH, GnnV;  //!< metric factors of the square of the sound speed, horizontal and vertical
};

//! @param i index of the node: VMapM(fp,ke) or VMapP(fp,ke)
inline WaveSide CalcWaveSide(const nonhydro3d::NumFluxInput& in, const Real* gam, int i, const FaceMetric& f)
{
    WaveSide s;
    s.Gsqrt = in.Gsqrt[i];
    s.DDENS = in.DDENS[i];
    s.dens = in.DDENS[i] + in.DENS_hyd[i];

    const Real G13 = in.G13[i], G23 = in.G23[i];
    const Real rgam2 = 1.0 / (gam[i] * gam[i]);
    const Real RGsqrtV = f.GsqrtH / (s.Gsqrt * rgam2);
    s.GnnH = rgam2 * (f.G11 * std::abs(f.nx) + f.G22 * std::abs(f.ny));
    s.GnnV = RGsqrtV * RGsqrtV + rgam2 * (G13 * (f.G11 * G13 + f.G12 * G23) + G23 * (f.G12 * G13 + f.G22 * G23));

    const Real MOMX = in.MOMX[i], MOMY = in.MOMY[i], MOMZ = in.MOMZ[i];
    s.abs_mn = std::abs(MOMX * f.nx + MOMY * f.ny + (MOMZ * RGsqrtV + G13 * MOMX + G23 * MOMY) * f.nz);
    s.PRES = in.PRES_hyd[i] + in.DPRES[i];
    return s;
}

//! The larger of the wave speeds, |velocity| + sound speed, of the two sides. The divisions by the density are
//! here, not on each side: this order of the calculation is faster on the GPU.
//! @param Gnn_M,Gnn_P metric factors of the square of the sound speed
inline Real CalcWaveSpeed(const WaveSide& M, const WaveSide& P, Real Gnn_M, Real Gnn_P, Real gamm)
{
    return std::max(std::sqrt(Gnn_M * (gamm * M.PRES / M.dens)) + M.abs_mn / M.dens,
                    std::sqrt(Gnn_P * (gamm * P.PRES / P.dens)) + P.abs_mn / P.dens);
}

//! Adds the contribution of an RK stage to an average. The first stage overwrites it.
template <bool kFirst>
inline void AddStage(Real& average, Real term)
{
    if constexpr (kFirst) {
        average = term;
    } else {
        average += term;
    }
}

//! The average of the mass flux.
template <bool kFirst>
void AddMassFlux(const MassFluxTavg& tavg, const nonhydro3d::PrgFields& prg, Real tavg_weight_h, Real tavg_weight_v)
{
    const auto MFLX_x_tavg = tavg.MFLX_x_tavg.DeviceVal();
    const auto MFLX_y_tavg = tavg.MFLX_y_tavg.DeviceVal();
    const auto MFLX_z_tavg = tavg.MFLX_z_tavg.DeviceVal();
    const ConstView2D MOMX = prg.MOMX.DeviceVal(), MOMY = prg.MOMY.DeviceVal(), MOMZ = prg.MOMZ.DeviceVal();
    utility::ParallelFor(prg.DDENS.Mesh().RefElem3D().Np(), prg.DDENS.Mesh().Ne(), [=](size_t p, size_t ke) {
        AddStage<kFirst>(MFLX_x_tavg(p, ke), tavg_weight_h * MOMX(p, ke));
        AddStage<kFirst>(MFLX_y_tavg(p, ke), tavg_weight_h * MOMY(p, ke));
        AddStage<kFirst>(MFLX_z_tavg(p, ke), tavg_weight_v * MOMZ(p, ke));
    });
}

//! The average of the coefficients of the stabilization term (Fortran cal_alphdens_dyn), beta -/+ hdif.
//!  - beta = alpha {Gsqrt dens} is the diffusion of the tracers. With kHevi, alpha at the top and bottom faces
//!    does not include the sound speed, so that the time step of the tracer advection, explicit also in the
//!    vertical, is not limited by the vertical propagation of the sound waves.
//!  - hdif = alpha_dens [Gsqrt DDENS] / 2 is the stabilization term in the numerical flux of the density. A
//!    uniform tracer stays uniform only if it is the same as in the dynamical core: the jump is that of DDENS,
//!    and with kHevi alpha_dens at the top and bottom faces includes the sound speed and is that at the
//!    beginning of the step (alph_vi, stored at the first stage).
template <bool kHevi, bool kFirst>
void AddAlphDens(const AlphDensViews& alph_dens, BndView alph_vi, const nonhydro3d::PrgFields& prg,
                 const nonhydro3d::HydroFields& hyd, const LocalMeshField3D& DPRES, Real tavg_weight_h,
                 Real tavg_weight_v)
{
    const mesh::LocalMesh3D& mesh = prg.DDENS.Mesh();
    const auto lmesh = mesh.DeviceData();
    const auto IndexH2Dto3D_bnd = mesh.RefElem3D().DeviceData().IndexH2Dto3D_bnd;
    const nonhydro3d::NumFluxInput in = nonhydro3d::GetNumFluxInput(prg, hyd, DPRES);
    const Real* gam = lmesh.gam.data();
    const Real gamm = common::Const().CPdry / common::Const().CVdry;
    const AlphDensViews out = alph_dens;

    utility::ParallelFor(mesh.RefElem3D().NfpTot(), mesh.Ne(), [=](size_t fp, size_t ke) {
        const size_t ij = IndexH2Dto3D_bnd(fp), ke2D = lmesh.EMap3Dto2D(ke);
        const FaceMetric f{lmesh.normal_fn(fp, ke, 0), lmesh.normal_fn(fp, ke, 1), lmesh.normal_fn(fp, ke, 2),
                           lmesh.GIJ(ij, ke2D, 0, 0),  lmesh.GIJ(ij, ke2D, 0, 1),  lmesh.GIJ(ij, ke2D, 1, 1),
                           lmesh.GsqrtH(ij, ke2D)};
        const WaveSide M = CalcWaveSide(in, gam, lmesh.VMapM(fp, ke), f);
        const WaveSide P = CalcWaveSide(in, gam, lmesh.VMapP(fp, ke), f);

        const Real sound_v = kHevi ? 0.0 : std::abs(f.nz);  // the sound speed in the vertical direction
        const Real alpha = CalcWaveSpeed(M, P, M.GnnH + M.GnnV * sound_v, P.GnnH + P.GnnV * sound_v, gamm);
        Real alpha_dens = alpha;
        if constexpr (kHevi) {
            if constexpr (kFirst) alph_vi(fp, ke) = CalcWaveSpeed(M, P, M.GnnV, P.GnnV, gamm);
            const Real alpha_vi = alph_vi(fp, ke);
            alpha_dens = std::abs(f.nz) > 0.5 ? alpha_vi : alpha;
        }

        const Real beta = 0.5 * alpha * (P.Gsqrt * P.dens + M.Gsqrt * M.dens);
        const Real hdif = 0.5 * alpha_dens * (P.Gsqrt * P.DDENS - M.Gsqrt * M.DDENS);
        const Real tavg_weight = tavg_weight_h * (std::abs(f.nx) + std::abs(f.ny)) + tavg_weight_v * std::abs(f.nz);
        AddStage<kFirst>(out.M(fp, ke), tavg_weight * (beta - hdif));
        AddStage<kFirst>(out.P(fp, ke), tavg_weight * (beta + hdif));
    });
}

// ---------------------------------------------------------------------------
// The mass flux at the faces (PrepMassFlux)
// ---------------------------------------------------------------------------

//! The arrays read at the face nodes, (Np, NeA) each, with the indices of VMapM and VMapP.
struct MomFlxInput {
    const Real *MOMX, *MOMY, *MOMZ;
    const Real *Gsqrt, *G13, *G23;
};

//! The variables on one side of a face node (M or P).
//! They are read on both sides before the calculation: this is faster on the GPU.
struct MomFlxSide {
    Real MOMX, MOMY, MOMZ;
    Real Gsqrt, G13, G23;
};

//! @param i index of the node: VMapM(fp,ke) or VMapP(fp,ke)
inline MomFlxSide GetMomFlxSide(const MomFlxInput& in, int i)
{
    return {in.MOMX[i], in.MOMY[i], in.MOMZ[i], in.Gsqrt[i], in.G13[i], in.G23[i]};
}

//! The normal mass flux times Gsqrt.
inline Real CalcMomFlx(const MomFlxSide& s, Real GsqrtH, Real nx, Real ny, Real nz)
{
    const Real GsqrtV = s.Gsqrt / GsqrtH;
    const Real GsqrtMOMX = s.Gsqrt * s.MOMX, GsqrtMOMY = s.Gsqrt * s.MOMY, GsqrtMOMZ = s.Gsqrt * s.MOMZ;
    return GsqrtMOMX * nx + GsqrtMOMY * ny + (GsqrtMOMZ / GsqrtV + s.G13 * GsqrtMOMX + s.G23 * GsqrtMOMY) * nz;
}

// ---------------------------------------------------------------------------
// The flux of the tracer at the faces (CalcFctCoef and CalTend)
// ---------------------------------------------------------------------------

//! The face nodes of face f are fp = Begin(f), ..., Begin(f) + Num(f) - 1. The lateral faces come first.
struct FaceNodes {
    size_t Nfaces, Nfaces_h, Nfp_h, Nfp_v;
    size_t Num(size_t f) const { return f < Nfaces_h ? Nfp_h : Nfp_v; }
    size_t Begin(size_t f) const { return f < Nfaces_h ? f * Nfp_h : Nfaces_h * Nfp_h + (f - Nfaces_h) * Nfp_v; }
};

//! The numerical flux without the FCT coefficients (Fortran get_numflux_generalhvc).
void CalcNumFlux(BndView numflux, const LocalMeshField3D& QTRC, const MassFluxViews& mflx,
                 const AlphDensViews& alph_dens)
{
    const mesh::LocalMesh3D& mesh = QTRC.Mesh();
    const auto lmesh = mesh.DeviceData();
    const Real* QTRC_ = QTRC.DeviceVal().data();
    const MassFluxViews mf = mflx;
    const AlphDensViews ad = alph_dens;
    utility::ParallelFor(mesh.RefElem3D().NfpTot(), mesh.Ne(), [=](size_t fp, size_t ke) {
        const Real QTRC_M = QTRC_[lmesh.VMapM(fp, ke)], QTRC_P = QTRC_[lmesh.VMapP(fp, ke)];
        numflux(fp, ke) = 0.5 * ((QTRC_P * mf.momflx_P(fp, ke) + QTRC_M * mf.momflx_M(fp, ke))
                                 - ad.P(fp, ke) * QTRC_P + ad.M(fp, ke) * QTRC_M);
    });
}

//! Fscale * (numerical flux * FCT coefficient of the upwind element - flux of the side M) (Fortran
//! get_delflux_generalhvc).
void CalcDelFlux(utility::DeviceView<Real, 3> del_flux, const LocalMeshField3D& QTRC, ConstBndView momflx_M,
                 const BndFluxViews& bnd_flux, const LocalMeshField3D& fct_coef)
{
    const mesh::LocalMesh3D& mesh = QTRC.Mesh();
    const auto lmesh = mesh.DeviceData();
    const Real *QTRC_ = QTRC.DeviceVal().data(), *fct_coef_ = fct_coef.DeviceVal().data();
    const BndView numflux = bnd_flux.numflux, upw_sign = bnd_flux.upw_sign;
    utility::ParallelFor(mesh.RefElem3D().NfpTot(), mesh.Ne(), [=](size_t fp, size_t ke) {
        const int iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Real R_M = fct_coef_[iM], R_P = fct_coef_[iP];
        // R_M if the flux is outward (upw_sign = 1), R_P if it is inward (upw_sign = -1)
        const Real R_upwind = 0.5 * (R_P + R_M - (R_P - R_M) * upw_sign(fp, ke));
        del_flux(fp, 0, ke) = lmesh.Fscale(fp, ke) * (numflux(fp, ke) * R_upwind - QTRC_[iM] * momflx_M(fp, ke));
    });
}

}  // namespace

// ---------------------------------------------------------------------------

void SaveMassFlux(const MassFluxTavg& tavg, const AlphDensViews& alph_dens, BndView alph_vi,
                  const nonhydro3d::PrgFields& prg, const nonhydro3d::HydroFields& hyd, const LocalMeshField3D& DPRES,
                  int rkstage, Real tavg_weight_h, Real tavg_weight_v, bool is_hevi)
{
    const std::string caller = "trcadvect3d::SaveMassFlux";
    CheckFields(caller, {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &DPRES, &hyd.DENS_hyd, &hyd.PRES_hyd,
                         &tavg.MFLX_x_tavg, &tavg.MFLX_y_tavg, &tavg.MFLX_z_tavg});
    const mesh::LocalMesh3D& mesh = prg.DDENS.Mesh();
    CheckViews(caller, mesh.RefElem3D().NfpTot(), mesh.Ne(), {alph_dens.M, alph_dens.P});
    if (is_hevi) CheckViews(caller, mesh.RefElem3D().NfpTot(), mesh.Ne(), {alph_vi});

    // is_hevi and the first stage are template arguments: with branches in the loops, the CPU does not vectorize them.
    const auto add_stage = [&](auto first) {
        constexpr bool kFirst = decltype(first)::value;
        AddMassFlux<kFirst>(tavg, prg, tavg_weight_h, tavg_weight_v);
        if (is_hevi) {
            AddAlphDens</*kHevi=*/true, kFirst>(alph_dens, alph_vi, prg, hyd, DPRES, tavg_weight_h, tavg_weight_v);
        } else {
            AddAlphDens</*kHevi=*/false, kFirst>(alph_dens, alph_vi, prg, hyd, DPRES, tavg_weight_h, tavg_weight_v);
        }
    };
    if (rkstage == 0) {
        add_stage(std::true_type());
    } else {
        add_stage(std::false_type());
    }
    utility::Fence();
}

void CalAlphDensAdvtest(const AlphDensViews& alph_dens, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                        const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DENS_hyd)
{
    const std::string caller = "trcadvect3d::CalAlphDensAdvtest";
    CheckFields(caller, {&DDENS, &MOMX, &MOMY, &MOMZ, &DENS_hyd});
    const mesh::LocalMesh3D& mesh = DDENS.Mesh();
    const int NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();
    CheckViews(caller, NfpTot, Ne, {alph_dens.M, alph_dens.P});

    const auto lmesh = mesh.DeviceData();
    const Real *DDENS_ = DDENS.DeviceVal().data(), *DENS_hyd_ = DENS_hyd.DeviceVal().data();
    const Real *MOMX_ = MOMX.DeviceVal().data(), *MOMY_ = MOMY.DeviceVal().data(), *MOMZ_ = MOMZ.DeviceVal().data();
    const Real* Gsqrt = lmesh.Gsqrt.data();
    const AlphDensViews out = alph_dens;
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) {
        const int iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Real nx = lmesh.normal_fn(fp, ke, 0), ny = lmesh.normal_fn(fp, ke, 1), nz = lmesh.normal_fn(fp, ke, 2);
        const Real densM = DDENS_[iM] + DENS_hyd_[iM], densP = DDENS_[iP] + DENS_hyd_[iP];
        const Real VelM = (MOMX_[iM] * nx + MOMY_[iM] * ny + MOMZ_[iM] * nz) / densM;
        const Real VelP = (MOMX_[iP] * nx + MOMY_[iP] * ny + MOMZ_[iP] * nz) / densP;
        const Real alpha = std::max(std::abs(VelM), std::abs(VelP));
        out.M(fp, ke) = alpha * densM * Gsqrt[iM];
        out.P(fp, ke) = alpha * densP * Gsqrt[iP];
    });
    utility::Fence();
}

void PrepMassFlux(const MassFluxViews& mflx, const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY,
                  const LocalMeshField3D& MOMZ)
{
    const std::string caller = "trcadvect3d::PrepMassFlux";
    CheckFields(caller, {&MOMX, &MOMY, &MOMZ});
    const mesh::LocalMesh3D& mesh = MOMX.Mesh();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();
    CheckViews(caller, NfpTot, Ne, {mflx.momflx_M, mflx.momflx_P, mflx.JFscale});
    CheckViews(caller, Np, Ne, {mflx.CFLX_x, mflx.CFLX_y, mflx.CFLX_z});

    const auto lmesh = mesh.DeviceData();
    const auto elem = mesh.RefElem3D().DeviceData();
    const MassFluxViews out = mflx;

    // 1. At the face nodes (Fortran get_momflx_generalhvc)
    const MomFlxInput in{MOMX.DeviceVal().data(), MOMY.DeviceVal().data(), MOMZ.DeviceVal().data(),
                         lmesh.Gsqrt.data(),      &lmesh.GI3(0, 0, 0),     &lmesh.GI3(0, 0, 1)};
    const Real* J = lmesh.J.data();
    utility::ParallelFor(NfpTot, Ne, [=](size_t fp, size_t ke) {
        const int iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Real GsqrtH = lmesh.GsqrtH(elem.IndexH2Dto3D_bnd(fp), lmesh.EMap3Dto2D(ke));
        const Real nx = lmesh.normal_fn(fp, ke, 0), ny = lmesh.normal_fn(fp, ke, 1), nz = lmesh.normal_fn(fp, ke, 2);
        const MomFlxSide M = GetMomFlxSide(in, iM), P = GetMomFlxSide(in, iP);
        out.momflx_M(fp, ke) = CalcMomFlx(M, GsqrtH, nx, ny, nz);
        out.momflx_P(fp, ke) = CalcMomFlx(P, GsqrtH, nx, ny, nz);
        out.JFscale(fp, ke) = J[iM] * lmesh.Fscale(fp, ke);
    });

    // 2. At the nodes
    const ConstView2D MOMX_ = MOMX.DeviceVal(), MOMY_ = MOMY.DeviceVal(), MOMZ_ = MOMZ.DeviceVal();
    utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
        const Real Gsqrt = lmesh.Gsqrt(p, ke), G13 = lmesh.GI3(p, ke, 0), G23 = lmesh.GI3(p, ke, 1);
        const Real RGsqrtV = lmesh.GsqrtH(elem.IndexH2Dto3D(p), lmesh.EMap3Dto2D(ke)) / Gsqrt;
        out.CFLX_x(p, ke) = Gsqrt * MOMX_(p, ke);
        out.CFLX_y(p, ke) = Gsqrt * MOMY_(p, ke);
        out.CFLX_z(p, ke) = Gsqrt * (MOMZ_(p, ke) * RGsqrtV + G13 * MOMX_(p, ke) + G23 * MOMY_(p, ke));
    });
    utility::Fence();
}

void Tmar(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& DDENS)
{
    CheckFields("trcadvect3d::Tmar", {&QTRC, &DENS_hyd, &DDENS});
    const mesh::LocalMesh3D& mesh = QTRC.Mesh();
    const auto lmesh = mesh.DeviceData();
    const size_t Np = mesh.RefElem3D().Np();
    const Real *Gsqrt = lmesh.Gsqrt.data(), *J = lmesh.J.data();
    const Real* IntWeight = mesh.RefElem3D().DeviceData().IntWeightLgl.data();
    const Real *DENS_hyd_ = DENS_hyd.DeviceVal().data(), *DDENS_ = DDENS.DeviceVal().data();
    Real* QTRC_ = QTRC.DeviceVal().data();

    // Q0, Q1: the tracer mass of the element before and after the truncation.
    // The index i of the node is calculated only once: with (p, ke) for each array, the CPU is about 10 % slower.
    utility::ParallelForWithSums(
        Np, mesh.Ne(),
        [=](size_t p, size_t ke, Real& Q0, Real& Q1) {
            const size_t i = p + Np * ke;
            const Real mass = Gsqrt[i] * J[i] * IntWeight[p] * (DENS_hyd_[i] + DDENS_[i]);
            Q0 = mass * QTRC_[i];
            Q1 = mass * std::max(0.0, QTRC_[i]);
        },
        [=](size_t p, size_t ke, Real Q0, Real Q1) {
            const size_t i = p + Np * ke;
            QTRC_[i] = Q0 / (Q1 + 1.0e-32) * std::max(0.0, QTRC_[i]);
        });
    utility::Fence();
}

// ---------------------------------------------------------------------------

TrcAdvect3DHeve::TrcAdvect3DHeve(const mesh::MeshBase3D& mesh)
{
    if (mesh.LocalMeshNum() < 1) return;
    const auto& elem = mesh.LocalMesh(0).RefElem3D();
    const int Nfaces = elem.Nfaces(), NfpTot = elem.NfpTot();
    std::vector<Real> work(static_cast<size_t>(Nfaces) * NfpTot);
    const utility::HostView<Real, 2> FaceIntWeight(work.data(), Nfaces, NfpTot);
    elem.GenFaceIntWeight(FaceIntWeight);

    face_int_weight_ = utility::DualArray<Real>(NfpTot);
    for (int fp = 0; fp < NfpTot; ++fp) {
        Real sum = 0.0;
        for (int f = 0; f < Nfaces; ++f) sum += FaceIntWeight(f, fp);  // only the face of fp is not zero
        face_int_weight_.HostData()[fp] = sum;
    }
    face_int_weight_.UpdateDevice();
}

void TrcAdvect3DHeve::CalcFctCoef(LocalMeshField3D& fct_coef, const BndFluxViews& bnd_flux,
                                  const LocalMeshField3D& QTRC, const MassFluxViews& mflx,
                                  const AlphDensViews& alph_dens, const LocalMeshField3D& RHOQ_tp,
                                  const DensFields& dens, Real rk_c, Real dt, bool disable_limiter)
{
    const std::string caller = "trcadvect3d::CalcFctCoef";
    CheckFields(caller, {&QTRC, &fct_coef, &RHOQ_tp, &dens.DENS_hyd, &dens.DDENS, &dens.DDENS0});
    const mesh::LocalMesh3D& mesh = QTRC.Mesh();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();
    CheckViews(caller, NfpTot, Ne, {bnd_flux.numflux, bnd_flux.upw_sign, mflx.momflx_M, mflx.momflx_P, mflx.JFscale,
                                    alph_dens.M, alph_dens.P});
    if (face_int_weight_.size() != static_cast<size_t>(NfpTot)) {
        throw std::invalid_argument(caller + ": the element is not that of the constructor");
    }

    // 1. The numerical flux, and the net outward flux of each element
    CalcNumFlux(bnd_flux.numflux, QTRC, mflx, alph_dens);
    const auto net_outward_flux = ReserveView<1>(net_outward_flux_, Ne);
    CalcNetOutwardFlux(net_outward_flux, bnd_flux, mflx.JFscale, mesh);

    // 2. The coefficients
    const auto fct_coef_ = fct_coef.DeviceVal();
    if (disable_limiter) {
        utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) { fct_coef_(p, ke) = 1.0; });
        utility::Fence();
        return;
    }
    const auto lmesh = mesh.DeviceData();
    const auto IntWeight = mesh.RefElem3D().DeviceData().IntWeightLgl;
    const ConstView2D QTRC_ = QTRC.DeviceVal(), RHOQ_tp_ = RHOQ_tp.DeviceVal();
    const ConstView2D DENS_hyd = dens.DENS_hyd.DeviceVal();
    const ConstView2D DDENS = dens.DDENS.DeviceVal(), DDENS0 = dens.DDENS0.DeviceVal();
    utility::ParallelForWithSums(
        Np, Ne,
        [=](size_t p, size_t ke, Real& Q, Real& /*unused*/) {  // Q: the tracer mass of the element divided by dt
            const Real dens_ssm1 = DENS_hyd(p, ke) + (1.0 - rk_c) * DDENS0(p, ke) + rk_c * DDENS(p, ke);
            Q = lmesh.Gsqrt(p, ke) * lmesh.J(p, ke) * IntWeight(p)
                * (dens_ssm1 * QTRC_(p, ke) / dt + RHOQ_tp_(p, ke));
        },
        [=](size_t p, size_t ke, Real Q, Real /*unused*/) {
            fct_coef_(p, ke) = std::max(0.0, std::min(1.0, Q / (net_outward_flux(ke) + 1.0e-10)));
        });
    utility::Fence();
}

void TrcAdvect3DHeve::CalcNetOutwardFlux(utility::DeviceView<Real, 1> net_outward_flux, const BndFluxViews& bnd_flux,
                                         ConstBndView JFscale, const mesh::LocalMesh3D& mesh)
{
    const auto elem = mesh.RefElem3D().DeviceData();
    const FaceNodes face{elem.Nfaces, elem.Nfaces_h, elem.Nfp_h, elem.Nfp_v};
    const Real* weight = face_int_weight_.DeviceData();
    const BndView numflux = bnd_flux.numflux, upw_sign = bnd_flux.upw_sign;
    const int Ne = mesh.Ne();
    // outward_flux: the integral of the flux over face f of element ke

#ifndef _OPENACC
    utility::ParallelFor(Ne, [=](size_t ke) {
        Real sum = 0.0;
        for (size_t f = 0; f < face.Nfaces; ++f) {
            const size_t fp_begin = face.Begin(f), fp_end = fp_begin + face.Num(f);
            Real outward_flux = 0.0;
            for (size_t fp = fp_begin; fp < fp_end; ++fp) {
                outward_flux += weight[fp] * (JFscale(fp, ke) * numflux(fp, ke));
            }
            sum += std::max(0.0, outward_flux);
            const Real sign = std::copysign(1.0, outward_flux);
            for (size_t fp = fp_begin; fp < fp_end; ++fp) upw_sign(fp, ke) = sign;
        }
        net_outward_flux(ke) = sum;
    });
#else
    // The same calculation, as a loop over all the faces, f_ke = f + Nfaces * ke, whose inner loop is
    // over the nodes of a face. The loop over the elements above would use only Ne threads of the GPU.
    const size_t Nfp_max = std::max(face.Nfp_h, face.Nfp_v);
    const auto face_outflux = ReserveView<2>(face_outflux_, face.Nfaces, Ne);
    utility::ParallelForWithSums(
        Nfp_max, face.Nfaces * Ne,
        [=](size_t i, size_t f_ke, Real& outward_flux, Real& /*unused*/) {
            const size_t f = f_ke % face.Nfaces, ke = f_ke / face.Nfaces;
            if (i >= face.Num(f)) return;
            const size_t fp = face.Begin(f) + i;
            outward_flux = weight[fp] * (JFscale(fp, ke) * numflux(fp, ke));
        },
        [=](size_t i, size_t f_ke, Real outward_flux, Real /*unused*/) {
            const size_t f = f_ke % face.Nfaces, ke = f_ke / face.Nfaces;
            if (i >= face.Num(f)) return;
            upw_sign(face.Begin(f) + i, ke) = std::copysign(1.0, outward_flux);
            if (i == 0) face_outflux(f, ke) = std::max(0.0, outward_flux);
        });
    utility::ParallelFor(Ne, [=](size_t ke) {
        Real sum = 0.0;
        for (size_t f = 0; f < face.Nfaces; ++f) sum += face_outflux(f, ke);
        net_outward_flux(ke) = sum;
    });
#endif
}

// ---------------------------------------------------------------------------

template <typename ElemOp>
void TrcAdvect3DHeve::CalTend(utility::DeviceView<Real, 2> RHOQ_dt, const LocalMeshField3D& QTRC,
                              const MassFluxViews& mflx, const BndFluxViews& bnd_flux,
                              const LocalMeshField3D& fct_coef, const LocalMeshField3D& RHOQ_tp, const ElemOp& elem_op)
{
    const std::string caller = "trcadvect3d::CalTend";
    CheckFields(caller, {&QTRC, &fct_coef, &RHOQ_tp});
    const mesh::LocalMesh3D& mesh = QTRC.Mesh();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();
    CheckViews(caller, NfpTot, Ne, {bnd_flux.numflux, bnd_flux.upw_sign, mflx.momflx_M});
    CheckViews(caller, Np, Ne, {RHOQ_dt, mflx.CFLX_x, mflx.CFLX_y, mflx.CFLX_z});
    const auto device_op = elem_op.DeviceOp();
    if (device_op.Np() != static_cast<size_t>(Np) || device_op.NfpTot() != static_cast<size_t>(NfpTot)) {
        throw std::invalid_argument(caller + ": the element operator does not match the element");
    }

    // 1. The numerical flux at the element boundaries, multiplied by the FCT coefficient of the upwind element
    const auto del_flux = ReserveView<3>(del_flux_, NfpTot, 1, Ne);
    CalcDelFlux(del_flux, QTRC, mflx.momflx_M, bnd_flux, fct_coef);

    // 2. The fluxes at a node: Flux[direction][0]
    const ConstView2D QTRC_ = QTRC.DeviceVal(), RHOQ_tp_ = RHOQ_tp.DeviceVal();
    const MassFluxViews mf = mflx;
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][1]) {
        const size_t p = node.n, ke = node.ke;
        const Real Q = QTRC_(p, ke);
        Flux[0][0] = mf.CFLX_x(p, ke) * Q;
        Flux[1][0] = mf.CFLX_y(p, ke) * Q;
        Flux[2][0] = mf.CFLX_z(p, ke) * Q;
    };

    // 3. The tendency at a node, from the divergence of the fluxes:
    //    DFlux = (E11 Dx FluxX + E22 Dy FluxY + E33 Dz FluxZ + Lift del_flux) / Gsqrt
    const auto tend = [=](const auto& /*op*/, const element::NodeIndex& node, const Real(&DFlux)[1]) {
        RHOQ_dt(node.n, node.ke) = -DFlux[0] + RHOQ_tp_(node.n, node.ke);
    };

    // Calculate them at all nodes. Only the GPU needs the array of the fluxes.
    utility::DeviceView<Real, 4> flux_work;
    if (utility::kHasDevice) flux_work = ReserveView<4>(flux_work_, Np, 3, 1, Ne);
    element::FusedDiv<1>(device_op, Ne, flux, del_flux, nonhydro3d::GetDivMetric(mesh.DeviceData()), tend, flux_work);
    utility::Fence();
}

template void TrcAdvect3DHeve::CalTend(utility::DeviceView<Real, 2>, const LocalMeshField3D&, const MassFluxViews&,
                                       const BndFluxViews&, const LocalMeshField3D&, const LocalMeshField3D&,
                                       const element::ElementOperationTensorProd3D&);
template void TrcAdvect3DHeve::CalTend(utility::DeviceView<Real, 2>, const LocalMeshField3D&, const MassFluxViews&,
                                       const BndFluxViews&, const LocalMeshField3D&, const LocalMeshField3D&,
                                       const element::ElementOperationGeneral&);

}  // namespace trcadvect3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
