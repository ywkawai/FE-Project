#include "scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"

#include <algorithm>
#include <cmath>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using std::size_t;

namespace {

//! The variables on one side of a face node: M (the element itself) or P (its neighbor).
struct FaceSide {
    Real Gsqrt, DDENS, RDENS, MOMX, MOMY, MOMZ;
    Real DRHOT, RHOT;  //!< deviation from the hydrostatic state, total
    Real DPRES, PRES;  //!< deviation from the hydrostatic state, total
    // They depend on the direction of the face:
    Real mn, vel;              //!< contravariant mass flux and velocity normal to the face
    Real cs2;                  //!< square of the sound speed normal to the face, in the computational coordinates
    Real presX, presY, presZ;  //!< pressure terms in the fluxes of MOMX, MOMY and MOMZ
};

//! The variables that do not depend on the direction of the face.
//! @param i index of the node: VMapM(fp,ke) or VMapP(fp,ke)
inline FaceSide CalcFaceSideCommon(const NumFluxInput& in, int i)
{
    FaceSide s;
    s.Gsqrt = in.Gsqrt[i];
    s.DDENS = in.DDENS[i];
    s.RDENS = 1.0 / (in.DDENS[i] + in.DENS_hyd[i]);
    s.MOMX = in.MOMX[i];
    s.MOMY = in.MOMY[i];
    s.MOMZ = in.MOMZ[i];
    s.DRHOT = in.DRHOT[i];
    s.RHOT = in.THERM_hyd[i] + in.DRHOT[i];
    s.DPRES = in.DPRES[i];
    s.PRES = in.PRES_hyd[i] + in.DPRES[i];
    return s;
}

//! One side of a lateral face (nz = 0).
inline FaceSide CalcLateralFaceSide(const NumFluxInput& in, int i, Real nx, Real ny, Real gamm)
{
    FaceSide s = CalcFaceSideCommon(in, i);
    s.mn = s.MOMX * nx + s.MOMY * ny;
    s.vel = s.mn * s.RDENS;
    s.cs2 = (std::abs(nx) + std::abs(ny)) * gamm * s.PRES * s.RDENS;
    s.presX = nx * s.Gsqrt * s.DPRES;
    s.presY = ny * s.Gsqrt * s.DPRES;
    s.presZ = 0.0;
    return s;
}

//! One side of a top or bottom face (nx = ny = 0). GsqrtV = Gsqrt in the regional domain.
inline FaceSide CalcTopBottomFaceSide(const NumFluxInput& in, int i, Real nz, Real gamm)
{
    FaceSide s = CalcFaceSideCommon(in, i);
    const Real RGsqrtV = 1.0 / s.Gsqrt, G13 = in.G13[i], G23 = in.G23[i];
    s.mn = (s.MOMZ * RGsqrtV + G13 * s.MOMX + G23 * s.MOMY) * nz;
    s.vel = s.mn * s.RDENS;
    s.cs2 = (RGsqrtV * RGsqrtV + G13 * G13 + G23 * G23) * std::abs(nz) * gamm * s.PRES * s.RDENS;
    s.presX = nz * G13 * s.Gsqrt * s.DPRES;
    s.presY = nz * G23 * s.Gsqrt * s.DPRES;
    s.presZ = nz * s.DPRES;
    return s;
}

//! The Rusanov flux minus the flux of the side M, times Fscale:
//!   Fscale / 2 * ( flux(P) - flux(M) - alpha * (Gsqrt q(P) - Gsqrt q(M)) ),  q: DDENS, DRHOT, MOMZ, MOMX, MOMY.
inline void CalcRusanovDelFlux(const utility::DeviceView<Real, 3>& del_flux, size_t fp, size_t ke,
                               const FaceSide& M, const FaceSide& P, Real Fscale)
{
    // The square roots are taken here, not on each side: this order of the calculation is faster on the GPU.
    const Real alpha = std::max(std::sqrt(M.cs2) + std::abs(M.vel), std::sqrt(P.cs2) + std::abs(P.vel));
    const Real hf = 0.5 * Fscale;

    del_flux(fp, kPrgVarDDENS, ke) = hf * (P.Gsqrt * P.mn - M.Gsqrt * M.mn
                                           - alpha * (P.Gsqrt * P.DDENS - M.Gsqrt * M.DDENS));
    del_flux(fp, kPrgVarDRHOT, ke) = hf * (P.Gsqrt * P.RHOT * P.vel - M.Gsqrt * M.RHOT * M.vel
                                           - alpha * (P.Gsqrt * P.DRHOT - M.Gsqrt * M.DRHOT));
    del_flux(fp, kPrgVarMOMZ, ke) = hf * (P.Gsqrt * P.MOMZ * P.vel - M.Gsqrt * M.MOMZ * M.vel + (P.presZ - M.presZ)
                                          - alpha * (P.Gsqrt * P.MOMZ - M.Gsqrt * M.MOMZ));
    del_flux(fp, kPrgVarMOMX, ke) = hf * (P.Gsqrt * P.MOMX * P.vel - M.Gsqrt * M.MOMX * M.vel + (P.presX - M.presX)
                                          - alpha * (P.Gsqrt * P.MOMX - M.Gsqrt * M.MOMX));
    del_flux(fp, kPrgVarMOMY, ke) = hf * (P.Gsqrt * P.MOMY * P.vel - M.Gsqrt * M.MOMY * M.vel + (P.presY - M.presY)
                                          - alpha * (P.Gsqrt * P.MOMY - M.Gsqrt * M.MOMY));
}

}  // namespace

void CalcDelFlux(utility::DeviceView<Real, 3> del_flux, const PrgFields& prg, const HydroFields& hyd,
                 const LocalMeshField3D& DPRES)
{
    const mesh::LocalMesh3D& mesh = prg.DDENS.Mesh();
    const auto& elem = mesh.RefElem3D();
    const auto lmesh = mesh.DeviceData();
    const int Ne = mesh.Ne();
    const int NfpTot = elem.NfpTot();
    const int Nfp_hface = elem.Nfp_h() * elem.Nfaces_h();

    const NumFluxInput in = GetNumFluxInput(prg, hyd, DPRES);
    const Real gamm = common::Const().CPdry / common::Const().CVdry;

    // The lateral faces and the top/bottom faces are separate loops, as in Fortran: without a
    // branch in the loops, the CPU vectorizes them. The terms multiplied by a zero component of
    // the normal vector are omitted (CheckFaceNormal).
    utility::ParallelFor(Nfp_hface, Ne, [=](size_t fp, size_t ke) {
        const Real nx = lmesh.normal_fn(fp, ke, 0), ny = lmesh.normal_fn(fp, ke, 1);
        const FaceSide M = CalcLateralFaceSide(in, lmesh.VMapM(fp, ke), nx, ny, gamm);
        const FaceSide P = CalcLateralFaceSide(in, lmesh.VMapP(fp, ke), nx, ny, gamm);
        CalcRusanovDelFlux(del_flux, fp, ke, M, P, lmesh.Fscale(fp, ke));
    });
    utility::ParallelFor(NfpTot - Nfp_hface, Ne, [=](size_t fp_v, size_t ke) {
        const size_t fp = Nfp_hface + fp_v;
        const Real nz = lmesh.normal_fn(fp, ke, 2);
        const FaceSide M = CalcTopBottomFaceSide(in, lmesh.VMapM(fp, ke), nz, gamm);
        const FaceSide P = CalcTopBottomFaceSide(in, lmesh.VMapP(fp, ke), nz, gamm);
        CalcRusanovDelFlux(del_flux, fp, ke, M, P, lmesh.Fscale(fp, ke));
    });
}

// ---------------------------------------------------------------------------

RhotHeve::RhotHeve(const mesh::MeshBase3D& mesh) { CheckFaceNormal(mesh); }

template <typename ElemOp>
void RhotHeve::CalTend(const TendViews& dt, const TendInput& input, const ElemOp& elem_op)
{
    const auto device_op = elem_op.DeviceOp();
    CheckTendArgs("nonhydro3d::RhotHeve::CalTend", dt, input, device_op.Np(), device_op.NfpTot());

    const mesh::LocalMesh3D& mesh = input.prg.DDENS.Mesh();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(del_flux_, NfpTot, kPrgVarNum, Ne);
    CalcDelFlux(del_flux, input.prg, input.hyd, input.DPRES);

    // 2. The fluxes at a node: Flux[direction][variable]
    const TendInputViews in = GetTendInputViews(input);
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][kPrgVarNum]) {
        const size_t p = node.n, ke = node.ke;
        const Real Gsqrt = in.Gsqrt(p, ke), G13 = in.G13(p, ke), G23 = in.G23(p, ke);
        const Real RGsqrtV = in.GsqrtH(node.ij, in.EMap3Dto2D(ke)) / Gsqrt;  // GsqrtV = Gsqrt / GsqrtH
        const Real RDENS = 1.0 / (in.DDENS(p, ke) + in.DENS_hyd(p, ke));
        const Real MOMX = in.MOMX(p, ke), MOMY = in.MOMY(p, ke), MOMZ = in.MOMZ(p, ke);
        const Real GsqrtDPRES = Gsqrt * in.DPRES(p, ke);

        const Real FluxX = Gsqrt * MOMX;
        const Real FluxY = Gsqrt * MOMY;
        const Real FluxZ = Gsqrt * (MOMZ * RGsqrtV + G13 * MOMX + G23 * MOMY);
        Flux[0][kPrgVarDDENS] = FluxX;
        Flux[1][kPrgVarDDENS] = FluxY;
        Flux[2][kPrgVarDDENS] = FluxZ;

        const Real pt = (in.THERM_hyd(p, ke) + in.DRHOT(p, ke)) * RDENS;
        Flux[0][kPrgVarDRHOT] = FluxX * pt;
        Flux[1][kPrgVarDRHOT] = FluxY * pt;
        Flux[2][kPrgVarDRHOT] = FluxZ * pt;

        const Real w = MOMZ * RDENS;
        Flux[0][kPrgVarMOMZ] = FluxX * w;
        Flux[1][kPrgVarMOMZ] = FluxY * w;
        Flux[2][kPrgVarMOMZ] = FluxZ * w + GsqrtDPRES * RGsqrtV;

        const Real u = MOMX * RDENS;
        Flux[0][kPrgVarMOMX] = FluxX * u + GsqrtDPRES;
        Flux[1][kPrgVarMOMX] = FluxY * u;
        Flux[2][kPrgVarMOMX] = FluxZ * u + GsqrtDPRES * G13;

        const Real v = MOMY * RDENS;
        Flux[0][kPrgVarMOMY] = FluxX * v;
        Flux[1][kPrgVarMOMY] = FluxY * v + GsqrtDPRES;
        Flux[2][kPrgVarMOMY] = FluxZ * v + GsqrtDPRES * G23;
    };

    // 3. The tendencies at a node, from the divergence of the fluxes:
    //    DFlux = (E11 Dx FluxX + E22 Dy FluxY + E33 Dz FluxZ + Lift del_flux) / Gsqrt
    const FilteredDDENS<ElemOp> filtered_DDENS(device_op, in.DDENS, Ne, drho_);
    const Real Grav = common::Const().GRAV;
    const auto tend = [=](const auto& op, const element::NodeIndex& node, const Real(&DFlux)[kPrgVarNum]) {
        const size_t p = node.n, ke = node.ke;
        const Real drho = filtered_DDENS(op, node);
        const Real cor = in.CORIOLIS(node.ij, in.EMap3Dto2D(ke));

        dt.DENS_dt(p, ke) = -DFlux[kPrgVarDDENS] + in.DENS_tp(p, ke);

        // RHOT_tp + RHOH_p / (CPtot * EXNER), where EXNER = PRES / (Rtot * RHOT)
        const Real RHOT = in.THERM_hyd(p, ke) + in.DRHOT(p, ke);
        const Real PRES = in.PRES_hyd(p, ke) + in.DPRES(p, ke);
        dt.RHOT_dt(p, ke) = -DFlux[kPrgVarDRHOT] + in.RHOT_tp(p, ke)
                            + in.RHOH_p(p, ke) * in.Rtot(p, ke) * RHOT / (in.CPtot(p, ke) * PRES);

        dt.MOMZ_dt(p, ke) = -DFlux[kPrgVarMOMZ] - Grav * drho + in.MOMZ_tp(p, ke);
        dt.MOMX_dt(p, ke) = -in.DPhydDx(p, ke) + cor * in.MOMY(p, ke) - DFlux[kPrgVarMOMX] + in.MOMX_tp(p, ke);
        dt.MOMY_dt(p, ke) = -in.DPhydDy(p, ke) - cor * in.MOMX(p, ke) - DFlux[kPrgVarMOMY] + in.MOMY_tp(p, ke);
    };

    // Calculate them at all nodes. Only the GPU needs the array of the fluxes.
    utility::DeviceView<Real, 4> flux_work;
    if (utility::kHasDevice) flux_work = ReserveView<4>(flux_work_, Np, 3, kPrgVarNum, Ne);
    element::FusedDiv<kPrgVarNum>(device_op, Ne, flux, del_flux, GetDivMetric(mesh.DeviceData()), tend, flux_work);
    utility::Fence();
}

template void RhotHeve::CalTend(const TendViews&, const TendInput&, const element::ElementOperationTensorProd3D&);
template void RhotHeve::CalTend(const TendViews&, const TendInput&, const element::ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
