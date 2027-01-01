/*
 * @par Description
 * The parts of the numerical flux (Rusanov flux) common to the RHOT schemes (HEVE and HEVI,
 * regional and global), for use in the kernels. The variables on the two sides of a face node
 * are gathered into two FaceSide (M and P), and the flux is calculated from them.
 *
 * The terms with the normal vector and the metric (mn, vel, cs2, pres[XYZ] of FaceSide) differ
 * between the regional and the global cores. They are in the .cpp file of each core.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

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

//! The Rusanov flux minus the flux of the side M, times Fscale:
//!   Fscale / 2 * ( flux(P) - flux(M) - alpha * (Gsqrt q(P) - Gsqrt q(M)) ),  q: DDENS, DRHOT, MOMZ, MOMX, MOMY.
inline void CalcRusanovDelFlux(const utility::DeviceView<Real, 3>& del_flux, std::size_t fp, std::size_t ke,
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

//! The explicit part of HEVI at a top or bottom face, as CalcRusanovDelFlux. The fluxes of DDENS
//! and DRHOT, the vertical pressure gradient and the terms of alpha are in the implicit part.
inline void CalcHeviTopBottomDelFlux(const utility::DeviceView<Real, 3>& del_flux, std::size_t fp, std::size_t ke,
                                     const FaceSide& M, const FaceSide& P, Real Fscale)
{
    const Real hf = 0.5 * Fscale;
    del_flux(fp, kPrgVarDDENS, ke) = 0.0;
    del_flux(fp, kPrgVarDRHOT, ke) = 0.0;
    del_flux(fp, kPrgVarMOMZ, ke) = hf * (P.Gsqrt * P.MOMZ * P.vel - M.Gsqrt * M.MOMZ * M.vel);
    del_flux(fp, kPrgVarMOMX, ke) = hf * (P.Gsqrt * P.MOMX * P.vel - M.Gsqrt * M.MOMX * M.vel + (P.presX - M.presX));
    del_flux(fp, kPrgVarMOMY, ke) = hf * (P.Gsqrt * P.MOMY * P.vel - M.Gsqrt * M.MOMY * M.vel + (P.presY - M.presY));
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
