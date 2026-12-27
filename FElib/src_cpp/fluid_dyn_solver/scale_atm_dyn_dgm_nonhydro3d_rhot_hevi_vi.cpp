#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hevi_linalgebra.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"
#include "utility/simd_math.hpp"

// The implicit part of RhotHevi (CalVi, Release). The formulas at a node (ViKernel) are
// common to the host and the device; the launch of the loops and the direct solvers differ
// (HostExec, DeviceExec).

// The member functions of ViKernel are called in the loops over the lanes, which are
// vectorized only if the functions are inlined.
#if defined(__GNUC__) && !defined(__NVCOMPILER)
#define FELIB_VI_INLINE __attribute__((always_inline)) inline
#else
#define FELIB_VI_INLINE inline
#endif

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

namespace {

using std::size_t;

// Indices of the unknowns at a node in the (DENS, MOMZ, RHOT) system
constexpr size_t kD = 0, kW = 1, kT = 2;

//! The sum of a[i * sa] * b[i * sb] for i in [0, N), unrolled so that the loops over the
//! lanes around it are vectorized.
template <size_t sa, size_t... I>
FELIB_VI_INLINE Real DotFixed(const Real* a, const Real* b, size_t sb, std::index_sequence<I...>)
{
    return (... + (a[I * sa] * b[I * sb]));
}

//! The positions of the fields given to CalVi, (Np, n), and of the arrays at the horizontal
//! nodes (Nfp_v, Ne2D) and the vertical faces (NfpTot, Ne), for the column l.
struct FieldIndex {
    size_t nh2, np, nfptot, nfp_hface, ne2d;
    FELIB_VI_INLINE size_t Node(size_t l, size_t k, size_t kz) const
    {
        const size_t ke2d = l / nh2;
        return (l - ke2d * nh2) + nh2 * k + np * (ke2d + ne2d * kz);
    }
    FELIB_VI_INLINE size_t Face(size_t l, size_t f, size_t kz) const
    {
        const size_t ke2d = l / nh2;
        return nfp_hface + (l - ke2d * nh2) + nh2 * f + nfptot * (ke2d + ne2d * kz);
    }
};

//! The same for the fields gathered in the buffers of a block of VL columns.
template <size_t VL, size_t Nv>
struct LaneIndex {
    FELIB_VI_INLINE size_t Node(size_t l, size_t k, size_t kz) const { return l + VL * (k + Nv * kz); }
    FELIB_VI_INLINE size_t Face(size_t l, size_t f, size_t kz) const { return l + VL * (f + 2 * kz); }
};

//! The inputs and outputs at the positions of an index (FieldIndex or LaneIndex).
//! The order of the variables is that of kPrgVar*.
struct ViFields {
    const Real* q0[kPrgVarNum];  //< the state at the time level n
    const Real* qs[kPrgVarNum];  //< the state before the implicit stage
    const Real *dens_hyd, *pres_hyd, *therm_hyd, *rtot, *cvtot, *cptot;
    const Real *gsqrt, *g13, *g23, *e33;
    const Real *gsqrth, *g11, *g12, *g22;  //< (column) sqrt(G_H) and G^ij of the horizontal coordinate
    const Real* fscale;  //< Fscale at the vertical faces
    Real* dt[kPrgVarNum];
};

//! The formulas of the vertical implicit part at a node. l: the column (lane), k: the node
//! in the vertical direction, kz: the element layer. The work arrays have the first
//! extent vl.
template <typename Ix, size_t Nv>
struct ViKernel {
    using Seq = std::make_index_sequence<Nv>;
    static constexpr size_t kNv = Nv, kN = 3 * Nv;

    Ix ix;
    ViFields f;
    size_t vl, nez;
    size_t astride;  //< the distance between A of two layers: vl*kN*kN, or 0 (one layer only)
    Real impl_fac, grav, pres00, rpres00, gamm;

    Real* q;     //< (vl, Nv, NeZ, 5) the state of the iteration
    Real* w;     //< (vl, Nv, NeZ, 6) see kFD, ...
    Real* df;    //< (vl, 2, NeZ, 3) the jumps of the numerical flux at the bottom and top faces
    Real* alph;  //< (vl, NeZ + 1)
    Real *b_uv, *D_uv, *L_uv, *G_uv;
    Real *b, *A, *L, *G;
    int* ipiv;

    Real dz[Nv * Nv], vfilter[Nv * Nv], lift[Nv * 2];

    // w: the vertical fluxes of DENS and RHOT times GsqrtV, the pressure perturbation, and
    // the coefficients of the matrix: RHOT/DENS, the vertical velocity, d(PRES)/d(RHOT)
    static constexpr size_t kFD = 0, kFT = 1, kDP = 2, kPOT = 3, kWT = 4, kDPDT = 5;

    FELIB_VI_INLINE size_t Pos(size_t l, size_t k, size_t kz) const { return l + vl * (k + Nv * kz); }
    FELIB_VI_INLINE size_t PosVar(size_t l, size_t k, size_t kz, size_t v) const
    {
        return l + vl * (k + Nv * (kz + nez * v));
    }
    FELIB_VI_INLINE Real RGsqrtV(size_t l, size_t n) const { return f.gsqrth[l] / f.gsqrt[n]; }
    //! GsqrtV at the inner and outer nodes of the face fv of the layer kz.
    FELIB_VI_INLINE Real GsqrtVIn(size_t l, size_t fv, size_t kz) const
    {
        return f.gsqrt[ix.Node(l, fv * (Nv - 1), kz)] / f.gsqrth[l];
    }
    FELIB_VI_INLINE Real GsqrtVEx(size_t l, size_t fv, size_t kz) const
    {
        return f.gsqrt[ix.Node(l, NbK(fv, kz), NbKz(fv, kz))] / f.gsqrth[l];
    }

    //! |w| + the speed of the sound waves in the vertical direction of the general coordinate, of q.
    FELIB_VI_INLINE Real WaveSpeed(size_t l, size_t k, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz);
        const Real rg = RGsqrtV(l, n), g13 = f.g13[n], g23 = f.g23[n];
        const Real gxz = f.g11[l] * g13 + f.g12[l] * g23, gyz = f.g12[l] * g13 + f.g22[l] * g23;
        const Real rdens = 1.0 / (f.dens_hyd[n] + q[PosVar(l, k, kz, kPrgVarDDENS)]);
        const Real wt = (q[PosVar(l, k, kz, kPrgVarMOMZ)] * rg + g13 * q[PosVar(l, k, kz, kPrgVarMOMX)] +
                         g23 * q[PosVar(l, k, kz, kPrgVarMOMY)]) *
                        rdens;
        const Real rhot = f.therm_hyd[n] + q[PosVar(l, k, kz, kPrgVarDRHOT)];
        const Real pres = pres00 * pow(f.rtot[n] * rpres00 * rhot, f.cptot[n] / f.cvtot[n]);
        return std::abs(wt) + std::sqrt((rg * rg + g13 * gxz + g23 * gyz) * gamm * pres * rdens);
    }

    //! alpha at the interface i (below the layer i): the larger of the two sides. The
    //! bottom and top boundaries have the inner side only.
    FELIB_VI_INLINE void Alpha(size_t l, size_t i) const
    {
        const size_t kz_low = i > 0 ? i - 1 : 0, k_low = i > 0 ? Nv - 1 : 0;
        const size_t kz_up = i < nez ? i : nez - 1, k_up = i < nez ? 0 : Nv - 1;
        const Real a = WaveSpeed(l, k_low, kz_low), c = WaveSpeed(l, k_up, kz_up);
        alph[l + vl * i] = a > c ? a : c;
    }

    //! The node on the other side of the face fv (0: bottom, 1: top) of the layer kz; the
    //! node itself at the bottom and top boundaries.
    FELIB_VI_INLINE bool IsBnd(size_t fv, size_t kz) const { return fv == 0 ? kz == 0 : kz + 1 == nez; }
    FELIB_VI_INLINE size_t NbK(size_t fv, size_t kz) const { return (fv == 0) != IsBnd(fv, kz) ? Nv - 1 : 0; }
    FELIB_VI_INLINE size_t NbKz(size_t fv, size_t kz) const
    {
        return IsBnd(fv, kz) ? kz : (fv == 0 ? kz - 1 : kz + 1);
    }

    // --- MOMX, MOMY ---------------------------------------------------------------

    //! The tendency of MOMX (r = 0) and MOMY (r = 1): only the penalty terms (Fortran eval_Ax_uv),
    //! which are proportional to the jump of GsqrtV q, as in HEVE.
    FELIB_VI_INLINE Real TendUv(size_t l, size_t k, size_t kz, size_t r) const
    {
        const Real* const m = q + vl * Nv * nez * (kPrgVarMOMX + r);
        const Real c0 = -0.5 * f.fscale[ix.Face(l, 0, kz)] * alph[l + vl * kz];
        const Real c1 = -0.5 * f.fscale[ix.Face(l, 1, kz)] * alph[l + vl * (kz + 1)];
        const Real d0 = c0 * (GsqrtVEx(l, 0, kz) * m[Pos(l, NbK(0, kz), NbKz(0, kz))] -
                              GsqrtVIn(l, 0, kz) * m[Pos(l, 0, kz)]);
        const Real d1 = c1 * (GsqrtVEx(l, 1, kz) * m[Pos(l, NbK(1, kz), NbKz(1, kz))] -
                              GsqrtVIn(l, 1, kz) * m[Pos(l, Nv - 1, kz)]);
        return -(lift[k] * d0 + lift[k + Nv] * d1) * RGsqrtV(l, ix.Node(l, k, kz));
    }

    FELIB_VI_INLINE void RhsUv(size_t l, size_t k, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz);
        const size_t p = l + vl * (k + Nv * 2 * kz);
        b_uv[p] = impl_fac * TendUv(l, k, kz, 0) - q[PosVar(l, k, kz, kPrgVarMOMX)] + f.qs[kPrgVarMOMX][n];
        b_uv[p + vl * Nv] = impl_fac * TendUv(l, k, kz, 1) - q[PosVar(l, k, kz, kPrgVarMOMY)] + f.qs[kPrgVarMOMY][n];
    }

    //! The matrix of the uv system (Fortran construct_block_uv).
    FELIB_VI_INLINE void MatUv(size_t l, size_t k, size_t kz) const
    {
        const Real fac = 0.5 * impl_fac * RGsqrtV(l, ix.Node(l, k, kz));
        const Real s0 = kz > 0 ? 1.0 : 0.0, s1 = kz + 1 < nez ? 1.0 : 0.0;
        const Real d0 = s0 * fac * lift[k] * f.fscale[ix.Face(l, 0, kz)] * alph[l + vl * kz];
        const Real d1 = s1 * fac * lift[k + Nv] * f.fscale[ix.Face(l, 1, kz)] * alph[l + vl * (kz + 1)];
        const size_t p = l + vl * (k + Nv * kz);
        D_uv[p + vl * Nv * kz] = d0 * GsqrtVIn(l, 0, kz);
        D_uv[p + vl * Nv * (kz + 1)] = d1 * GsqrtVIn(l, 1, kz);
        L_uv[p] = -d0 * GsqrtVEx(l, 0, kz);
        G_uv[p] = -d1 * GsqrtVEx(l, 1, kz);
    }

    FELIB_VI_INLINE void AddUv(size_t l, size_t k, size_t kz) const
    {
        const size_t p = l + vl * (k + Nv * 2 * kz);
        q[PosVar(l, k, kz, kPrgVarMOMX)] += b_uv[p];
        q[PosVar(l, k, kz, kPrgVarMOMY)] += b_uv[p + vl * Nv];
    }

    // --- DENS, MOMZ, RHOT -----------------------------------------------------------

    //! The fluxes at the volume nodes and the coefficients of the matrix (w).
    FELIB_VI_INLINE void Flux(size_t l, size_t k, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz), p = Pos(l, k, kz), nw = vl * Nv * nez;
        const Real gv = f.gsqrt[n] / f.gsqrth[l];
        const Real rdens = 1.0 / (f.dens_hyd[n] + q[PosVar(l, k, kz, kPrgVarDDENS)]);
        const Real rhot = f.therm_hyd[n] + q[PosVar(l, k, kz, kPrgVarDRHOT)];
        const Real cpcv = f.cptot[n] / f.cvtot[n];
        const Real pres = pres00 * pow(f.rtot[n] * rpres00 * rhot, cpcv);
        const Real mz = q[PosVar(l, k, kz, kPrgVarMOMZ)] + gv * f.g13[n] * q[PosVar(l, k, kz, kPrgVarMOMX)] +
                        gv * f.g23[n] * q[PosVar(l, k, kz, kPrgVarMOMY)];
        const Real pot = rhot * rdens;
        w[p + nw * kFD] = mz;
        w[p + nw * kFT] = pot * mz;
        w[p + nw * kDP] = pres - f.pres_hyd[n];
        w[p + nw * kPOT] = pot;
        w[p + nw * kWT] = mz * rdens;
        w[p + nw * kDPDT] = cpcv * pres / rhot;
    }

    //! The jumps of the numerical flux at the face fv (Fortran vi_cal_del_flux_dyn). At the
    //! bottom and top boundaries, the mass flux is reflected by changing MOMZ only, because MOMX
    //! and MOMY are solved separately (HEVE: the momentum in the halo is given by the boundary
    //! condition). The penalty terms are proportional to the jump of GsqrtV q, as in HEVE.
    FELIB_VI_INLINE void FaceFlux(size_t l, size_t fv, size_t kz) const
    {
        const size_t nw = vl * Nv * nez;
        const size_t pM = Pos(l, fv * (Nv - 1), kz), pP = Pos(l, NbK(fv, kz), NbKz(fv, kz));
        const Real nz = fv == 0 ? -1.0 : 1.0;
        const Real refl = IsBnd(fv, kz) ? 1.0 : 0.0;
        const Real hf = 0.5 * f.fscale[ix.Face(l, fv, kz)], a = alph[l + vl * (kz + fv)];
        const Real *dd = q + nw * kPrgVarDDENS, *mz = q + nw * kPrgVarMOMZ, *dt_ = q + nw * kPrgVarDRHOT;
        const Real mwM = w[pM + nw * kFD], mwP = (1.0 - 2.0 * refl) * w[pP + nw * kFD];
        const Real mzP = mz[pP] - 2.0 * refl * mwM;  // = -MOMZ - 2 GsqrtV (G13 MOMX + G23 MOMY)
        const Real gvM = GsqrtVIn(l, fv, kz), gvP = GsqrtVEx(l, fv, kz);
        const size_t p = l + vl * (fv + 2 * kz), nd = vl * 2 * nez;
        df[p + nd * kD] = hf * ((mwP - mwM) * nz - a * (gvP * dd[pP] - gvM * dd[pM]));
        df[p + nd * kW] = hf * ((w[pP + nw * kDP] - w[pM + nw * kDP]) * nz - a * (gvP * mzP - gvM * mz[pM]));
        df[p + nd * kT] =
            hf * ((w[pP + nw * kPOT] * mwP - w[pM + nw * kPOT] * mwM) * nz - a * (gvP * dt_[pP] - gvM * dt_[pM]));
    }

    //! The tendencies t of DENS, MOMZ and RHOT (Fortran eval_Ax).
    FELIB_VI_INLINE void Tend(size_t l, size_t k, size_t kz, Real (&t)[3]) const
    {
        const size_t n = ix.Node(l, k, kz), p0 = Pos(l, 0, kz), nw = vl * Nv * nez;
        const size_t pf = l + vl * 2 * kz, nd = vl * 2 * nez;
        const Real rg = RGsqrtV(l, n), e33 = f.e33[n], l0 = lift[k], l1 = lift[k + Nv];
        const Real dD = DotFixed<Nv>(dz + k, w + p0 + nw * kFD, vl, Seq{});
        const Real dW = DotFixed<Nv>(dz + k, w + p0 + nw * kDP, vl, Seq{});
        const Real dT = DotFixed<Nv>(dz + k, w + p0 + nw * kFT, vl, Seq{});
        const Real drho = DotFixed<Nv>(vfilter + k, q + p0 + nw * kPrgVarDDENS, vl, Seq{});
        t[kD] = -(e33 * dD + (l0 * df[pf + nd * kD] + l1 * df[pf + vl + nd * kD])) * rg;
        t[kW] = -(e33 * dW + (l0 * df[pf + nd * kW] + l1 * df[pf + vl + nd * kW])) * rg - grav * drho;
        t[kT] = -(e33 * dT + (l0 * df[pf + nd * kT] + l1 * df[pf + vl + nd * kT])) * rg;
    }

    FELIB_VI_INLINE void Rhs(size_t l, size_t k, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz), p = l + vl * (3 * k + kN * kz);
        Real t[3];
        Tend(l, k, kz, t);
        b[p + vl * kD] = impl_fac * t[kD] - q[PosVar(l, k, kz, kPrgVarDDENS)] + f.qs[kPrgVarDDENS][n];
        b[p + vl * kW] = impl_fac * t[kW] - q[PosVar(l, k, kz, kPrgVarMOMZ)] + f.qs[kPrgVarMOMZ][n];
        b[p + vl * kT] = impl_fac * t[kT] - q[PosVar(l, k, kz, kPrgVarDRHOT)] + f.qs[kPrgVarDRHOT][n];
    }

    //! The volume terms of the diagonal block: the 3 x 3 elements at the rows of the node k
    //! and the columns of the node k2 (Fortran construct_block).
    FELIB_VI_INLINE void MatVolume(size_t l, size_t k, size_t k2, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz), p2 = Pos(l, k2, kz), nw = vl * Nv * nez;
        const Real id = k == k2 ? 1.0 : 0.0;
        const Real fdz = f.e33[n] * RGsqrtV(l, n) * (impl_fac * dz[k + Nv * k2]);
        const Real pot = w[p2 + nw * kPOT], wt = w[p2 + nw * kWT], dpdt = w[p2 + nw * kDPDT];
        Real* const a = A + astride * kz + l + vl * (3 * k + kN * 3 * k2);
        const size_t c = vl * kN;
        a[vl * kD + c * kD] = id;
        a[vl * kW + c * kD] = impl_fac * grav * vfilter[k + Nv * k2];
        a[vl * kT + c * kD] = -fdz * pot * wt;
        a[vl * kD + c * kW] = fdz;
        a[vl * kW + c * kW] = id;
        a[vl * kT + c * kW] = fdz * pot;
        a[vl * kD + c * kT] = 0.0;
        a[vl * kW + c * kT] = fdz * dpdt;
        a[vl * kT + c * kT] = id + fdz * wt;
    }

    //! The terms of the numerical flux at the face fv in the rows of the node k: in the
    //! columns of the face node of the diagonal block, and the off-diagonal block L (fv = 0)
    //! or G (fv = 1), which is zero at the bottom and top boundaries.
    FELIB_VI_INLINE void MatFace(size_t l, size_t k, size_t fv, size_t kz) const
    {
        const size_t nw = vl * Nv * nez, kM = fv * (Nv - 1);
        const size_t pM = Pos(l, kM, kz), pP = Pos(l, NbK(fv, kz), NbKz(fv, kz));
        const Real s = IsBnd(fv, kz) ? 0.0 : 1.0;  // 0 at the boundaries, where the flux is reflected:
        const Real m = 2.0 - s;                    // the terms of the mass flux are doubled
        const Real fac =
            0.5 * impl_fac * RGsqrtV(l, ix.Node(l, k, kz)) * lift[k + Nv * fv] * f.fscale[ix.Face(l, fv, kz)];
        const Real pen = fac * alph[l + vl * (kz + fv)];
        const Real t1 = pen * GsqrtVIn(l, fv, kz);
        const Real t2 = fv == 0 ? -fac : fac;
        const Real potM = w[pM + nw * kPOT], wtM = w[pM + nw * kWT], dpM = w[pM + nw * kDPDT];
        const Real potP = w[pP + nw * kPOT], wtP = w[pP + nw * kWT], dpP = w[pP + nw * kDPDT];
        const size_t c = vl * kN;

        Real* const a = A + astride * kz + l + vl * 3 * k + c * 3 * kM;
        a[vl * kD + c * kD] += s * t1;
        a[vl * kT + c * kD] += m * t2 * potM * wtM;
        a[vl * kD + c * kW] -= m * t2;
        a[vl * kW + c * kW] += m * t1;
        a[vl * kT + c * kW] -= m * t2 * potM;
        a[vl * kW + c * kT] -= s * t2 * dpM;
        a[vl * kT + c * kT] += s * t1 - m * t2 * wtM;

        Real* const o = (fv == 0 ? L : G) + l + vl * 3 * k + c * 3 * kz;
        const Real o1 = s * pen * GsqrtVEx(l, fv, kz), o2 = s * t2;
        o[vl * kD + c * kD] = -o1;
        o[vl * kW + c * kD] = 0.0;
        o[vl * kT + c * kD] = -o2 * potP * wtP;
        o[vl * kD + c * kW] = o2;
        o[vl * kW + c * kW] = -o1;
        o[vl * kT + c * kW] = o2 * potP;
        o[vl * kD + c * kT] = 0.0;
        o[vl * kW + c * kT] = o2 * dpP;
        o[vl * kT + c * kT] = -o1 + o2 * wtP;
    }

    FELIB_VI_INLINE void Add(size_t l, size_t k, size_t kz) const
    {
        const size_t p = l + vl * (3 * k + kN * kz);
        q[PosVar(l, k, kz, kPrgVarDDENS)] += b[p + vl * kD];
        q[PosVar(l, k, kz, kPrgVarMOMZ)] += b[p + vl * kW];
        q[PosVar(l, k, kz, kPrgVarDRHOT)] += b[p + vl * kT];
    }

    // --- outputs --------------------------------------------------------------------

    //! (q - q_s) / impl_fac
    FELIB_VI_INLINE void OutImplicit(size_t l, size_t k, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz);
        for (size_t v = 0; v < kPrgVarNum; ++v) f.dt[v][n] = (q[PosVar(l, k, kz, v)] - f.qs[v][n]) / impl_fac;
    }

    //! F(q) for impl_fac = 0
    FELIB_VI_INLINE void OutExplicit(size_t l, size_t k, size_t kz) const
    {
        const size_t n = ix.Node(l, k, kz);
        Real t[3];
        Tend(l, k, kz, t);
        f.dt[kPrgVarDDENS][n] = t[kD];
        f.dt[kPrgVarMOMZ][n] = t[kW];
        f.dt[kPrgVarDRHOT][n] = t[kT];
        f.dt[kPrgVarMOMX][n] = TendUv(l, k, kz, 0);
        f.dt[kPrgVarMOMY][n] = TendUv(l, k, kz, 1);
    }
};

struct ViFlags {
    bool implicit, cal_alph, factorize;
};

//! Fortran cal_vi, after q is set to q^n.
template <typename Exec, typename K>
void RunVi(const Exec& ex, const K& kn, const ViFlags& flags)
{
    constexpr size_t Nv = K::kNv;
    const size_t nez = kn.nez;
    if (flags.cal_alph) ex.For(1, nez + 1, [=](size_t l, size_t, size_t i) { kn.Alpha(l, i); });
    if (flags.implicit) {
        ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.RhsUv(l, k, kz); });
        if (flags.factorize) ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.MatUv(l, k, kz); });
        ex.SolveUv(kn, flags.factorize);
        ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.AddUv(l, k, kz); });
    }
    ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.Flux(l, k, kz); });
    ex.For(2, nez, [=](size_t l, size_t fv, size_t kz) { kn.FaceFlux(l, fv, kz); });
    if (flags.implicit) {
        ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.Rhs(l, k, kz); });
        ex.SolveVar3(kn, flags.factorize);
        ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.Add(l, k, kz); });
        ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.OutImplicit(l, k, kz); });
    } else {
        ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) { kn.OutExplicit(l, k, kz); });
    }
}

#ifdef _OPENACC

//! All the columns at once, one thread per node or column.
struct DeviceExec {
    size_t ncol;

    template <typename F>
    void For(size_t n1, size_t n2, F f) const
    {
        utility::ParallelFor(ncol, n1, n2, f);
    }

    template <typename K>
    void SolveUv(const K& kn, bool factorize) const
    {
        Real *const b = kn.b_uv, *const D = kn.D_uv, *const G = kn.G_uv;
        const Real* const L = kn.L_uv;
        const size_t s = kn.vl, nez = kn.nez;
        utility::ParallelFor(
            ncol, [=](size_t l) { hevi::SolveUvColumn<K::kNv>(b + l, D + l, L + l, G + l, s, nez, factorize); });
    }

    template <typename K>
    void SolveVar3(const K& kn, bool factorize) const
    {
        constexpr size_t Nv = K::kNv;
        const size_t s = kn.vl, nez = kn.nez;
        if (factorize) {
            utility::ParallelFor(ncol, Nv * Nv, nez,
                                 [=](size_t l, size_t kk, size_t kz) { kn.MatVolume(l, kk % Nv, kk / Nv, kz); });
            utility::ParallelFor(ncol, Nv, nez, [=](size_t l, size_t k, size_t kz) {
                kn.MatFace(l, k, 0, kz);
                kn.MatFace(l, k, 1, kz);
            });
        }
        Real *const b = kn.b, *const A = kn.A, *const G = kn.G;
        const Real* const L = kn.L;
        int* const ipiv = kn.ipiv;
        if (factorize) {
            utility::ParallelFor(ncol, [=](size_t l) {
                hevi::SolveVar3Column<Nv>(b + l, A + l, ipiv + l, L + l, G + l, s, nez, true);
            });
        } else {
            utility::ParallelFor(ncol, [=](size_t l) {
                hevi::SolveVar3Column<Nv>(b + l, A + l, ipiv + l, L + l, G + l, s, nez, false);
            });
        }
    }
};

#else

//! One block of VL columns, by one thread.
template <size_t VL>
struct HostExec {
    template <typename F>
    void For(size_t n1, size_t n2, F f) const
    {
        for (size_t i2 = 0; i2 < n2; ++i2) {
            for (size_t i1 = 0; i1 < n1; ++i1) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t l = 0; l < VL; ++l) f(l, i1, i2);
            }
        }
    }

    template <typename K>
    void SolveUv(const K& kn, bool factorize) const
    {
        hevi::SolveUvLanes<VL, K::kNv>(kn.b_uv, kn.D_uv, kn.L_uv, kn.G_uv, kn.nez, factorize);
    }

    template <typename K>
    void SolveVar3(const K& kn, bool factorize) const
    {
        constexpr size_t Nv = K::kNv;
        const auto build = [&kn](size_t kz) {
            const K kl = kn;
            for (size_t k2 = 0; k2 < Nv; ++k2) {
                for (size_t k = 0; k < Nv; ++k) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t l = 0; l < VL; ++l) kl.MatVolume(l, k, k2, kz);
                }
            }
            for (size_t fv = 0; fv < 2; ++fv) {
                for (size_t k = 0; k < Nv; ++k) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t l = 0; l < VL; ++l) kl.MatFace(l, k, fv, kz);
                }
            }
        };
        hevi::SolveVar3Lanes<VL, Nv>(kn.b, kn.A, kn.ipiv, kn.L, kn.G, kn.nez, factorize, kn.astride, build);
    }
};

//! A buffer of the calling thread, at least n elements, kept between calls.
template <typename T>
T* ThreadBuffer(size_t n)
{
    static thread_local std::vector<T> buf;
    if (buf.size() < n) buf.resize(n);
    return buf.data();
}

#endif

//! The arrays of CalVi for one local mesh.
struct ViArrays {
    ViFields f;
    FieldIndex ix;
    size_t ncol, nblk, nez;
    const Real *dz, *vfilter, *lift;
    Real impl_fac;
    bool keep_lu;  //< the factors are kept in the store (all the layers)
    Real *alph, *D_uv, *L_uv, *G_uv, *A, *L, *G;
    int* ipiv;
    Real* work;  //< device: q, w, df, b_uv, b
};

template <typename K>
void SetConstants(K& kn, const ViArrays& a)
{
    constexpr size_t Nv = K::kNv;
    const auto& c = common::Const();
    kn.nez = a.nez;
    kn.impl_fac = a.impl_fac;
    kn.grav = c.GRAV;
    kn.pres00 = c.PRE00;
    kn.rpres00 = 1.0 / c.PRE00;
    kn.gamm = c.CPdry / c.CVdry;
    std::copy(a.dz, a.dz + Nv * Nv, kn.dz);
    std::copy(a.vfilter, a.vfilter + Nv * Nv, kn.vfilter);
    std::copy(a.lift, a.lift + Nv * 2, kn.lift);
}

//! Sizes per column of the arrays not reused: q, w, df, b_uv, b.
constexpr size_t WorkSize(size_t nv, size_t nez) { return nez * (nv * (kPrgVarNum + 6 + 2 + 3) + 2 * 3); }

template <typename K>
void SetWork(K& kn, Real* p, size_t vl, size_t nez)
{
    constexpr size_t Nv = K::kNv;
    kn.vl = vl;
    kn.q = p;
    kn.w = kn.q + vl * Nv * nez * kPrgVarNum;
    kn.df = kn.w + vl * Nv * nez * 6;
    kn.b_uv = kn.df + vl * 2 * nez * 3;
    kn.b = kn.b_uv + vl * Nv * nez * 2;
}

template <size_t Nv>
void CalViImpl(const ViArrays& a, const ViFlags& flags)
{
    const size_t nez = a.nez;
#ifdef _OPENACC
    using K = ViKernel<FieldIndex, Nv>;
    K kn;
    SetConstants(kn, a);
    SetWork(kn, a.work, a.ncol, nez);
    kn.ix = a.ix;
    kn.f = a.f;
    kn.astride = a.ncol * K::kN * K::kN;
    kn.alph = a.alph;
    kn.D_uv = a.D_uv;
    kn.L_uv = a.L_uv;
    kn.G_uv = a.G_uv;
    kn.A = a.A;
    kn.L = a.L;
    kn.G = a.G;
    kn.ipiv = a.ipiv;
    const DeviceExec ex{a.ncol};
    ex.For(Nv, nez, [=](size_t l, size_t k, size_t kz) {
        const size_t n = kn.ix.Node(l, k, kz);
        for (size_t v = 0; v < kPrgVarNum; ++v) kn.q[kn.PosVar(l, k, kz, v)] = kn.f.q0[v][n];
    });
    RunVi(ex, kn, flags);
    utility::Fence();
#else
    constexpr size_t VL = RhotHevi::kLanes;
    using K = ViKernel<LaneIndex<VL, Nv>, Nv>;
    constexpr size_t kN = K::kN;
    constexpr size_t kNumIn = kPrgVarNum + 10;  // q_s, and the hydrostatic, thermodynamic and metric fields
    const size_t nf = VL * Nv * nez;
    const size_t size_lu = a.keep_lu ? 0 : VL * (4 * Nv * nez + kN * kN + 2 * 3 * kN * nez);
    const size_t size = VL * WorkSize(Nv, nez) + nf * (kNumIn + kPrgVarNum) + VL * (4 + 2 * nez) + size_lu;
    FELIB_OMP(omp parallel for)
    for (size_t ib = 0; ib < a.nblk; ++ib) {
        Real* const buf = ThreadBuffer<Real>(size);
        K kn;
        SetConstants(kn, a);
        SetWork(kn, buf, VL, nez);
        kn.alph = a.alph + VL * (nez + 1) * ib;
        if (a.keep_lu) {
            kn.astride = VL * kN * kN;
            kn.D_uv = a.D_uv + VL * Nv * 2 * nez * ib;
            kn.L_uv = a.L_uv + VL * Nv * nez * ib;
            kn.G_uv = a.G_uv + VL * Nv * nez * ib;
            kn.A = a.A + VL * kN * kN * nez * ib;
            kn.L = a.L + VL * kN * 3 * nez * ib;
            kn.G = a.G + VL * kN * 3 * nez * ib;
            kn.ipiv = a.ipiv + VL * kN * nez * ib;
        } else {
            kn.astride = 0;
            kn.D_uv = buf + (size - size_lu);
            kn.L_uv = kn.D_uv + VL * Nv * 2 * nez;
            kn.G_uv = kn.L_uv + VL * Nv * nez;
            kn.A = kn.G_uv + VL * Nv * nez;
            kn.L = kn.A + VL * kN * kN;
            kn.G = kn.L + VL * kN * 3 * nez;
            kn.ipiv = ThreadBuffer<int>(VL * kN);
        }

        // Gather the fields of the columns. The lanes after the last column repeat it.
        size_t col[VL];
        for (size_t l = 0; l < VL; ++l) col[l] = std::min(ib * VL + l, a.ncol - 1);
        Real* const in = buf + VL * WorkSize(Nv, nez);
        const Real* const src[kNumIn] = {a.f.qs[0],     a.f.qs[1],    a.f.qs[2], a.f.qs[3], a.f.qs[4],
                                         a.f.dens_hyd,  a.f.pres_hyd, a.f.therm_hyd, a.f.rtot,  a.f.cvtot,
                                         a.f.cptot,     a.f.gsqrt,    a.f.g13,   a.f.g23,   a.f.e33};
        Real* const out = in + nf * kNumIn;
        Real* const metric2d = out + nf * kPrgVarNum;  // GsqrtH, G11, G12, G22
        Real* const fscale = metric2d + VL * 4;
        for (size_t kz = 0; kz < nez; ++kz) {
            size_t node[VL];
            for (size_t l = 0; l < VL; ++l) node[l] = a.ix.Node(col[l], 0, kz);
            for (size_t v = 0; v < kNumIn + kPrgVarNum; ++v) {
                const Real* const s = v < kNumIn ? src[v] : a.f.q0[v - kNumIn];
                Real* const d = (v < kNumIn ? in + nf * v : kn.q + nf * (v - kNumIn)) + VL * Nv * kz;
                for (size_t k = 0; k < Nv; ++k) {
                    for (size_t l = 0; l < VL; ++l) d[l + VL * k] = s[node[l] + a.ix.nh2 * k];
                }
            }
            for (size_t fv = 0; fv < 2; ++fv) {
                for (size_t l = 0; l < VL; ++l) fscale[l + VL * (fv + 2 * kz)] = a.f.fscale[a.ix.Face(col[l], fv, kz)];
            }
        }
        const Real* const src2d[4] = {a.f.gsqrth, a.f.g11, a.f.g12, a.f.g22};
        for (size_t v = 0; v < 4; ++v) {
            for (size_t l = 0; l < VL; ++l) metric2d[l + VL * v] = src2d[v][col[l]];
        }
        for (size_t v = 0; v < kPrgVarNum; ++v) {
            kn.f.q0[v] = nullptr;
            kn.f.qs[v] = in + nf * v;
            kn.f.dt[v] = out + nf * v;
        }
        const Real* const g = in + nf * kPrgVarNum;
        kn.f.dens_hyd = g;
        kn.f.pres_hyd = g + nf;
        kn.f.therm_hyd = g + nf * 2;
        kn.f.rtot = g + nf * 3;
        kn.f.cvtot = g + nf * 4;
        kn.f.cptot = g + nf * 5;
        kn.f.gsqrt = g + nf * 6;
        kn.f.g13 = g + nf * 7;
        kn.f.g23 = g + nf * 8;
        kn.f.e33 = g + nf * 9;
        kn.f.gsqrth = metric2d;
        kn.f.g11 = metric2d + VL;
        kn.f.g12 = metric2d + VL * 2;
        kn.f.g22 = metric2d + VL * 3;
        kn.f.fscale = fscale;

        RunVi(HostExec<VL>{}, kn, flags);

        const size_t nl = std::min(VL, a.ncol - ib * VL);
        for (size_t kz = 0; kz < nez; ++kz) {
            size_t node[VL];
            for (size_t l = 0; l < nl; ++l) node[l] = a.ix.Node(col[l], 0, kz);
            for (size_t v = 0; v < kPrgVarNum; ++v) {
                const Real* const s = out + nf * v + VL * Nv * kz;
                for (size_t k = 0; k < Nv; ++k) {
                    for (size_t l = 0; l < nl; ++l) a.f.dt[v][node[l] + a.ix.nh2 * k] = s[l + VL * k];
                }
            }
        }
    }
#endif
}

template <size_t... P>
void DispatchNv(size_t nv, const ViArrays& a, const ViFlags& flags, std::index_sequence<P...>)
{
    ((nv == P + 2 && (CalViImpl<P + 2>(a, flags), true)) || ...);
}

template <typename T>
void Grow(utility::DualArray<T>& a, size_t n)
{
    if (a.size() < n) a = utility::DualArray<T>(n);
}

}  // namespace

void RhotHevi::CalVi(const TendViews& dt, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                     const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                     const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                     const LocalMeshField3D& THERM_hyd, const PrgViews& q0, const LocalMeshField3D& Rtot,
                     const LocalMeshField3D& CVtot, const LocalMeshField3D& CPtot, Real impl_fac)
{
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    for (const LocalMeshField3D* x :
         {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DENS_hyd, &PRES_hyd, &THERM_hyd, &Rtot, &CVtot, &CPtot}) {
        if (&x->Mesh() != &lc || x->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument("nonhydro3d::RhotHevi::CalVi: the fields must be kNodesVal fields on one local mesh");
        }
    }
    const auto& elem = lc.RefElem3D();
    const auto m = lc.DeviceData();
    const size_t np = static_cast<size_t>(elem.Np()), nv = static_cast<size_t>(elem.Nnode_v());
    const size_t nh2 = static_cast<size_t>(elem.Nfp_v()), ne = m.Ne, nez = m.NeZ;
    const auto check = [&](const auto& v) {
        if (v.extent(0) != np || v.extent(1) < ne || (ne > 0 && v.data() == nullptr)) {
            throw std::invalid_argument("nonhydro3d::RhotHevi::CalVi: an array of dt or q0 is not (Np, n >= Ne)");
        }
    };
    for (const auto* v : {&dt.DENS_dt, &dt.MOMX_dt, &dt.MOMY_dt, &dt.MOMZ_dt, &dt.RHOT_dt}) check(*v);
    for (const auto* v : {&q0.DDENS, &q0.MOMX, &q0.MOMY, &q0.MOMZ, &q0.DRHOT}) check(*v);
    const size_t id = static_cast<size_t>(lc.LcdomID());
    if (id >= store_.size() || nv * nv != Dz_.size()) {
        throw std::invalid_argument("nonhydro3d::RhotHevi::CalVi: the local mesh is not that of the constructor");
    }
    if (ne == 0) return;

    const auto val = [](const LocalMeshField3D& x) { return static_cast<const Real*>(x.DeviceData().val.data()); };
    ViArrays a;
    a.f.q0[kPrgVarDDENS] = q0.DDENS.data();
    a.f.q0[kPrgVarMOMX] = q0.MOMX.data();
    a.f.q0[kPrgVarMOMY] = q0.MOMY.data();
    a.f.q0[kPrgVarMOMZ] = q0.MOMZ.data();
    a.f.q0[kPrgVarDRHOT] = q0.DRHOT.data();
    a.f.qs[kPrgVarDDENS] = val(DDENS);
    a.f.qs[kPrgVarMOMX] = val(MOMX);
    a.f.qs[kPrgVarMOMY] = val(MOMY);
    a.f.qs[kPrgVarMOMZ] = val(MOMZ);
    a.f.qs[kPrgVarDRHOT] = val(DRHOT);
    a.f.dt[kPrgVarDDENS] = dt.DENS_dt.data();
    a.f.dt[kPrgVarMOMX] = dt.MOMX_dt.data();
    a.f.dt[kPrgVarMOMY] = dt.MOMY_dt.data();
    a.f.dt[kPrgVarMOMZ] = dt.MOMZ_dt.data();
    a.f.dt[kPrgVarDRHOT] = dt.RHOT_dt.data();
    a.f.dens_hyd = val(DENS_hyd);
    a.f.pres_hyd = val(PRES_hyd);
    a.f.therm_hyd = val(THERM_hyd);
    a.f.rtot = val(Rtot);
    a.f.cvtot = val(CVtot);
    a.f.cptot = val(CPtot);
    a.f.gsqrt = m.Gsqrt.data();
    a.f.g13 = &m.GI3(0, 0, 0);
    a.f.g23 = &m.GI3(0, 0, 1);
    a.f.e33 = &m.Escale(0, 0, 2, 2);
    a.f.gsqrth = m.GsqrtH.data();
    a.f.g11 = &m.GIJ(0, 0, 0, 0);
    a.f.g12 = &m.GIJ(0, 0, 0, 1);
    a.f.g22 = &m.GIJ(0, 0, 1, 1);
    a.f.fscale = m.Fscale.data();
    a.ix = FieldIndex{nh2, np, static_cast<size_t>(elem.NfpTot()),
                      static_cast<size_t>(elem.Nfp_h() * elem.Nfaces_h()), m.Ne2D};
    a.ncol = nh2 * m.Ne2D;
    a.nez = nez;
    const size_t vl = utility::kHasDevice ? a.ncol : kLanes;
    a.nblk = (a.ncol + vl - 1) / vl;
    a.dz = Dz_.data();
    a.vfilter = VFilter_.data();
    a.lift = LiftV_.data();
    a.impl_fac = impl_fac;

    ViStore& st = store_[id];
    const size_t nc = vl * a.nblk, n3 = 3 * nv;
    ViFlags flags;
    flags.implicit = std::abs(impl_fac) > 0.0;
    flags.cal_alph = !st.alph_valid;
    flags.factorize = flags.implicit && !(st.lu_valid && st.lu_impl_fac == impl_fac);
    a.keep_lu = reuse_lu_ || utility::kHasDevice;
    Grow(st.alph, nc * (nez + 1));
    if (flags.implicit && a.keep_lu) {
        Grow(st.D_uv, nc * nv * 2 * nez);
        Grow(st.L_uv, nc * nv * nez);
        Grow(st.G_uv, nc * nv * nez);
        Grow(st.A, nc * n3 * n3 * nez);
        Grow(st.L, nc * n3 * 3 * nez);
        Grow(st.G, nc * n3 * 3 * nez);
        Grow(st.ipiv, nc * n3 * nez);
    }
    if (utility::kHasDevice) Grow(vi_work_, nc * WorkSize(nv, nez));
    a.alph = st.alph.DeviceData();
    a.D_uv = st.D_uv.DeviceData();
    a.L_uv = st.L_uv.DeviceData();
    a.G_uv = st.G_uv.DeviceData();
    a.A = st.A.DeviceData();
    a.L = st.L.DeviceData();
    a.G = st.G.DeviceData();
    a.ipiv = st.ipiv.DeviceData();
    a.work = vi_work_.DeviceData();

    if (flags.factorize) st.lu_valid = false;
    DispatchNv(nv, a, flags, std::make_index_sequence<15>{});
    if (reuse_lu_) {
        st.alph_valid = true;
        if (flags.factorize) {
            st.lu_valid = true;
            st.lu_impl_fac = impl_fac;
        }
    }
}

void RhotHevi::Release()
{
    for (ViStore& s : store_) {
        s.alph_valid = false;
        s.lu_valid = false;
    }
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
