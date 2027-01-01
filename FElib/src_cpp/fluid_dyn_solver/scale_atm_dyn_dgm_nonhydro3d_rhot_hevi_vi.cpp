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

// The implicit part of RhotHevi (CalVi, Release). From the top of this file:
//  1. ViKernel: the formulas at a node, common to the CPU and the GPU
//     (Fortran eval_Ax, eval_Ax_uv, vi_cal_del_flux_dyn, construct_block and construct_block_uv);
//  2. RunVi: the order of the calculation (Fortran cal_vi);
//  3. DeviceExec and HostExec: the loops and the direct solvers on the GPU and the CPU;
//  4. CalViImpl: the arrays for the kernel. The GPU handles all the columns at once. On the CPU,
//     each thread copies the fields of kLanes columns into a buffer, and handles them together;
//  5. RhotHevi::CalVi.

// The member functions of ViKernel are called in the loops over the lanes (HostExec::For), which
// are vectorized only if all the calls are inlined. GCC does not always do it by itself:
//  - FELIB_VI_INLINE: the function is always inlined;
//  - FELIB_VI_FLATTEN: all the calls in the function are inlined, including those of lambdas.
#if defined(__GNUC__) && !defined(__NVCOMPILER)
#define FELIB_VI_INLINE __attribute__((always_inline)) inline
#define FELIB_VI_FLATTEN __attribute__((flatten))
#else
#define FELIB_VI_INLINE inline
#define FELIB_VI_FLATTEN
#endif

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

namespace {

using std::size_t;

// Indices of the variables in the (DENS, MOMZ, RHOT) system (Fortran DENS_VID_LC, ...)
constexpr size_t kDENS = 0, kMOMZ = 1, kRHOT = 2;

// ---------------------------------------------------------------------------
// The fields
// ---------------------------------------------------------------------------

//! The inputs and outputs of the kernel. Their nodes are given by FieldIndex or LaneIndex.
struct ViFields {
    // At the nodes. The order of the variables is that of kPrgVar*.
    const Real* prg0[kPrgVarNum];  //!< the state at the time level n (Fortran DDENS0_, ...)
    const Real* prg[kPrgVarNum];   //!< the state before the implicit stage (Fortran DDENS_, ...)
    Real* dt[kPrgVarNum];          //!< the tendencies
    const Real *DENS_hyd, *PRES_hyd, *THERM_hyd, *Rtot, *CVtot, *CPtot;
    const Real *Gsqrt, *G13, *G23, *E33;
    // At the horizontal nodes (columns)
    const Real *GsqrtH, *G11, *G12, *G22;
    // At the nodes of the bottom and top faces
    const Real* Fscale;
};

//! The fields at the nodes and at the horizontal nodes, which the CPU copies into its buffer.
constexpr const Real* ViFields::*kNodeFields[] = {
    &ViFields::DENS_hyd, &ViFields::PRES_hyd, &ViFields::THERM_hyd, &ViFields::Rtot, &ViFields::CVtot,
    &ViFields::CPtot,    &ViFields::Gsqrt,    &ViFields::G13,       &ViFields::G23,  &ViFields::E33};
constexpr const Real* ViFields::*kColumnFields[] = {&ViFields::GsqrtH, &ViFields::G11, &ViFields::G12, &ViFields::G22};
constexpr size_t kNodeFieldNum = std::size(kNodeFields), kColumnFieldNum = std::size(kColumnFields);

//! The positions in the original fields, (Np, Ne) and (NfpTot, Ne).
//! l: the column, pv: the node in the vertical direction, f: the bottom (0) or top (1) face, ke_z: the layer.
struct FieldIndex {
    size_t Nfp_v, Np, NfpTot, Nfp_hface, Ne2D;
    FELIB_VI_INLINE size_t Node(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t ke2D = l / Nfp_v, ij = l - ke2D * Nfp_v;
        return ij + Nfp_v * pv + Np * (ke2D + Ne2D * ke_z);
    }
    FELIB_VI_INLINE size_t Face(size_t l, size_t f, size_t ke_z) const
    {
        const size_t ke2D = l / Nfp_v, ij = l - ke2D * Nfp_v;
        return Nfp_hface + ij + Nfp_v * f + NfpTot * (ke2D + Ne2D * ke_z);
    }
};

//! The positions in the buffer of VL columns, (VL, Nv, NeZ) and (VL, 2, NeZ).
template <size_t VL, size_t Nv>
struct LaneIndex {
    FELIB_VI_INLINE size_t Node(size_t l, size_t pv, size_t ke_z) const { return l + VL * (pv + Nv * ke_z); }
    FELIB_VI_INLINE size_t Face(size_t l, size_t f, size_t ke_z) const { return l + VL * (f + 2 * ke_z); }
};

//! The matrices of the two systems and their LU factors (see scale_atm_dyn_dgm_hevi_linalgebra.hpp).
//! N = 3 Nv, and vl is the number of columns in a block.
struct ViMatrices {
    Real* D_uv;  //!< (vl, Nv, 2, NeZ)
    Real* L_uv;  //!< (vl, Nv, NeZ)
    Real* G_uv;  //!< (vl, Nv, NeZ)
    Real* A;     //!< (vl, 3, Nv, 3, Nv, NeZ), or one layer only (ViKernel::A_stride = 0)
    Real* L;     //!< (vl, 3, Nv, 3, NeZ)
    Real* G;     //!< (vl, 3, Nv, 3, NeZ) (Fortran Ublk)
    int* ipiv;   //!< (vl, N, NeZ), or one layer only
};

// ---------------------------------------------------------------------------
// 1. The formulas at a node
// ---------------------------------------------------------------------------

//! The sum of a[i * Sa] * b[i * sb] for i in [0, N), unrolled so that the loops over the
//! lanes around it are vectorized.
template <size_t Sa, size_t... I>
FELIB_VI_INLINE Real DotFixed(const Real* a, const Real* b, size_t sb, std::index_sequence<I...>)
{
    return (... + (a[I * Sa] * b[I * sb]));
}

//! The formulas of the implicit part at a node. The indices are
//!   l: the column (lane), pv: the node in the vertical direction, ke_z: the element layer,
//!   f: the bottom (0) or top (1) face of the layer.
//! At a face, M is the node of the layer itself, and P that of the neighboring layer; at the
//! bottom and top boundaries of the domain, P is the same node as M.
template <typename Index, size_t Nv_>
struct ViKernel {
    static constexpr size_t Nv = Nv_, N = 3 * Nv;

    Index index;
    ViFields in;
    size_t vl, NeZ;
    Real impl_fac, Grav, PRES00, rP0, gamm;
    Real Dz[Nv * Nv], VFilter[Nv * Nv], LiftV[Nv * 2];

    // Work arrays: use the functions below
    Real *PROG_VARS_, *vol_, *del_flux_, *alph_, *b_uv_, *b_;
    ViMatrices mat;
    size_t A_stride;  //!< the distance between A of two layers: vl*N*N, or 0 (one layer only)

    // Variables of Vol: the vertical fluxes times GsqrtV, and the coefficients of the matrix
    static constexpr size_t kFluxDENS = 0, kFluxRHOT = 1, kFluxMOMZ = 2;
    static constexpr size_t kPOT = 3, kWT = 4, kDPDRHOT = 5;  // RHOT/DENS, vertical velocity, d(PRES)/d(RHOT)
    static constexpr size_t kVolNum = 6;

    // --- Elements of the arrays -------------------------------------------------------

    //! The state of the iteration, v = kPrgVar*.
    FELIB_VI_INLINE Real& PROG_VARS(size_t l, size_t pv, size_t ke_z, size_t v) const
    {
        return PROG_VARS_[l + vl * (pv + Nv * (ke_z + NeZ * v))];
    }
    //! The variables at the volume nodes, v = kFluxDENS, ..., kDPDRHOT.
    FELIB_VI_INLINE Real& Vol(size_t l, size_t pv, size_t ke_z, size_t v) const
    {
        return vol_[l + vl * (pv + Nv * (ke_z + NeZ * v))];
    }
    FELIB_VI_INLINE Real& del_flux(size_t l, size_t f, size_t ke_z, size_t v) const
    {
        return del_flux_[l + vl * (f + 2 * (ke_z + NeZ * v))];
    }
    //! The wave speed at the face f of the layer ke_z (one value for each interface of the layers).
    FELIB_VI_INLINE Real& alph(size_t l, size_t f, size_t ke_z) const { return alph_[l + vl * (ke_z + f)]; }

    //! The right-hand sides and the matrices. v, v2: kDENS, kMOMZ, kRHOT (uv: 0 for MOMX, 1 for MOMY).
    FELIB_VI_INLINE Real& b_uv(size_t l, size_t pv, size_t v, size_t ke_z) const
    {
        return b_uv_[l + vl * (pv + Nv * (v + 2 * ke_z))];
    }
    FELIB_VI_INLINE Real& b(size_t l, size_t v, size_t pv, size_t ke_z) const
    {
        return b_[l + vl * (v + 3 * pv + N * ke_z)];
    }
    FELIB_VI_INLINE Real& A(size_t l, size_t v, size_t pv, size_t v2, size_t pv2, size_t ke_z) const
    {
        return mat.A[l + vl * (v + 3 * pv + N * (v2 + 3 * pv2)) + A_stride * ke_z];
    }
    //! The block of the lower layer, L (f = 0), or of the upper layer, G (f = 1).
    FELIB_VI_INLINE Real& LG(size_t f, size_t l, size_t v, size_t pv, size_t v2, size_t ke_z) const
    {
        return (f == 0 ? mat.L : mat.G)[l + vl * (v + 3 * pv + N * (v2 + 3 * ke_z))];
    }

    // --- Metric and neighboring nodes ---------------------------------------------------

    FELIB_VI_INLINE Real GsqrtV(size_t l, size_t pv, size_t ke_z) const
    {
        return in.Gsqrt[index.Node(l, pv, ke_z)] / in.GsqrtH[l];
    }
    FELIB_VI_INLINE Real RGsqrtV(size_t l, size_t pv, size_t ke_z) const
    {
        return in.GsqrtH[l] / in.Gsqrt[index.Node(l, pv, ke_z)];
    }
    FELIB_VI_INLINE Real Fscale(size_t l, size_t f, size_t ke_z) const { return in.Fscale[index.Face(l, f, ke_z)]; }

    //! Whether the face f of the layer ke_z is the bottom or top boundary of the domain.
    FELIB_VI_INLINE bool IsBnd(size_t f, size_t ke_z) const { return f == 0 ? ke_z == 0 : ke_z + 1 == NeZ; }
    //! pv and ke_z of the nodes M and P at the face f of the layer ke_z.
    FELIB_VI_INLINE size_t PvM(size_t f) const { return f * (Nv - 1); }
    FELIB_VI_INLINE size_t PvP(size_t f, size_t ke_z) const { return (f == 0) != IsBnd(f, ke_z) ? Nv - 1 : 0; }
    FELIB_VI_INLINE size_t KeZP(size_t f, size_t ke_z) const
    {
        return IsBnd(f, ke_z) ? ke_z : (f == 0 ? ke_z - 1 : ke_z + 1);
    }

    //! The product of a 1D matrix (Dz or VFilter) and q at the node pv of a layer. q0: q at pv = 0.
    FELIB_VI_INLINE Real Apply(const Real* matrix, size_t pv, const Real& q0) const
    {
        return DotFixed<Nv>(matrix + pv, &q0, vl, std::make_index_sequence<Nv>{});
    }

    // --- Wave speed ---------------------------------------------------------------------

    //! |WT| + the speed of the sound waves in the vertical direction of the general coordinate.
    FELIB_VI_INLINE Real CalcWaveSpeed(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t p = index.Node(l, pv, ke_z);
        const Real RGsqrtV_ = RGsqrtV(l, pv, ke_z), G13 = in.G13[p], G23 = in.G23[p];
        const Real Gxz = in.G11[l] * G13 + in.G12[l] * G23;
        const Real Gyz = in.G12[l] * G13 + in.G22[l] * G23;
        const Real RDENS = 1.0 / (in.DENS_hyd[p] + PROG_VARS(l, pv, ke_z, kPrgVarDDENS));
        const Real WT = (PROG_VARS(l, pv, ke_z, kPrgVarMOMZ) * RGsqrtV_ + G13 * PROG_VARS(l, pv, ke_z, kPrgVarMOMX)
                         + G23 * PROG_VARS(l, pv, ke_z, kPrgVarMOMY)) * RDENS;
        const Real RHOT = in.THERM_hyd[p] + PROG_VARS(l, pv, ke_z, kPrgVarDRHOT);
        const Real PRES = PRES00 * pow(in.Rtot[p] * rP0 * RHOT, in.CPtot[p] / in.CVtot[p]);
        return std::abs(WT) + std::sqrt((RGsqrtV_ * RGsqrtV_ + G13 * Gxz + G23 * Gyz) * gamm * PRES * RDENS);
    }

    //! alph at the interface i, below the layer i (i = 0..NeZ): the larger one of the two sides. The
    //! bottom and top boundaries have the inner side only.
    FELIB_VI_INLINE void SetAlph(size_t l, size_t i) const
    {
        const size_t ke_z_low = i > 0 ? i - 1 : 0, pv_low = i > 0 ? Nv - 1 : 0;
        const size_t ke_z_up = i < NeZ ? i : NeZ - 1, pv_up = i < NeZ ? 0 : Nv - 1;
        const Real low = CalcWaveSpeed(l, pv_low, ke_z_low), up = CalcWaveSpeed(l, pv_up, ke_z_up);
        alph(l, 0, i) = low > up ? low : up;
    }

    // --- MOMX and MOMY (the uv system) ----------------------------------------------------

    //! The numerical flux of the variable vid at the face f: only the penalty term, which is
    //! proportional to the jump of GsqrtV q, as in HEVE.
    FELIB_VI_INLINE Real CalcDelFluxUV(size_t l, size_t f, size_t ke_z, size_t vid) const
    {
        const size_t pvM = PvM(f), pvP = PvP(f, ke_z), ke_zP = KeZP(f, ke_z);
        return -0.5 * Fscale(l, f, ke_z) * alph(l, f, ke_z)
               * (GsqrtV(l, pvP, ke_zP) * PROG_VARS(l, pvP, ke_zP, vid)
                  - GsqrtV(l, pvM, ke_z) * PROG_VARS(l, pvM, ke_z, vid));
    }

    //! The tendency of MOMX or MOMY, vid = kPrgVarMOMX or kPrgVarMOMY (Fortran eval_Ax_uv).
    FELIB_VI_INLINE Real CalcTendUV(size_t l, size_t pv, size_t ke_z, size_t vid) const
    {
        const Real del_flux_b = CalcDelFluxUV(l, 0, ke_z, vid), del_flux_t = CalcDelFluxUV(l, 1, ke_z, vid);
        return -(LiftV[pv] * del_flux_b + LiftV[pv + Nv] * del_flux_t) * RGsqrtV(l, pv, ke_z);
    }

    FELIB_VI_INLINE void SetRhsUV(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t p = index.Node(l, pv, ke_z);
        b_uv(l, pv, 0, ke_z) = impl_fac * CalcTendUV(l, pv, ke_z, kPrgVarMOMX)
                               - PROG_VARS(l, pv, ke_z, kPrgVarMOMX) + in.prg[kPrgVarMOMX][p];
        b_uv(l, pv, 1, ke_z) = impl_fac * CalcTendUV(l, pv, ke_z, kPrgVarMOMY)
                               - PROG_VARS(l, pv, ke_z, kPrgVarMOMY) + in.prg[kPrgVarMOMY][p];
    }

    //! The matrix of the uv system (Fortran construct_block_uv). Zero at the bottom and top boundaries.
    FELIB_VI_INLINE void SetMatrixUV(size_t l, size_t pv, size_t ke_z) const
    {
        const Real fac = 0.5 * impl_fac * RGsqrtV(l, pv, ke_z);
        const Real sw_b = IsBnd(0, ke_z) ? 0.0 : 1.0, sw_t = IsBnd(1, ke_z) ? 0.0 : 1.0;
        const Real pen_b = sw_b * fac * LiftV[pv] * Fscale(l, 0, ke_z) * alph(l, 0, ke_z);
        const Real pen_t = sw_t * fac * LiftV[pv + Nv] * Fscale(l, 1, ke_z) * alph(l, 1, ke_z);
        const size_t i = l + vl * (pv + Nv * ke_z), i_b = l + vl * (pv + Nv * 2 * ke_z), i_t = i_b + vl * Nv;
        mat.D_uv[i_b] = pen_b * GsqrtV(l, PvM(0), ke_z);
        mat.D_uv[i_t] = pen_t * GsqrtV(l, PvM(1), ke_z);
        mat.L_uv[i] = -pen_b * GsqrtV(l, PvP(0, ke_z), KeZP(0, ke_z));
        mat.G_uv[i] = -pen_t * GsqrtV(l, PvP(1, ke_z), KeZP(1, ke_z));
    }

    //! Add the solution of the uv system.
    FELIB_VI_INLINE void UpdateUV(size_t l, size_t pv, size_t ke_z) const
    {
        PROG_VARS(l, pv, ke_z, kPrgVarMOMX) += b_uv(l, pv, 0, ke_z);
        PROG_VARS(l, pv, ke_z, kPrgVarMOMY) += b_uv(l, pv, 1, ke_z);
    }

    // --- DENS, MOMZ and RHOT ----------------------------------------------------------------

    //! The fluxes at the volume nodes and the coefficients of the matrix.
    FELIB_VI_INLINE void CalcFlux(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t p = index.Node(l, pv, ke_z);
        const Real GsqrtV_ = GsqrtV(l, pv, ke_z);
        const Real RDENS = 1.0 / (in.DENS_hyd[p] + PROG_VARS(l, pv, ke_z, kPrgVarDDENS));
        const Real RHOT = in.THERM_hyd[p] + PROG_VARS(l, pv, ke_z, kPrgVarDRHOT);
        const Real CPtot_ov_CVtot = in.CPtot[p] / in.CVtot[p];
        const Real PRES = PRES00 * pow(in.Rtot[p] * rP0 * RHOT, CPtot_ov_CVtot);
        const Real FluxDENS = PROG_VARS(l, pv, ke_z, kPrgVarMOMZ)
                              + GsqrtV_ * in.G13[p] * PROG_VARS(l, pv, ke_z, kPrgVarMOMX)
                              + GsqrtV_ * in.G23[p] * PROG_VARS(l, pv, ke_z, kPrgVarMOMY);
        const Real POT = RHOT * RDENS;
        Vol(l, pv, ke_z, kFluxDENS) = FluxDENS;
        Vol(l, pv, ke_z, kFluxRHOT) = POT * FluxDENS;
        Vol(l, pv, ke_z, kFluxMOMZ) = PRES - in.PRES_hyd[p];
        Vol(l, pv, ke_z, kPOT) = POT;
        Vol(l, pv, ke_z, kWT) = FluxDENS * RDENS;
        Vol(l, pv, ke_z, kDPDRHOT) = CPtot_ov_CVtot * PRES / RHOT;
    }

    //! The numerical flux at the face f (Fortran vi_cal_del_flux_dyn). The penalty terms are
    //! proportional to the jump of GsqrtV q, as in HEVE. At the bottom and top boundaries, the mass
    //! flux is reflected by changing MOMZ only, because MOMX and MOMY are solved separately (HEVE:
    //! the momentum in the halo is given by the boundary condition).
    FELIB_VI_INLINE void CalcDelFlux(size_t l, size_t f, size_t ke_z) const
    {
        const size_t pvM = PvM(f), pvP = PvP(f, ke_z), ke_zP = KeZP(f, ke_z);
        const Real nz = f == 0 ? -1.0 : 1.0;
        const Real bnd = IsBnd(f, ke_z) ? 1.0 : 0.0;
        const Real hf = 0.5 * Fscale(l, f, ke_z), alph_ = alph(l, f, ke_z);
        const Real GsqrtV_M = GsqrtV(l, pvM, ke_z), GsqrtV_P = GsqrtV(l, pvP, ke_zP);

        const Real DDENS_M = PROG_VARS(l, pvM, ke_z, kPrgVarDDENS), DDENS_P = PROG_VARS(l, pvP, ke_zP, kPrgVarDDENS);
        const Real DRHOT_M = PROG_VARS(l, pvM, ke_z, kPrgVarDRHOT), DRHOT_P = PROG_VARS(l, pvP, ke_zP, kPrgVarDRHOT);
        const Real FluxDENS_M = Vol(l, pvM, ke_z, kFluxDENS);
        const Real FluxDENS_P = (1.0 - 2.0 * bnd) * Vol(l, pvP, ke_zP, kFluxDENS);
        const Real MOMZ_M = PROG_VARS(l, pvM, ke_z, kPrgVarMOMZ);
        // at the boundaries: -MOMZ - 2 GsqrtV (G13 MOMX + G23 MOMY)
        const Real MOMZ_P = PROG_VARS(l, pvP, ke_zP, kPrgVarMOMZ) - 2.0 * bnd * FluxDENS_M;

        del_flux(l, f, ke_z, kDENS) = hf * ((FluxDENS_P - FluxDENS_M) * nz
                                            - alph_ * (GsqrtV_P * DDENS_P - GsqrtV_M * DDENS_M));
        del_flux(l, f, ke_z, kMOMZ) = hf * ((Vol(l, pvP, ke_zP, kFluxMOMZ) - Vol(l, pvM, ke_z, kFluxMOMZ)) * nz
                                            - alph_ * (GsqrtV_P * MOMZ_P - GsqrtV_M * MOMZ_M));
        del_flux(l, f, ke_z, kRHOT) = hf * ((Vol(l, pvP, ke_zP, kPOT) * FluxDENS_P
                                             - Vol(l, pvM, ke_z, kPOT) * FluxDENS_M) * nz
                                            - alph_ * (GsqrtV_P * DRHOT_P - GsqrtV_M * DRHOT_M));
    }

    //! (E33 Dz Flux + LiftV del_flux) / GsqrtV. flux_id: kFluxDENS, ..., v: kDENS, ....
    FELIB_VI_INLINE Real CalcDiv(size_t l, size_t pv, size_t ke_z, size_t flux_id, size_t v) const
    {
        const Real E33 = in.E33[index.Node(l, pv, ke_z)];
        return (E33 * Apply(Dz, pv, Vol(l, 0, ke_z, flux_id))
                + (LiftV[pv] * del_flux(l, 0, ke_z, v) + LiftV[pv + Nv] * del_flux(l, 1, ke_z, v)))
               * RGsqrtV(l, pv, ke_z);
    }

    //! The tendencies of DENS, MOMZ and RHOT (Fortran eval_Ax).
    FELIB_VI_INLINE void CalcTend(size_t l, size_t pv, size_t ke_z, Real (&tend)[3]) const
    {
        const Real drho = Apply(VFilter, pv, PROG_VARS(l, 0, ke_z, kPrgVarDDENS));
        tend[kDENS] = -CalcDiv(l, pv, ke_z, kFluxDENS, kDENS);
        tend[kMOMZ] = -CalcDiv(l, pv, ke_z, kFluxMOMZ, kMOMZ) - Grav * drho;
        tend[kRHOT] = -CalcDiv(l, pv, ke_z, kFluxRHOT, kRHOT);
    }

    FELIB_VI_INLINE void SetRhs(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t p = index.Node(l, pv, ke_z);
        Real tend[3];
        CalcTend(l, pv, ke_z, tend);
        b(l, kDENS, pv, ke_z) = impl_fac * tend[kDENS] - PROG_VARS(l, pv, ke_z, kPrgVarDDENS) + in.prg[kPrgVarDDENS][p];
        b(l, kMOMZ, pv, ke_z) = impl_fac * tend[kMOMZ] - PROG_VARS(l, pv, ke_z, kPrgVarMOMZ) + in.prg[kPrgVarMOMZ][p];
        b(l, kRHOT, pv, ke_z) = impl_fac * tend[kRHOT] - PROG_VARS(l, pv, ke_z, kPrgVarDRHOT) + in.prg[kPrgVarDRHOT][p];
    }

    //! The volume terms of the matrix (Fortran construct_block): the 3 x 3 elements at the rows of the
    //! node pv and the columns of the node pv2 in the diagonal block.
    FELIB_VI_INLINE void SetMatrixVolume(size_t l, size_t pv, size_t pv2, size_t ke_z) const
    {
        const Real Id = pv == pv2 ? 1.0 : 0.0;
        const Real E33 = in.E33[index.Node(l, pv, ke_z)];
        const Real fac_dz = E33 * RGsqrtV(l, pv, ke_z) * (impl_fac * Dz[pv + Nv * pv2]);
        const Real POT = Vol(l, pv2, ke_z, kPOT), WT = Vol(l, pv2, ke_z, kWT), DPDRHOT = Vol(l, pv2, ke_z, kDPDRHOT);
        // d / d DENS
        A(l, kDENS, pv, kDENS, pv2, ke_z) = Id;
        A(l, kMOMZ, pv, kDENS, pv2, ke_z) = impl_fac * Grav * VFilter[pv + Nv * pv2];
        A(l, kRHOT, pv, kDENS, pv2, ke_z) = -fac_dz * POT * WT;
        // d / d MOMZ
        A(l, kDENS, pv, kMOMZ, pv2, ke_z) = fac_dz;
        A(l, kMOMZ, pv, kMOMZ, pv2, ke_z) = Id;
        A(l, kRHOT, pv, kMOMZ, pv2, ke_z) = fac_dz * POT;
        // d / d RHOT
        A(l, kDENS, pv, kRHOT, pv2, ke_z) = 0.0;
        A(l, kMOMZ, pv, kRHOT, pv2, ke_z) = fac_dz * DPDRHOT;
        A(l, kRHOT, pv, kRHOT, pv2, ke_z) = Id + fac_dz * WT;
    }

    //! The terms of the numerical flux at the face f in the rows of the node pv (Fortran
    //! construct_block): added to the columns of the node M in the diagonal block, and set in the
    //! block of the neighboring layer, L (f = 0) or G (f = 1).
    FELIB_VI_INLINE void SetMatrixFace(size_t l, size_t pv, size_t f, size_t ke_z) const
    {
        const size_t pvM = PvM(f), pvP = PvP(f, ke_z), ke_zP = KeZP(f, ke_z);
        // At the bottom and top boundaries, where the mass flux is reflected, sw = 0 and the terms of
        // the mass flux are doubled. The block of the neighboring layer is zero there.
        const Real sw = IsBnd(f, ke_z) ? 0.0 : 1.0;
        const Real sw_refl = 2.0 - sw;
        const Real fac = 0.5 * impl_fac * RGsqrtV(l, pv, ke_z) * LiftV[pv + Nv * f] * Fscale(l, f, ke_z);
        const Real pen = fac * alph(l, f, ke_z);
        const Real tmp1 = pen * GsqrtV(l, pvM, ke_z);  // penalty term
        const Real tmp2 = f == 0 ? -fac : fac;         // fac * nz

        const Real POT = Vol(l, pvM, ke_z, kPOT), WT = Vol(l, pvM, ke_z, kWT), DPDRHOT = Vol(l, pvM, ke_z, kDPDRHOT);
        // d / d DENS
        A(l, kDENS, pv, kDENS, pvM, ke_z) += sw * tmp1;
        A(l, kRHOT, pv, kDENS, pvM, ke_z) += sw_refl * tmp2 * POT * WT;
        // d / d MOMZ
        A(l, kDENS, pv, kMOMZ, pvM, ke_z) -= sw_refl * tmp2;
        A(l, kMOMZ, pv, kMOMZ, pvM, ke_z) += sw_refl * tmp1;
        A(l, kRHOT, pv, kMOMZ, pvM, ke_z) -= sw_refl * tmp2 * POT;
        // d / d RHOT
        A(l, kMOMZ, pv, kRHOT, pvM, ke_z) -= sw * tmp2 * DPDRHOT;
        A(l, kRHOT, pv, kRHOT, pvM, ke_z) += sw * tmp1 - sw_refl * tmp2 * WT;

        const Real POT_P = Vol(l, pvP, ke_zP, kPOT), WT_P = Vol(l, pvP, ke_zP, kWT);
        const Real DPDRHOT_P = Vol(l, pvP, ke_zP, kDPDRHOT);
        const Real tmp1_P = sw * pen * GsqrtV(l, pvP, ke_zP), tmp2_P = sw * tmp2;
        // d / d DENS
        LG(f, l, kDENS, pv, kDENS, ke_z) = -tmp1_P;
        LG(f, l, kMOMZ, pv, kDENS, ke_z) = 0.0;
        LG(f, l, kRHOT, pv, kDENS, ke_z) = -tmp2_P * POT_P * WT_P;
        // d / d MOMZ
        LG(f, l, kDENS, pv, kMOMZ, ke_z) = tmp2_P;
        LG(f, l, kMOMZ, pv, kMOMZ, ke_z) = -tmp1_P;
        LG(f, l, kRHOT, pv, kMOMZ, ke_z) = tmp2_P * POT_P;
        // d / d RHOT
        LG(f, l, kDENS, pv, kRHOT, ke_z) = 0.0;
        LG(f, l, kMOMZ, pv, kRHOT, ke_z) = tmp2_P * DPDRHOT_P;
        LG(f, l, kRHOT, pv, kRHOT, ke_z) = -tmp1_P + tmp2_P * WT_P;
    }

    //! Add the solution of the (DENS, MOMZ, RHOT) system.
    FELIB_VI_INLINE void Update(size_t l, size_t pv, size_t ke_z) const
    {
        PROG_VARS(l, pv, ke_z, kPrgVarDDENS) += b(l, kDENS, pv, ke_z);
        PROG_VARS(l, pv, ke_z, kPrgVarMOMZ) += b(l, kMOMZ, pv, ke_z);
        PROG_VARS(l, pv, ke_z, kPrgVarDRHOT) += b(l, kRHOT, pv, ke_z);
    }

    // --- Output -----------------------------------------------------------------------------

    //! (q - q_s) / impl_fac
    FELIB_VI_INLINE void OutputImplicitTend(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t p = index.Node(l, pv, ke_z);
        for (size_t v = 0; v < kPrgVarNum; ++v) {
            in.dt[v][p] = (PROG_VARS(l, pv, ke_z, v) - in.prg[v][p]) / impl_fac;
        }
    }

    //! F(q^n), for impl_fac = 0
    FELIB_VI_INLINE void OutputTend(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t p = index.Node(l, pv, ke_z);
        Real tend[3];
        CalcTend(l, pv, ke_z, tend);
        in.dt[kPrgVarDDENS][p] = tend[kDENS];
        in.dt[kPrgVarMOMZ][p] = tend[kMOMZ];
        in.dt[kPrgVarDRHOT][p] = tend[kRHOT];
        in.dt[kPrgVarMOMX][p] = CalcTendUV(l, pv, ke_z, kPrgVarMOMX);
        in.dt[kPrgVarMOMY][p] = CalcTendUV(l, pv, ke_z, kPrgVarMOMY);
    }
};

// ---------------------------------------------------------------------------
// 2. The order of the calculation
// ---------------------------------------------------------------------------

struct ViFlags {
    bool implicit;   //!< impl_fac /= 0
    bool cal_alph;   //!< calculate alph, or reuse it
    bool factorize;  //!< make the matrices and their LU factors, or reuse them
};

//! Fortran cal_vi, after PROG_VARS is set to q^n. exec.For(n1, n2, f) calls f(l, i1, i2) for all columns l.
template <typename Exec, typename Kernel>
void RunVi(const Exec& exec, const Kernel& kernel, const ViFlags& flags)
{
    constexpr size_t Nv = Kernel::Nv;
    const size_t NeZ = kernel.NeZ;
    if (flags.cal_alph) {
        exec.For(1, NeZ + 1, [=](size_t l, size_t, size_t i) { kernel.SetAlph(l, i); });
    }

    if (flags.implicit) {  // solve for MOMX and MOMY
        exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.SetRhsUV(l, pv, ke_z); });
        if (flags.factorize) {
            exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.SetMatrixUV(l, pv, ke_z); });
        }
        exec.SolveUV(kernel, flags.factorize);
        exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.UpdateUV(l, pv, ke_z); });
    }

    exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.CalcFlux(l, pv, ke_z); });
    exec.For(2, NeZ, [=](size_t l, size_t f, size_t ke_z) { kernel.CalcDelFlux(l, f, ke_z); });
    if (flags.implicit) {  // solve for DENS, MOMZ and RHOT
        exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.SetRhs(l, pv, ke_z); });
        exec.Solve(kernel, flags.factorize);
        exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.Update(l, pv, ke_z); });
        exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.OutputImplicitTend(l, pv, ke_z); });
    } else {
        exec.For(Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) { kernel.OutputTend(l, pv, ke_z); });
    }
}

// ---------------------------------------------------------------------------
// 3. The loops and the direct solvers
// ---------------------------------------------------------------------------

#ifdef _OPENACC

//! All the columns at once, one thread per node or column.
struct DeviceExec {
    size_t column_num;

    template <typename F>
    void For(size_t n1, size_t n2, F f) const
    {
        utility::ParallelFor(column_num, n1, n2, f);
    }

    template <typename Kernel>
    void SolveUV(const Kernel& kernel, bool factorize) const
    {
        Real *const b = kernel.b_uv_, *const D = kernel.mat.D_uv, *const G = kernel.mat.G_uv;
        const Real* const L = kernel.mat.L_uv;
        const size_t vl = kernel.vl, NeZ = kernel.NeZ;
        utility::ParallelFor(column_num, [=](size_t l) {
            hevi::SolveUvColumn<Kernel::Nv>(b + l, D + l, L + l, G + l, vl, NeZ, factorize);
        });
    }

    template <typename Kernel>
    void Solve(const Kernel& kernel, bool factorize) const
    {
        constexpr size_t Nv = Kernel::Nv;
        const size_t vl = kernel.vl, NeZ = kernel.NeZ;
        if (factorize) {
            utility::ParallelFor(column_num, Nv * Nv, NeZ, [=](size_t l, size_t pv_pv2, size_t ke_z) {
                kernel.SetMatrixVolume(l, pv_pv2 % Nv, pv_pv2 / Nv, ke_z);
            });
            utility::ParallelFor(column_num, Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) {
                kernel.SetMatrixFace(l, pv, 0, ke_z);
                kernel.SetMatrixFace(l, pv, 1, ke_z);
            });
        }
        Real *const b = kernel.b_, *const A = kernel.mat.A, *const G = kernel.mat.G;
        const Real* const L = kernel.mat.L;
        int* const ipiv = kernel.mat.ipiv;
        // factorize is given as a constant: a kernel for each value
        if (factorize) {
            utility::ParallelFor(column_num, [=](size_t l) {
                hevi::SolveVar3Column<Nv>(b + l, A + l, ipiv + l, L + l, G + l, vl, NeZ, true);
            });
        } else {
            utility::ParallelFor(column_num, [=](size_t l) {
                hevi::SolveVar3Column<Nv>(b + l, A + l, ipiv + l, L + l, G + l, vl, NeZ, false);
            });
        }
    }
};

#else

//! One block of VL columns, by one thread.
template <size_t VL>
struct HostExec {
    template <typename F>
    FELIB_VI_FLATTEN void For(size_t n1, size_t n2, F f) const
    {
        for (size_t i2 = 0; i2 < n2; ++i2) {
            for (size_t i1 = 0; i1 < n1; ++i1) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t l = 0; l < VL; ++l) f(l, i1, i2);
            }
        }
    }

    template <typename Kernel>
    void SolveUV(const Kernel& kernel, bool factorize) const
    {
        const ViMatrices& mat = kernel.mat;
        hevi::SolveUvLanes<VL, Kernel::Nv>(kernel.b_uv_, mat.D_uv, mat.L_uv, mat.G_uv, kernel.NeZ, factorize);
    }

    template <typename Kernel>
    void Solve(const Kernel& kernel, bool factorize) const
    {
        constexpr size_t Nv = Kernel::Nv;
        const auto set_matrix = [&kernel](size_t ke_z) {
            const Kernel k = kernel;
            for (size_t pv2 = 0; pv2 < Nv; ++pv2) {
                for (size_t pv = 0; pv < Nv; ++pv) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t l = 0; l < VL; ++l) k.SetMatrixVolume(l, pv, pv2, ke_z);
                }
            }
            for (size_t f = 0; f < 2; ++f) {
                for (size_t pv = 0; pv < Nv; ++pv) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t l = 0; l < VL; ++l) k.SetMatrixFace(l, pv, f, ke_z);
                }
            }
        };
        const ViMatrices& mat = kernel.mat;
        hevi::SolveVar3Lanes<VL, Nv>(kernel.b_, mat.A, mat.ipiv, mat.L, mat.G, kernel.NeZ, factorize, kernel.A_stride,
                                     set_matrix);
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

// ---------------------------------------------------------------------------
// 4. The arrays for the kernel
// ---------------------------------------------------------------------------

//! The arguments of CalViImpl, for one local mesh.
struct ViArgs {
    ViFields fields;
    FieldIndex index;
    size_t column_num, block_num, NeZ;
    const Real *Dz, *VFilter, *LiftV;
    Real impl_fac;
    Real* alph;      //!< (vl, NeZ + 1, block_num)
    bool store_mat;  //!< whether mat is used; if not, the matrices are in the buffer of the thread (CPU)
    ViMatrices mat;  //!< all the blocks and layers
    Real* work;      //!< used only on the GPU: the arrays set by SetWorkArrays
};

template <typename Kernel>
void SetConstants(Kernel& kernel, const ViArgs& args)
{
    constexpr size_t Nv = Kernel::Nv;
    const auto& c = common::Const();
    kernel.NeZ = args.NeZ;
    kernel.impl_fac = args.impl_fac;
    kernel.Grav = c.GRAV;
    kernel.PRES00 = c.PRE00;
    kernel.rP0 = 1.0 / c.PRE00;
    kernel.gamm = c.CPdry / c.CVdry;
    std::copy(args.Dz, args.Dz + Nv * Nv, kernel.Dz);
    std::copy(args.VFilter, args.VFilter + Nv * Nv, kernel.VFilter);
    std::copy(args.LiftV, args.LiftV + Nv * 2, kernel.LiftV);
}

//! The size of the arrays set by SetWorkArrays, for one column.
constexpr size_t WorkSize(size_t Nv, size_t NeZ) { return NeZ * (Nv * (kPrgVarNum + 6 + 2 + 3) + 2 * 3); }

//! PROG_VARS, Vol, del_flux, b_uv and b in the array work.
template <typename Kernel>
void SetWorkArrays(Kernel& kernel, Real* work, size_t vl)
{
    const size_t layer = vl * Kernel::Nv, NeZ = kernel.NeZ;
    kernel.vl = vl;
    kernel.PROG_VARS_ = work;
    kernel.vol_ = kernel.PROG_VARS_ + layer * NeZ * kPrgVarNum;
    kernel.del_flux_ = kernel.vol_ + layer * NeZ * Kernel::kVolNum;
    kernel.b_uv_ = kernel.del_flux_ + vl * 2 * NeZ * 3;
    kernel.b_ = kernel.b_uv_ + layer * 2 * NeZ;
}

#ifdef _OPENACC

template <size_t Nv>
void CalViImpl(const ViArgs& args, const ViFlags& flags)
{
    using Kernel = ViKernel<FieldIndex, Nv>;
    Kernel kernel;
    SetConstants(kernel, args);
    SetWorkArrays(kernel, args.work, args.column_num);
    kernel.index = args.index;
    kernel.in = args.fields;
    kernel.alph_ = args.alph;
    kernel.mat = args.mat;
    kernel.A_stride = args.column_num * Kernel::N * Kernel::N;

    const DeviceExec exec{args.column_num};
    exec.For(Nv, args.NeZ, [=](size_t l, size_t pv, size_t ke_z) {
        const size_t p = kernel.index.Node(l, pv, ke_z);
        for (size_t v = 0; v < kPrgVarNum; ++v) kernel.PROG_VARS(l, pv, ke_z, v) = kernel.in.prg0[v][p];
    });
    RunVi(exec, kernel, flags);
    utility::Fence();
}

#else

//! The columns of a block, and the copies of their fields.
template <size_t VL, size_t Nv>
struct ColumnBlock {
    const FieldIndex& index;
    size_t NeZ;
    size_t column[VL];  //!< the lanes after the last column of the mesh repeat it
    size_t valid_num;   //!< the number of the other lanes
    size_t node[VL];    //!< the node of the column at pv = 0 and ke_z = 0

    ColumnBlock(const ViArgs& args, size_t block) : index(args.index), NeZ(args.NeZ)
    {
        for (size_t l = 0; l < VL; ++l) column[l] = std::min(block * VL + l, args.column_num - 1);
        valid_num = std::min(VL, args.column_num - block * VL);
        for (size_t l = 0; l < VL; ++l) node[l] = index.Node(column[l], 0, 0);
    }
    //! The distance from node[l] to the node (pv, ke_z) of the same column.
    size_t Offset(size_t pv, size_t ke_z) const { return index.Nfp_v * pv + index.Np * index.Ne2D * ke_z; }

    //! buf (VL, Nv, NeZ) <- field (Np, Ne)
    void Gather(const Real* field, Real* buf) const
    {
        for (size_t ke_z = 0; ke_z < NeZ; ++ke_z) {
            for (size_t pv = 0; pv < Nv; ++pv) {
                const Real* const src = field + Offset(pv, ke_z);
                Real* const dst = buf + VL * (pv + Nv * ke_z);
                for (size_t l = 0; l < VL; ++l) dst[l] = src[node[l]];
            }
        }
    }

    //! field (Np, Ne) <- buf (VL, Nv, NeZ)
    void Scatter(const Real* buf, Real* field) const
    {
        for (size_t ke_z = 0; ke_z < NeZ; ++ke_z) {
            for (size_t pv = 0; pv < Nv; ++pv) {
                const Real* const src = buf + VL * (pv + Nv * ke_z);
                Real* const dst = field + Offset(pv, ke_z);
                for (size_t l = 0; l < valid_num; ++l) dst[node[l]] = src[l];
            }
        }
    }

    //! buf (VL, 2, NeZ) <- Fscale (NfpTot, Ne)
    void GatherFace(const Real* Fscale, Real* buf) const
    {
        for (size_t ke_z = 0; ke_z < NeZ; ++ke_z) {
            for (size_t f = 0; f < 2; ++f) {
                for (size_t l = 0; l < VL; ++l) buf[l + VL * (f + 2 * ke_z)] = Fscale[index.Face(column[l], f, ke_z)];
            }
        }
    }
};

template <size_t Nv>
void CalViImpl(const ViArgs& args, const ViFlags& flags)
{
    constexpr size_t VL = RhotHevi::kLanes;
    using Kernel = ViKernel<LaneIndex<VL, Nv>, Nv>;
    constexpr size_t N = Kernel::N;
    const size_t NeZ = args.NeZ;
    const ViFields& fields = args.fields;

    // The sizes of the arrays for one block
    const size_t node_size = VL * Nv * NeZ;
    const size_t D_uv_size = VL * Nv * 2 * NeZ, LG_uv_size = VL * Nv * NeZ;
    const size_t A_layer_size = VL * N * N, LG_size = VL * N * 3 * NeZ;
    const size_t fields_size = node_size * (kNodeFieldNum + 2 * kPrgVarNum) + VL * kColumnFieldNum + VL * 2 * NeZ;
    const size_t mat_size = args.store_mat ? 0 : D_uv_size + 2 * LG_uv_size + A_layer_size + 2 * LG_size;

    FELIB_OMP(omp parallel for)
    for (size_t block = 0; block < args.block_num; ++block) {
        Real* buf = ThreadBuffer<Real>(VL * WorkSize(Nv, NeZ) + fields_size + mat_size);
        const auto take = [&buf](size_t size) { return std::exchange(buf, buf + size); };  // the next part of buf

        Kernel kernel;
        SetConstants(kernel, args);
        SetWorkArrays(kernel, take(VL * WorkSize(Nv, NeZ)), VL);
        kernel.alph_ = args.alph + VL * (NeZ + 1) * block;

        // Copy the fields of the columns
        const ColumnBlock<VL, Nv> columns(args, block);
        for (size_t v = 0; v < kPrgVarNum; ++v) {
            columns.Gather(fields.prg0[v], &kernel.PROG_VARS(0, 0, 0, v));
            kernel.in.prg0[v] = nullptr;
            Real* const prg = take(node_size);
            columns.Gather(fields.prg[v], prg);
            kernel.in.prg[v] = prg;
            kernel.in.dt[v] = take(node_size);
        }
        for (const auto field : kNodeFields) {
            Real* const copy = take(node_size);
            columns.Gather(fields.*field, copy);
            kernel.in.*field = copy;
        }
        for (const auto field : kColumnFields) {
            Real* const copy = take(VL);
            for (size_t l = 0; l < VL; ++l) copy[l] = (fields.*field)[columns.column[l]];
            kernel.in.*field = copy;
        }
        Real* const Fscale = take(VL * 2 * NeZ);
        columns.GatherFace(fields.Fscale, Fscale);
        kernel.in.Fscale = Fscale;

        // The matrices
        if (args.store_mat) {
            const ViMatrices& mat = args.mat;
            kernel.mat = {mat.D_uv + D_uv_size * block,        mat.L_uv + LG_uv_size * block,
                          mat.G_uv + LG_uv_size * block,       mat.A + A_layer_size * NeZ * block,
                          mat.L + LG_size * block,             mat.G + LG_size * block,
                          mat.ipiv + VL * N * NeZ * block};
            kernel.A_stride = A_layer_size;
        } else {
            kernel.mat = {take(D_uv_size),    take(LG_uv_size), take(LG_uv_size),
                          take(A_layer_size), take(LG_size),    take(LG_size),
                          ThreadBuffer<int>(VL * N)};
            kernel.A_stride = 0;
        }

        RunVi(HostExec<VL>{}, kernel, flags);

        for (size_t v = 0; v < kPrgVarNum; ++v) columns.Scatter(kernel.in.dt[v], fields.dt[v]);
    }
}

#endif

//! Calls CalViImpl<Nv> for Nv = I + 2.
template <size_t... I>
void DispatchNv(size_t Nv, const ViArgs& args, const ViFlags& flags, std::index_sequence<I...>)
{
    ((Nv == I + 2 && (CalViImpl<I + 2>(args, flags), true)) || ...);
}

template <typename T>
T* Reserve(utility::DualArray<T>& array, size_t size)
{
    if (array.size() < size) array = utility::DualArray<T>(size);
    return array.DeviceData();
}

ViFields GetViFields(const TendViews& dt, const ViInput& input)
{
    const auto lmesh = input.prg.DDENS.Mesh().DeviceData();
    ViFields f;
    f.prg0[kPrgVarDDENS] = input.prg0.DDENS.data();
    f.prg0[kPrgVarMOMX] = input.prg0.MOMX.data();
    f.prg0[kPrgVarMOMY] = input.prg0.MOMY.data();
    f.prg0[kPrgVarMOMZ] = input.prg0.MOMZ.data();
    f.prg0[kPrgVarDRHOT] = input.prg0.DRHOT.data();
    f.prg[kPrgVarDDENS] = input.prg.DDENS.DeviceVal().data();
    f.prg[kPrgVarMOMX] = input.prg.MOMX.DeviceVal().data();
    f.prg[kPrgVarMOMY] = input.prg.MOMY.DeviceVal().data();
    f.prg[kPrgVarMOMZ] = input.prg.MOMZ.DeviceVal().data();
    f.prg[kPrgVarDRHOT] = input.prg.DRHOT.DeviceVal().data();
    f.dt[kPrgVarDDENS] = dt.DENS_dt.data();
    f.dt[kPrgVarMOMX] = dt.MOMX_dt.data();
    f.dt[kPrgVarMOMY] = dt.MOMY_dt.data();
    f.dt[kPrgVarMOMZ] = dt.MOMZ_dt.data();
    f.dt[kPrgVarDRHOT] = dt.RHOT_dt.data();
    f.DENS_hyd = input.hyd.DENS_hyd.DeviceVal().data();
    f.PRES_hyd = input.hyd.PRES_hyd.DeviceVal().data();
    f.THERM_hyd = input.hyd.THERM_hyd.DeviceVal().data();
    f.Rtot = input.Rtot.DeviceVal().data();
    f.CVtot = input.CVtot.DeviceVal().data();
    f.CPtot = input.CPtot.DeviceVal().data();
    f.Gsqrt = lmesh.Gsqrt.data();
    f.G13 = &lmesh.GI3(0, 0, 0);
    f.G23 = &lmesh.GI3(0, 0, 1);
    f.E33 = &lmesh.Escale(0, 0, 2, 2);
    f.GsqrtH = lmesh.GsqrtH.data();
    f.G11 = &lmesh.GIJ(0, 0, 0, 0);
    f.G12 = &lmesh.GIJ(0, 0, 0, 1);
    f.G22 = &lmesh.GIJ(0, 0, 1, 1);
    f.Fscale = lmesh.Fscale.data();
    return f;
}

void CheckViArgs(const std::string& caller, const TendViews& dt, const ViInput& input)
{
    const auto& [DDENS, MOMX, MOMY, MOMZ, DRHOT] = input.prg;
    const auto& [DENS_hyd, PRES_hyd, THERM_hyd] = input.hyd;
    CheckFields(caller, {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DENS_hyd, &PRES_hyd, &THERM_hyd, &input.Rtot,
                         &input.CVtot, &input.CPtot});
    const size_t Np = DDENS.Mesh().RefElem3D().Np(), Ne = DDENS.Mesh().Ne();
    const auto check = [&](const auto& view) {
        if (view.extent(0) != Np || view.extent(1) < Ne || view.data() == nullptr) {
            throw std::invalid_argument(caller + ": an array of dt or prg0 is not (Np, n >= Ne)");
        }
    };
    for (const auto* v : {&dt.DENS_dt, &dt.MOMX_dt, &dt.MOMY_dt, &dt.MOMZ_dt, &dt.RHOT_dt}) check(*v);
    const PrgViews& prg0 = input.prg0;
    for (const auto* v : {&prg0.DDENS, &prg0.MOMX, &prg0.MOMY, &prg0.MOMZ, &prg0.DRHOT}) check(*v);
}

}  // namespace

// ---------------------------------------------------------------------------
// 5. CalVi
// ---------------------------------------------------------------------------

void RhotHevi::CalVi(const TendViews& dt, const ViInput& input, Real impl_fac)
{
    const std::string caller = "nonhydro3d::RhotHevi::CalVi";
    CheckViArgs(caller, dt, input);

    const mesh::LocalMesh3D& mesh = input.prg.DDENS.Mesh();
    const auto& elem = mesh.RefElem3D();
    const size_t Nv = elem.Nnode_v(), Nfp_v = elem.Nfp_v(), Ne2D = mesh.DeviceData().Ne2D, NeZ = mesh.DeviceData().NeZ;
    const size_t n = mesh.LcdomID();
    if (n >= store_.size() || Nv * Nv != Dz_.size()) {
        throw std::invalid_argument(caller + ": the local mesh is not that of the constructor");
    }
    ViStore& store = store_[n];

    ViFlags flags;
    flags.implicit = std::abs(impl_fac) > 0.0;
    flags.cal_alph = !store.alph_valid;
    flags.factorize = flags.implicit && !(store.lu_valid && store.lu_impl_fac == impl_fac);

    ViArgs args;
    args.fields = GetViFields(dt, input);
    args.index = {Nfp_v, size_t(elem.Np()), size_t(elem.NfpTot()), size_t(elem.Nfp_h() * elem.Nfaces_h()), Ne2D};
    args.Dz = Dz_.data();
    args.VFilter = VFilter_.data();
    args.LiftV = LiftV_.data();
    args.impl_fac = impl_fac;

    // The arrays of all the blocks. vl: the number of columns in a block
    args.NeZ = NeZ;
    args.column_num = Nfp_v * Ne2D;
    const size_t vl = utility::kHasDevice ? args.column_num : kLanes;
    args.block_num = (args.column_num + vl - 1) / vl;
    const size_t lane_num = vl * args.block_num, N = 3 * Nv;
    args.alph = Reserve(store.alph, lane_num * (NeZ + 1));
    args.store_mat = reuse_lu_ || utility::kHasDevice;
    if (flags.implicit && args.store_mat) {
        args.mat = {Reserve(store.D_uv, lane_num * Nv * 2 * NeZ), Reserve(store.L_uv, lane_num * Nv * NeZ),
                    Reserve(store.G_uv, lane_num * Nv * NeZ),     Reserve(store.A, lane_num * N * N * NeZ),
                    Reserve(store.L, lane_num * N * 3 * NeZ),     Reserve(store.G, lane_num * N * 3 * NeZ),
                    Reserve(store.ipiv, lane_num * N * NeZ)};
    } else {
        args.mat = {};
    }
    args.work = utility::kHasDevice ? Reserve(vi_work_, lane_num * WorkSize(Nv, NeZ)) : nullptr;

    if (flags.factorize) store.lu_valid = false;
    DispatchNv(Nv, args, flags, std::make_index_sequence<15>{});
    if (reuse_lu_) {
        store.alph_valid = true;
        if (flags.factorize) {
            store.lu_valid = true;
            store.lu_impl_fac = impl_fac;
        }
    }
}

void RhotHevi::Release()
{
    for (ViStore& store : store_) {
        store.alph_valid = false;
        store.lu_valid = false;
    }
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
