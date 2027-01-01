#include "bl_turbulence/scale_atm_phy_bl_dgm_common.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "element/scale_element_line.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hevi_linalgebra.hpp"
#include "utility/device.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

// The structure of this file:
//  1. the fields and their positions;
//  2. the arrays of the columns (Columns) and the matrices of the line element (LineMatrices);
//  3. the LU factorization of a block;
//  4. ColumnSolver: the matrix (Fortran construct_matbnd_sip) and the block Thomas algorithm (Fortran vi_solve);
//  5. CalcTendencyLocal: the loops over the columns. The GPU handles each column in a thread. On the CPU, each thread
//     copies kLanes columns into a buffer, and handles them together;
//  6. AtmPhyBlDgmVDiff.

// The functions called in the loops over the lanes, which are vectorized only if all the calls are inlined.
#if defined(__GNUC__) && !defined(__NVCOMPILER)
#define FELIB_BL_INLINE __attribute__((always_inline)) inline
#else
#define FELIB_BL_INLINE inline
#endif

namespace FElib {
namespace bl_turbulence {

using std::size_t;

namespace {

namespace hevi = fluid_dyn_solver::hevi;

// ---------------------------------------------------------------------------
// 1. The fields
// ---------------------------------------------------------------------------

//! The positions in the fields, (Np, Ne) and (NfpTot, Ne).
//! l: the column, pv: the node in the vertical direction, f: the bottom (0) or top (1) face, ke_z: the layer.
struct FieldIndex {
    size_t Nfp_v, Np, NfpTot, Nfp_hface, Ne2D;
    FELIB_BL_INLINE size_t Node(size_t l, size_t pv, size_t ke_z) const
    {
        const size_t ke2D = l / Nfp_v, ij = l - ke2D * Nfp_v;
        return ij + Nfp_v * pv + Np * (ke2D + Ne2D * ke_z);
    }
    FELIB_BL_INLINE size_t Face(size_t l, size_t f, size_t ke_z) const
    {
        const size_t ke2D = l / Nfp_v, ij = l - ke2D * Nfp_v;
        return Nfp_hface + ij + Nfp_v * f + NfpTot * (ke2D + Ne2D * ke_z);
    }
};

//! The fields of a local mesh for the coefficients.
struct Fields {
    FieldIndex index;
    const Real *DDENS, *DENS_hyd, *Nu, *Kh;
    const Real *Gsqrt, *GsqrtH, *Escale33, *Fscale;
    FELIB_BL_INLINE Real DENS(size_t p) const { return DENS_hyd[p] + DDENS[p]; }
};

//! A variable X = q or rho q, and its tendency.
struct Var {
    const Real* q;
    Real* tend;
    bool times_rho;
    FELIB_BL_INLINE Real X(const Fields& f, size_t p) const { return times_rho ? f.DENS(p) * q[p] : q[p]; }
};

// The order of the variables: MOMX, MOMY (the coefficient Nu), rho PT, rho q of the tracers (the coefficient Kh)
constexpr size_t kNu = 0, kKh = 1;
constexpr size_t kMomentumNum = 2;

// ---------------------------------------------------------------------------
// 2. The arrays of the columns and the matrices of the line element
// ---------------------------------------------------------------------------

//! The matrices of the line element. The faces: 0 bottom, 1 top.
template <size_t Nv>
struct LineMatrices {
    Real Dx1[Nv * Nv];
    Real invMDtW[Nv * Nv];  //!< M^-1 Dx1^T W
    Real invM[Nv * 2];      //!< the columns of M^-1 for the face nodes
    Real invMDt[Nv * 2];    //!< the columns of M^-1 Dx1^T for the face nodes

    //! @param D,Minv (Nv, Nv) of the line element. @param weight the weights of the LGL quadrature.
    LineMatrices(const Real* D, const Real* Minv, const Real* weight)
    {
        std::copy(D, D + Nv * Nv, Dx1);
        for (size_t i = 0; i < Nv; ++i) {
            for (size_t j = 0; j < Nv; ++j) {
                Real sum = 0.0;
                for (size_t m = 0; m < Nv; ++m) sum += Minv[i + Nv * m] * D[j + Nv * m];
                invMDtW[i + Nv * j] = sum * weight[j];
                if (j == 0) invMDt[i] = sum;
                if (j == Nv - 1) invMDt[i + Nv] = sum;
            }
            invM[i] = Minv[i];
            invM[i + Nv] = Minv[i + Nv * (Nv - 1)];
        }
    }
};

//! The arrays of vl columns. The first index is the column (lane).
struct Columns {
    size_t vl, NeZ;
    Real *RDENS, *RGsqrtV, *Escale33;  //!< (vl, Nv, NeZ)
    Real* mu;                          //!< (vl, Nv, NeZ, 2): rho Nu, rho Kh
    Real *Ga, *Gc;                     //!< (vl, Nv, NeZ): see ColumnSolver
    Real* Fscale;                      //!< (vl, 2, NeZ)
    Real* D;                           //!< (vl, Nv, Nv): the diagonal block of the layer in use
    Real* X;                           //!< (vl, Nv, NeZ, the number of the variables): X^n, then X^{n+1}
    int* ipiv;                         //!< (vl, Nv)

    //! The size of the real array for a column.
    static constexpr size_t Size(size_t Nv, size_t NeZ, size_t var_num)
    {
        return NeZ * (Nv * (7 + var_num) + 2) + Nv * Nv;
    }

    //! @param work (vl * Size), @param ipiv_ (vl * Nv)
    Columns(Real* work, int* ipiv_, size_t vl_, size_t Nv, size_t NeZ_) : vl(vl_), NeZ(NeZ_), ipiv(ipiv_)
    {
        const size_t size = vl * Nv * NeZ;
        RDENS = work;
        RGsqrtV = RDENS + size;
        Escale33 = RGsqrtV + size;
        mu = Escale33 + size;
        Ga = mu + 2 * size;
        Gc = Ga + size;
        Fscale = Gc + size;
        D = Fscale + vl * 2 * NeZ;
        X = D + vl * Nv * Nv;
    }

    //! Sets the coefficients at the node (pv, ke_z) of the column l (and those of the faces with pv = 0, 1) from the
    //! column l_field of the fields.
    FELIB_BL_INLINE void SetCoef(const Fields& f, size_t l, size_t l_field, size_t pv, size_t ke_z, size_t Nv) const
    {
        const size_t p = f.index.Node(l_field, pv, ke_z), i = l + vl * (pv + Nv * ke_z);
        const Real DENS = f.DENS(p);
        RDENS[i] = 1.0 / DENS;
        RGsqrtV[i] = f.GsqrtH[l_field] / f.Gsqrt[p];
        Escale33[i] = f.Escale33[p];
        mu[i + vl * Nv * NeZ * kNu] = DENS * f.Nu[p];
        mu[i + vl * Nv * NeZ * kKh] = DENS * f.Kh[p];
        if (pv < 2) Fscale[l + vl * (pv + 2 * ke_z)] = f.Fscale[f.index.Face(l_field, pv, ke_z)];
    }
};

// ---------------------------------------------------------------------------
// 3. The LU factorization of a block
// ---------------------------------------------------------------------------

//! LU factorization of A (VL, N, N) for VL columns with partial pivoting, in the format of hevi::FactBlockLanes
//! (which is only for multiples of 3).
template <size_t VL, size_t N>
void FactLanes(Real* __restrict A, int* __restrict ipiv)
{
    constexpr size_t kCol = VL * N;
    for (size_t k = 0; k < N; ++k) {
        Real* __restrict const ak = A + kCol * k;
        Real amax[VL], irow[VL];  // irow: real, the same width as the lanes
        for (size_t v = 0; v < VL; ++v) {
            amax[v] = std::abs(ak[v + VL * k]);
            irow[v] = k;
        }
        for (size_t i = k + 1; i < N; ++i) {
            const Real ri = i;
            FELIB_OMP_SIMD(omp simd)
            for (size_t v = 0; v < VL; ++v) {
                const Real a = std::abs(ak[v + VL * i]);
                irow[v] = a > amax[v] ? ri : irow[v];
                amax[v] = a > amax[v] ? a : amax[v];
            }
        }
        for (size_t v = 0; v < VL; ++v) {
            const size_t ip = irow[v];
            ipiv[v + VL * k] = ip;
            if (ip == k) continue;
            for (size_t j = 0; j < N; ++j) std::swap(A[v + VL * k + kCol * j], A[v + VL * ip + kCol * j]);
        }
        FELIB_OMP_SIMD(omp simd)
        for (size_t v = 0; v < VL; ++v) ak[v + VL * k] = 1.0 / ak[v + VL * k];
        for (size_t i = k + 1; i < N; ++i) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t v = 0; v < VL; ++v) ak[v + VL * i] *= ak[v + VL * k];
        }
        for (size_t j = k + 1; j < N; ++j) {
            Real* __restrict const aj = A + kCol * j;
            for (size_t i = k + 1; i < N; ++i) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) aj[v + VL * i] -= ak[v + VL * i] * aj[v + VL * k];
            }
        }
    }
}

template <size_t VL, size_t Nv>
inline void Factorize(Real* A, int* ipiv, size_t s)
{
    if constexpr (VL == 1) {
        hevi::FactBlockColumn<Nv>(A, ipiv, s);
    } else {
        FactLanes<VL, Nv>(A, ipiv);
    }
}

template <size_t VL, size_t Nv>
inline void Substitute(const Real* A, const int* ipiv, Real* x, size_t s)
{
    if constexpr (VL == 1) {
        hevi::SubstBlockColumn<Nv>(A, ipiv, x, s);
    } else {
        hevi::SubstBlockLanes<VL, Nv>(A, ipiv, x);
    }
}

// ---------------------------------------------------------------------------
// 4. The solver for the columns
// ---------------------------------------------------------------------------

//! Solves (I + dt A) X^{n+1} = X^n for the VL columns from the column l0 (the host: VL = c.vl and l0 = 0; the device:
//! VL = 1). The equations of the layer k (Fortran BndMatL, BndMatD and BndMatU) are
//!   L X_{k-1} + D X_k + U X_{k+1} = b_k.
//! L and U have rank 2: a term with the gradient and the value (row vector r), and a term with the value at the face
//! node, which comes from the symmetric part of the SIP method,
//!   L X = La (Lr . X) + Lc X(Nv-1),   U X = Ua (Ur . X) + Uc X(0).
//! After the elimination of L (D' = D - L G_{k-1}),
//!   X_k = D'^-1 b' - G_k X_{k+1},   G_k X = Ga (Ur . X) + Gc X(0),   Ga = D'^-1 Ua,   Gc = D'^-1 Uc.
//!
//! The indices: l is the lane, pv the node in the vertical direction, ke_z the layer, f the bottom (0) or top (1)
//! face. At a face, M is the node of the layer itself, and P that of the neighboring layer.
template <size_t VL, size_t Nv>
struct ColumnSolver {
    const Columns c;
    const LineMatrices<Nv> elem;
    const Real dt, penalty;

    //! The position of the columns and the coefficient in use (kNu or kKh).
    struct System {
        size_t l0, coef;
    };

    // --- Elements of the arrays -------------------------------------------------------

    //! The distance between two nodes of a column, known at compile time on the host.
    FELIB_BL_INLINE size_t vl() const { return VL == 1 ? c.vl : VL; }
    FELIB_BL_INLINE size_t At(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return sys.l0 + l + vl() * (pv + Nv * ke_z);
    }
    FELIB_BL_INLINE Real RDENS(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return c.RDENS[At(sys, l, pv, ke_z)];
    }
    FELIB_BL_INLINE Real RGsqrtV(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return c.RGsqrtV[At(sys, l, pv, ke_z)];
    }
    FELIB_BL_INLINE Real Escale33(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return c.Escale33[At(sys, l, pv, ke_z)];
    }
    FELIB_BL_INLINE Real mu(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return c.mu[At(sys, l, pv, ke_z + c.NeZ * sys.coef)];
    }
    FELIB_BL_INLINE Real& Ga(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return c.Ga[At(sys, l, pv, ke_z)];
    }
    FELIB_BL_INLINE Real& Gc(System sys, size_t l, size_t pv, size_t ke_z) const
    {
        return c.Gc[At(sys, l, pv, ke_z)];
    }
    FELIB_BL_INLINE Real& X(System sys, size_t l, size_t pv, size_t ke_z, size_t iv) const
    {
        return c.X[At(sys, l, pv, ke_z + c.NeZ * iv)];
    }
    FELIB_BL_INLINE Real& D(System sys, size_t l, size_t pv, size_t pv2) const { return c.D[At(sys, l, pv, pv2)]; }
    FELIB_BL_INLINE Real Dx1(size_t pv, size_t pv2) const { return elem.Dx1[pv + Nv * pv2]; }

    // --- The matrix ---------------------------------------------------------------------

    //! D = I + the volume term, dt/GsqrtV M^-1 Dz^T W diag(mu/GsqrtV) Dz diag(1/rho).
    inline void SetVolumeTerm(System sys, size_t ke_z) const
    {
        Real coef[VL * Nv];
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                const Real E33 = Escale33(sys, l, pv, ke_z);
                coef[l + VL * pv] = dt * E33 * E33 * mu(sys, l, pv, ke_z) * RGsqrtV(sys, l, pv, ke_z);
            }
        }
        for (size_t pv2 = 0; pv2 < Nv; ++pv2) {
            for (size_t pv1 = 0; pv1 < Nv; ++pv1) {
                Real sum[VL];
                for (size_t l = 0; l < VL; ++l) sum[l] = 0.0;
                for (size_t pv = 0; pv < Nv; ++pv) {
                    const Real fac = elem.invMDtW[pv1 + Nv * pv] * Dx1(pv, pv2);
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t l = 0; l < VL; ++l) sum[l] += fac * coef[l + VL * pv];
                }
                const Real identity = pv1 == pv2 ? 1.0 : 0.0;
                FELIB_OMP_SIMD(omp simd)
                for (size_t l = 0; l < VL; ++l) {
                    D(sys, l, pv1, pv2) =
                        identity + RGsqrtV(sys, l, pv1, ke_z) * sum[l] * RDENS(sys, l, pv2, ke_z);
                }
            }
        }
    }

    //! The coefficients at a face between two layers.
    struct Face {
        size_t f, pvM, pvP, ke_zP;
        Real gradM[VL], gradP[VL];  //!< the factors of Dx1 (X/rho) in the central flux: n mu / GsqrtV dz'/dx / 2
        Real sigma[VL];             //!< the penalty parameter
        Real lift[VL];              //!< dt Fscale
    };
    //! @param f the bottom (0) or top (1) face of the layer ke_z; not at the bottom and the top of the domain.
    inline void CalcFace(Face& face, System sys, size_t f, size_t ke_z) const
    {
        const size_t pvM = f == 0 ? 0 : Nv - 1, pvP = Nv - 1 - pvM;
        const size_t ke_zP = f == 0 ? ke_z - 1 : ke_z + 1;
        const Real nz = f == 0 ? -1.0 : 1.0;
        face.f = f;
        face.pvM = pvM;
        face.pvP = pvP;
        face.ke_zP = ke_zP;
        FELIB_OMP_SIMD(omp simd)
        for (size_t l = 0; l < VL; ++l) {
            const Real muM = mu(sys, l, pvM, ke_z), muP = mu(sys, l, pvP, ke_zP);
            face.gradM[l] = 0.5 * nz * muM * RGsqrtV(sys, l, pvM, ke_z) * Escale33(sys, l, pvM, ke_z);
            face.gradP[l] = 0.5 * nz * muP * RGsqrtV(sys, l, pvP, ke_zP) * Escale33(sys, l, pvP, ke_zP);
            face.sigma[l] = penalty * (muM > muP ? muM : muP);
            face.lift[l] = dt * c.Fscale[sys.l0 + l + vl() * (f + 2 * ke_z)];
        }
    }

    //! Adds the terms of the face with X of the layer itself to D.
    inline void AddFaceTerm(const Face& face, System sys, size_t ke_z) const
    {
        const Real* const invM = elem.invM + Nv * face.f;
        const Real* const invMDt = elem.invMDt + Nv * face.f;
        for (size_t pv2 = 0; pv2 < Nv; ++pv2) {
            const bool is_face_node = pv2 == face.pvM;
            const Real DxM = Dx1(face.pvM, pv2);
            Real flux[VL], sym[VL];  // the numerical flux, and the symmetric part
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                const Real RDENS_ = RDENS(sys, l, pv2, ke_z);
                flux[l] = face.lift[l] *
                          ((is_face_node ? face.sigma[l] * RDENS_ : 0.0) - face.gradM[l] * DxM * RDENS_);
                sym[l] = is_face_node ? -face.lift[l] * face.gradM[l] * RDENS_ : 0.0;
            }
            for (size_t pv1 = 0; pv1 < Nv; ++pv1) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t l = 0; l < VL; ++l) {
                    D(sys, l, pv1, pv2) += RGsqrtV(sys, l, pv1, ke_z) * (invM[pv1] * flux[l] + invMDt[pv1] * sym[l]);
                }
            }
        }
    }

    //! Sets Ua and Uc to Ga and Gc; face is the top face of the layer.
    inline void SetUpperBlock(const Face& face, System sys, size_t ke_z) const
    {
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                const Real fac = face.lift[l] * RGsqrtV(sys, l, pv, ke_z);
                Ga(sys, l, pv, ke_z) = fac * elem.invM[pv + Nv];
                Gc(sys, l, pv, ke_z) =
                    fac * elem.invMDt[pv + Nv] * face.gradM[l] * RDENS(sys, l, face.pvP, face.ke_zP);
            }
        }
    }

    //! The block L = (La, Lc, Lr).
    struct LowerBlock {
        Real a[VL * Nv], c[VL * Nv], r[VL * Nv];
    };
    //! @param face the bottom face of the layer
    inline void CalcLowerBlock(LowerBlock& L, const Face& face, System sys, size_t ke_z) const
    {
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                const Real fac = face.lift[l] * RGsqrtV(sys, l, pv, ke_z);
                L.a[l + VL * pv] = fac * elem.invM[pv];
                L.c[l + VL * pv] = fac * elem.invMDt[pv] * face.gradM[l] * RDENS(sys, l, face.pvP, face.ke_zP);
                L.r[l + VL * pv] = -(face.gradP[l] * Dx1(face.pvP, pv) + (pv == face.pvP ? face.sigma[l] : 0.0)) *
                                   RDENS(sys, l, pv, face.ke_zP);
            }
        }
    }

    // --- The block Thomas algorithm -------------------------------------------------------

    //! D <- D - L G_{k-1}
    inline void EliminateFromMatrix(const LowerBlock& L, const Face& face, System sys, size_t ke_z) const
    {
        const size_t ke_zP = face.ke_zP;
        Real r_Ga[VL], r_Gc[VL];  // Lr . Ga and Lr . Gc of the lower layer
        for (size_t l = 0; l < VL; ++l) r_Ga[l] = r_Gc[l] = 0.0;
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                r_Ga[l] += L.r[l + VL * pv] * Ga(sys, l, pv, ke_zP);
                r_Gc[l] += L.r[l + VL * pv] * Gc(sys, l, pv, ke_zP);
            }
        }
        for (size_t pv2 = 0; pv2 < Nv; ++pv2) {
            // Ur of the lower layer, whose top face is this face with the opposite normal vector
            Real Ur[VL];
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                Ur[l] = (face.gradM[l] * Dx1(0, pv2) - (pv2 == 0 ? face.sigma[l] : 0.0)) * RDENS(sys, l, pv2, ke_z);
            }
            for (size_t pv1 = 0; pv1 < Nv; ++pv1) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t l = 0; l < VL; ++l) {
                    const Real La = L.a[l + VL * pv1], Lc = L.c[l + VL * pv1];
                    D(sys, l, pv1, pv2) -=
                        (La * r_Ga[l] + Lc * Ga(sys, l, Nv - 1, ke_zP)) * Ur[l] +
                        (pv2 == 0 ? La * r_Gc[l] + Lc * Gc(sys, l, Nv - 1, ke_zP) : 0.0);
                }
            }
        }
    }

    //! b <- b - L b_{k-1} for the variable iv
    inline void EliminateFromRhs(const LowerBlock& L, System sys, size_t ke_z, size_t iv) const
    {
        Real r_X[VL];
        for (size_t l = 0; l < VL; ++l) r_X[l] = 0.0;
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) r_X[l] += L.r[l + VL * pv] * X(sys, l, pv, ke_z - 1, iv);
        }
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                X(sys, l, pv, ke_z, iv) -=
                    L.a[l + VL * pv] * r_X[l] + L.c[l + VL * pv] * X(sys, l, Nv - 1, ke_z - 1, iv);
            }
        }
    }

    //! Ur of the layer ke_z, whose top face is the bottom face of the layer ke_z + 1.
    inline void CalcUpperRow(Real* Ur, System sys, size_t ke_z) const
    {
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                const Real muM = mu(sys, l, Nv - 1, ke_z), muP = mu(sys, l, 0, ke_z + 1);
                const Real sigma = penalty * (muM > muP ? muM : muP);
                const Real gradP = 0.5 * muP * RGsqrtV(sys, l, 0, ke_z + 1) * Escale33(sys, l, 0, ke_z + 1);
                Ur[l + VL * pv] = -(gradP * Dx1(0, pv) + (pv == 0 ? sigma : 0.0)) * RDENS(sys, l, pv, ke_z + 1);
            }
        }
    }

    //! X <- X - G X_{k+1} for the variable iv
    inline void BackSubstitute(const Real* Ur, System sys, size_t ke_z, size_t iv) const
    {
        Real r_X[VL];
        for (size_t l = 0; l < VL; ++l) r_X[l] = 0.0;
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) r_X[l] += Ur[l + VL * pv] * X(sys, l, pv, ke_z + 1, iv);
        }
        for (size_t pv = 0; pv < Nv; ++pv) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t l = 0; l < VL; ++l) {
                X(sys, l, pv, ke_z, iv) -=
                    Ga(sys, l, pv, ke_z) * r_X[l] + Gc(sys, l, pv, ke_z) * X(sys, l, 0, ke_z + 1, iv);
            }
        }
    }

    //! Solves the system with the coefficient coef (kNu or kKh) for the variables [iv_begin, iv_end).
    inline void Solve(size_t l0, size_t coef, size_t iv_begin, size_t iv_end) const
    {
        const System sys{l0, coef};
        Real* const D_ = c.D + l0;
        int* const ipiv = c.ipiv + l0;

        for (size_t ke_z = 0; ke_z < c.NeZ; ++ke_z) {
            const bool has_lower = ke_z > 0, has_upper = ke_z + 1 < c.NeZ;
            Face face;
            SetVolumeTerm(sys, ke_z);
            if (has_lower) {
                LowerBlock L;
                CalcFace(face, sys, 0, ke_z);
                AddFaceTerm(face, sys, ke_z);
                CalcLowerBlock(L, face, sys, ke_z);
                EliminateFromMatrix(L, face, sys, ke_z);
                for (size_t iv = iv_begin; iv < iv_end; ++iv) EliminateFromRhs(L, sys, ke_z, iv);
            }
            if (has_upper) {
                CalcFace(face, sys, 1, ke_z);
                AddFaceTerm(face, sys, ke_z);
                SetUpperBlock(face, sys, ke_z);
            }

            Factorize<VL, Nv>(D_, ipiv, vl());
            if (has_upper) {
                Substitute<VL, Nv>(D_, ipiv, &Ga(sys, 0, 0, ke_z), vl());
                Substitute<VL, Nv>(D_, ipiv, &Gc(sys, 0, 0, ke_z), vl());
            }
            for (size_t iv = iv_begin; iv < iv_end; ++iv) {
                Substitute<VL, Nv>(D_, ipiv, &X(sys, 0, 0, ke_z, iv), vl());
            }
        }

        for (size_t ke_z = c.NeZ - 1; ke_z-- > 0;) {
            Real Ur[VL * Nv];
            CalcUpperRow(Ur, sys, ke_z);
            for (size_t iv = iv_begin; iv < iv_end; ++iv) BackSubstitute(Ur, sys, ke_z, iv);
        }
    }
};

// ---------------------------------------------------------------------------
// 5. The loops over the columns
// ---------------------------------------------------------------------------

//! The input of CalcTendencyLocal.
struct LocalProblem {
    Fields fields;
    std::vector<Var> vars;
    size_t column_num, NeZ;
    Real dt, penalty;
    const Real *Dx1, *invM, *weight;  //!< of the line element
    Real* work;                       //!< work arrays on the device; not used on the host
    int* ipiv;
};

#ifdef _OPENACC
template <size_t Nv>
void CalcTendencyLocal(const LocalProblem& pr)
{
    const Fields f = pr.fields;
    const size_t column_num = pr.column_num, NeZ = pr.NeZ, var_num = pr.vars.size();
    const Real rdt = 1.0 / pr.dt;
    const Columns c(pr.work, pr.ipiv, column_num, Nv, NeZ);
    const ColumnSolver<1, Nv> solver{c, {pr.Dx1, pr.invM, pr.weight}, pr.dt, pr.penalty};

    utility::ParallelFor(column_num, Nv, NeZ,
                         [=](size_t l, size_t pv, size_t ke_z) { c.SetCoef(f, l, l, pv, ke_z, Nv); });
    for (size_t iv = 0; iv < var_num; ++iv) {
        const Var var = pr.vars[iv];
        Real* const X = c.X + column_num * Nv * NeZ * iv;
        utility::ParallelFor(column_num, Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) {
            X[l + column_num * (pv + Nv * ke_z)] = var.X(f, f.index.Node(l, pv, ke_z));
        });
    }
    utility::ParallelFor(column_num, [=](size_t l) { solver.Solve(l, kNu, 0, kMomentumNum); });
    utility::ParallelFor(column_num, [=](size_t l) { solver.Solve(l, kKh, kMomentumNum, var_num); });
    for (size_t iv = 0; iv < var_num; ++iv) {
        const Var var = pr.vars[iv];
        const Real* const X = c.X + column_num * Nv * NeZ * iv;
        utility::ParallelFor(column_num, Nv, NeZ, [=](size_t l, size_t pv, size_t ke_z) {
            const size_t p = f.index.Node(l, pv, ke_z);
            var.tend[p] = (X[l + column_num * (pv + Nv * ke_z)] - var.X(f, p)) * rdt;
        });
    }
    utility::Fence();
}
#else
//! A buffer of the calling thread, at least n elements, kept between calls.
template <typename T>
T* ThreadBuffer(size_t n)
{
    static thread_local std::vector<T> buf;
    if (buf.size() < n) buf.resize(n);
    return buf.data();
}

template <size_t Nv>
void CalcTendencyLocal(const LocalProblem& pr)
{
    constexpr size_t VL = AtmPhyBlDgmVDiff::kLanes;
    const Fields f = pr.fields;
    const size_t NeZ = pr.NeZ, var_num = pr.vars.size();
    const Real rdt = 1.0 / pr.dt;
    const LineMatrices<Nv> elem(pr.Dx1, pr.invM, pr.weight);
    const size_t block_num = (pr.column_num + VL - 1) / VL;
    FELIB_OMP(omp parallel for)
    for (size_t ib = 0; ib < block_num; ++ib) {
        const Columns c(ThreadBuffer<Real>(VL * Columns::Size(Nv, NeZ, var_num)), ThreadBuffer<int>(VL * Nv), VL, Nv,
                        NeZ);
        const ColumnSolver<VL, Nv> solver{c, elem, pr.dt, pr.penalty};

        // The columns of the fields. The lanes after the last column repeat it.
        size_t l_field[VL];
        for (size_t l = 0; l < VL; ++l) l_field[l] = std::min(ib * VL + l, pr.column_num - 1);
        const size_t lane_num = std::min(VL, pr.column_num - ib * VL);

        for (size_t ke_z = 0; ke_z < NeZ; ++ke_z) {
            for (size_t pv = 0; pv < Nv; ++pv) {
                for (size_t l = 0; l < VL; ++l) c.SetCoef(f, l, l_field[l], pv, ke_z, Nv);
                for (size_t iv = 0; iv < var_num; ++iv) {
                    Real* const X = c.X + VL * (pv + Nv * (ke_z + NeZ * iv));
                    for (size_t l = 0; l < VL; ++l) X[l] = pr.vars[iv].X(f, f.index.Node(l_field[l], pv, ke_z));
                }
            }
        }
        solver.Solve(0, kNu, 0, kMomentumNum);
        solver.Solve(0, kKh, kMomentumNum, var_num);
        for (size_t iv = 0; iv < var_num; ++iv) {
            const Var& var = pr.vars[iv];
            for (size_t ke_z = 0; ke_z < NeZ; ++ke_z) {
                for (size_t pv = 0; pv < Nv; ++pv) {
                    const Real* const X = c.X + VL * (pv + Nv * (ke_z + NeZ * iv));
                    for (size_t l = 0; l < lane_num; ++l) {
                        const size_t p = f.index.Node(l_field[l], pv, ke_z);
                        var.tend[p] = (X[l] - var.X(f, p)) * rdt;
                    }
                }
            }
        }
    }
}
#endif

constexpr int kNvMax = 16;

//! Calls CalcTendencyLocal<Nv> for Nv = 2, ..., kNvMax.
template <size_t... I>
void DispatchNv(size_t Nv, const LocalProblem& pr, std::index_sequence<I...>)
{
    ((Nv == I + 2 && (CalcTendencyLocal<I + 2>(pr), true)) || ...);
}

}  // namespace

// ---------------------------------------------------------------------------
// 6. AtmPhyBlDgmVDiff
// ---------------------------------------------------------------------------

AtmPhyBlDgmVDiff::AtmPhyBlDgmVDiff(const mesh::MeshBase3D& mesh, const BlVDiffParams& params)
    : mesh_(&mesh), params_(params)
{
    const int Nv = mesh.RefElem3D().Nnode_v();
    if (Nv < 2 || Nv > kNvMax) {
        throw std::invalid_argument("AtmPhyBlDgmVDiff: the polynomial order in the vertical direction must be 1..15");
    }
    const element::LineElement line(Nv - 1, false);
    for (int j = 0; j < Nv; ++j) {
        for (int i = 0; i < Nv; ++i) {
            Dx1_.push_back(line.Dx1()(i, j));
            invM1_.push_back(line.InvM()(i, j));
        }
        weight_.push_back(line.IntWeightLgl()(j));
    }
}

void AtmPhyBlDgmVDiff::CheckArgs(const BlVDiffTendency& tend, const BlVDiffInput& in, const data::MeshField3D& Nu,
                                 const data::MeshField3D& Kh, Real dt) const
{
    const auto require = [](bool ok, const char* msg) {
        if (!ok) throw std::invalid_argument(std::string("AtmPhyBlDgmVDiff::CalcTendency: ") + msg);
    };
    require(dt > 0.0, "dt must be positive");
    require(tend.RHOQ_t.size() == in.QTRC.size(), "the numbers of the tracers and tendencies differ");

    std::vector<const data::MeshField3D*> fields = {&in.DDENS, &in.MOMX, &in.MOMY,     &in.PT,       &in.DENS_hyd,
                                                    &Nu,       &Kh,      &tend.RHOU_t, &tend.RHOV_t, &tend.RHOT_t};
    fields.insert(fields.end(), in.QTRC.begin(), in.QTRC.end());
    fields.insert(fields.end(), tend.RHOQ_t.begin(), tend.RHOQ_t.end());
    for (const data::MeshField3D* f : fields) {
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            require(&f->Local(n).Mesh() == &mesh_->LocalMesh(n), "a field is not on the mesh");
        }
    }
}

void AtmPhyBlDgmVDiff::CalcTendency(const BlVDiffTendency& tend, const BlVDiffInput& in, const data::MeshField3D& Nu,
                                    const data::MeshField3D& Kh, Real dt)
{
    CheckArgs(tend, in, Nu, Kh, dt);

    const auto& elem = mesh_->RefElem3D();
    const size_t Nv = elem.Nnode_v(), Nfp_v = elem.Nfp_v(), Np = elem.Np(), NfpTot = elem.NfpTot();
    const size_t Nfp_hface = elem.Nfp_h() * elem.Nfaces_h();
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto lmesh = mesh_->LocalMesh(n).DeviceData();
        const size_t column_num = Nfp_v * lmesh.Ne2D, NeZ = lmesh.NeZ;
        if (column_num * NeZ == 0) continue;

        const auto val = [n](const auto& f) { return f.Local(n).DeviceVal().data(); };
        LocalProblem pr;
        pr.fields.index = {Nfp_v, Np, NfpTot, Nfp_hface, lmesh.Ne2D};
        pr.fields.DDENS = val(in.DDENS);
        pr.fields.DENS_hyd = val(in.DENS_hyd);
        pr.fields.Nu = val(Nu);
        pr.fields.Kh = val(Kh);
        pr.fields.Gsqrt = lmesh.Gsqrt.data();
        pr.fields.GsqrtH = lmesh.GsqrtH.data();
        pr.fields.Escale33 = &lmesh.Escale(0, 0, 2, 2);
        pr.fields.Fscale = lmesh.Fscale.data();
        pr.vars = {{val(in.MOMX), val(tend.RHOU_t), false},
                   {val(in.MOMY), val(tend.RHOV_t), false},
                   {val(in.PT), val(tend.RHOT_t), true}};
        for (size_t iq = 0; iq < in.QTRC.size(); ++iq) {
            pr.vars.push_back({val(*in.QTRC[iq]), val(*tend.RHOQ_t[iq]), true});
        }
        pr.column_num = column_num;
        pr.NeZ = NeZ;
        pr.dt = dt;
        pr.penalty = params_.C_IP * (Nv * Nv);
        pr.Dx1 = Dx1_.data();
        pr.invM = invM1_.data();
        pr.weight = weight_.data();
        pr.work = nullptr;
        pr.ipiv = nullptr;
        if (utility::kHasDevice) {
            const size_t size = column_num * Columns::Size(Nv, NeZ, pr.vars.size());
            if (work_.size() < size) work_ = utility::DualArray<Real>(size);
            if (ipiv_.size() < column_num * Nv) ipiv_ = utility::DualArray<int>(column_num * Nv);
            pr.work = work_.DeviceData();
            pr.ipiv = ipiv_.DeviceData();
        }
        DispatchNv(Nv, pr, std::make_index_sequence<kNvMax - 1>{});
    }
}

}  // namespace bl_turbulence
}  // namespace FElib
