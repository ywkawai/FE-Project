#include "bl_turbulence/scale_atm_phy_bl_dgm_common.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "element/scale_element_line.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hevi_linalgebra.hpp"
#include "utility/device.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace bl_turbulence {

using std::size_t;

namespace {

namespace hevi = fluid_dyn_solver::hevi;

//! The positions of the node k of the layer kz, and of its bottom (f = 0) and top faces, for the column l.
struct ColumnIndex {
    size_t nh2, np, nfptot, nfp_hface, ne2d;
    inline size_t Node(size_t l, size_t k, size_t kz) const
    {
        const size_t ke2d = l / nh2;
        return (l - ke2d * nh2) + nh2 * k + np * (ke2d + ne2d * kz);
    }
    inline size_t Face(size_t l, size_t f, size_t kz) const
    {
        const size_t ke2d = l / nh2;
        return nfp_hface + (l - ke2d * nh2) + nh2 * f + nfptot * (ke2d + ne2d * kz);
    }
};

//! The fields of a local mesh.
struct Fields {
    ColumnIndex ix;
    const Real *ddens, *dens_hyd, *nu, *kh;
    const Real *gsqrt, *gsqrth, *e33, *fscale;
};

//! A variable X = q or rho q, and its tendency.
struct Var {
    const Real* q;
    Real* tend;
    bool times_rho;
    inline Real Val(const Fields& f, size_t n) const
    {
        return times_rho ? (f.dens_hyd[n] + f.ddens[n]) * q[n] : q[n];
    }
};

//! The matrices of the line element. The faces: 0 bottom, 1 top.
template <size_t Nv>
struct ElemMat {
    Real D[Nv * Nv];       //< d/dx
    Real P[Nv * Nv];       //< M^-1 D^T W
    Real invM[Nv * 2];     //< the columns of M^-1 for the face nodes
    Real invMDt[Nv * 2];   //< M^-1 D^T, the columns for the face nodes
};

//! The arrays of a group of columns, with the column (lane) index first, whose extent is s.
struct Columns {
    size_t s, nez;
    Real *rdens, *rgsqrt, *e33;  //< (s, Nv, NeZ): 1/rho, 1/GsqrtV, Escale(3,3)
    Real* mu;                    //< (s, Nv, NeZ, 2): rho Nu, rho Kh
    Real* fscale;                //< (s, 2, NeZ)
    Real *ga, *gc;               //< (s, Nv, NeZ): see SolveSystem
    Real* A;                     //< (s, Nv, Nv): the diagonal block of the layer in use
    Real* x;                     //< (s, Nv, NeZ, the number of the variables): X^n, then X^{n+1}
    int* ipiv;                   //< (s, Nv)

    static constexpr size_t Size(size_t nv, size_t nez, size_t nvar) { return nez * (nv * (7 + nvar) + 2) + nv * nv; }

    Columns(Real* p, int* ip, size_t s_, size_t nv, size_t nez_) : s(s_), nez(nez_), ipiv(ip)
    {
        const size_t n = s * nv * nez;
        rdens = p;
        rgsqrt = rdens + n;
        e33 = rgsqrt + n;
        mu = e33 + n;
        ga = mu + 2 * n;
        gc = ga + n;
        fscale = gc + n;
        A = fscale + s * 2 * nez;
        x = A + s * nv * nv;
    }

    //! Set the coefficients at a node (and those of the faces with k = 0, 1) from the column col of the fields.
    inline void GatherCoef(const Fields& f, size_t l, size_t col, size_t k, size_t kz, size_t nv) const
    {
        const size_t n = f.ix.Node(col, k, kz), i = l + s * (k + nv * kz);
        const Real dens = f.dens_hyd[n] + f.ddens[n];
        rdens[i] = 1.0 / dens;
        rgsqrt[i] = f.gsqrth[col] / f.gsqrt[n];
        e33[i] = f.e33[n];
        mu[i] = dens * f.nu[n];
        mu[i + s * nv * nez] = dens * f.kh[n];
        if (k < 2) fscale[l + s * (k + 2 * kz)] = f.fscale[f.ix.Face(col, k, kz)];
    }
};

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
            irow[v] = static_cast<Real>(k);
        }
        for (size_t i = k + 1; i < N; ++i) {
            const Real ri = static_cast<Real>(i);
            FELIB_OMP_SIMD(omp simd)
            for (size_t v = 0; v < VL; ++v) {
                const Real a = std::abs(ak[v + VL * i]);
                irow[v] = a > amax[v] ? ri : irow[v];
                amax[v] = a > amax[v] ? a : amax[v];
            }
        }
        for (size_t v = 0; v < VL; ++v) {
            const size_t ip = static_cast<size_t>(irow[v]);
            ipiv[v + VL * k] = static_cast<int>(ip);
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

/*
 * Solve (I + dt A) x = x for the variables iv0..iv1-1 with the coefficient isys (0: Nu, 1: Kh), for the VL columns
 * from the column l0 (the host: VL = c.s and l0 = 0; the device: VL = 1).
 *
 * The equations of the layer k are L y_{k-1} + D y_k + U y_{k+1} = b_k, where
 *   U y = a_u (r_u . y) + c_u y(0),   L y = a_l (r_l . y) + c_l y(Nv-1).
 * After the elimination of L (D' = D - L G_{k-1}), y_k = D'^-1 b' - G_k y_{k+1} with
 *   G_k y = ga (r_u . y) + gc y(0),   ga = D'^-1 a_u,  gc = D'^-1 c_u.
 */
template <size_t VL, size_t Nv>
inline void SolveSystem(const Columns& c, const ElemMat<Nv>& e, Real dt, Real penalty, size_t l0, size_t isys,
                        size_t iv0, size_t iv1)
{
    const size_t s = VL == 1 ? c.s : VL, nez = c.nez;
    const size_t top = s * (Nv - 1), nl = s * Nv;  // the offsets of the top node and of the next layer
    Real* __restrict const A = c.A + l0;
    int* const ipiv = c.ipiv + l0;

    for (size_t kz = 0; kz < nez; ++kz) {
        const Real* const rr = c.rdens + l0 + nl * kz;
        const Real* const rg = c.rgsqrt + l0 + nl * kz;
        const Real* const ez = c.e33 + l0 + nl * kz;
        const Real* const mu = c.mu + l0 + nl * (kz + nez * isys);
        const Real* const fs = c.fscale + l0 + s * 2 * kz;
        Real* const ga = c.ga + l0 + nl * kz;
        Real* const gc = c.gc + l0 + nl * kz;

        // The volume term: 1/GsqrtV M^-1 Dz^T W diag(mu/GsqrtV) Dz diag(1/rho)
        Real w[VL * Nv];
        for (size_t i = 0; i < Nv; ++i) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t v = 0; v < VL; ++v) {
                const size_t n = v + s * i;
                w[v + VL * i] = dt * ez[n] * ez[n] * mu[n] * rg[n];
            }
        }
        for (size_t j = 0; j < Nv; ++j) {
            for (size_t i = 0; i < Nv; ++i) {
                Real t[VL];
                for (size_t v = 0; v < VL; ++v) t[v] = 0.0;
                for (size_t q = 0; q < Nv; ++q) {
                    const Real pd = e.P[i + Nv * q] * e.D[q + Nv * j];
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t v = 0; v < VL; ++v) t[v] += pd * w[v + VL * q];
                }
                const Real diag = i == j ? 1.0 : 0.0;
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) {
                    A[v + s * (i + Nv * j)] = diag + rg[v + s * i] * t[v] * rr[v + s * j];
                }
            }
        }

        // The faces between the elements (f = 0: bottom, 1: top); no terms at the bounds of the domain.
        for (size_t f = 0; f < 2; ++f) {
            if (f == 0 ? kz == 0 : kz + 1 == nez) continue;
            const size_t jM = f == 0 ? 0 : Nv - 1, jP = Nv - 1 - jM;  // the face nodes of the layer and the neighbor
            const size_t nM = s * jM, nP = s * jP;
            const Real sgn = f == 0 ? -1.0 : 1.0;
            const Real* const rrP = f == 0 ? rr - nl : rr + nl;
            const Real* const rgP = f == 0 ? rg - nl : rg + nl;
            const Real* const ezP = f == 0 ? ez - nl : ez + nl;
            const Real* const muP = f == 0 ? mu - nl : mu + nl;

            // gM, gP: the halves of n rho K / GsqrtV dz'/dx for the gradients of both sides
            Real gM[VL], gP[VL], sig[VL], fac[VL];
            FELIB_OMP_SIMD(omp simd)
            for (size_t v = 0; v < VL; ++v) {
                const Real m0 = mu[v + nM], m1 = muP[v + nP];
                gM[v] = 0.5 * sgn * m0 * rg[v + nM] * ez[v + nM];
                gP[v] = 0.5 * sgn * m1 * rgP[v + nP] * ezP[v + nP];
                sig[v] = penalty * (m0 > m1 ? m0 : m1);
                fac[v] = dt * fs[v + s * f];
            }

            // the terms of the layer
            for (size_t j = 0; j < Nv; ++j) {
                Real rM[VL], cM[VL];
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) {
                    const Real r = rr[v + s * j];
                    rM[v] = fac[v] * ((j == jM ? sig[v] * r : 0.0) - gM[v] * e.D[jM + Nv * j] * r);
                    cM[v] = j == jM ? -fac[v] * gM[v] * r : 0.0;
                }
                for (size_t i = 0; i < Nv; ++i) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t v = 0; v < VL; ++v) {
                        A[v + s * (i + Nv * j)] +=
                            rg[v + s * i] * (e.invM[i + Nv * f] * rM[v] + e.invMDt[i + Nv * f] * cM[v]);
                    }
                }
            }

            if (f == 1) {  // ga = a_u, gc = c_u
                for (size_t i = 0; i < Nv; ++i) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t v = 0; v < VL; ++v) {
                        const Real a = fac[v] * rg[v + s * i];
                        ga[v + s * i] = a * e.invM[i + Nv];
                        gc[v + s * i] = a * e.invMDt[i + Nv] * gM[v] * rrP[v + nP];
                    }
                }
                continue;
            }

            // the elimination of L y = a_l (r_l . y) + c_l y(Nv-1)
            Real al[VL * Nv], cl[VL * Nv], rl[VL * Nv];
            for (size_t i = 0; i < Nv; ++i) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) {
                    const Real a = fac[v] * rg[v + s * i];
                    al[v + VL * i] = a * e.invM[i];
                    cl[v + VL * i] = a * e.invMDt[i] * gM[v] * rrP[v + nP];
                    rl[v + VL * i] = -(gP[v] * e.D[jP + Nv * i] + (i == jP ? sig[v] : 0.0)) * rrP[v + s * i];
                }
            }
            const Real *const ga0 = ga - nl, *const gc0 = gc - nl;
            Real ha[VL], hc[VL];
            for (size_t v = 0; v < VL; ++v) ha[v] = hc[v] = 0.0;
            for (size_t q = 0; q < Nv; ++q) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) {
                    ha[v] += rl[v + VL * q] * ga0[v + s * q];
                    hc[v] += rl[v + VL * q] * gc0[v + s * q];
                }
            }
            for (size_t j = 0; j < Nv; ++j) {
                // r_u of the lower layer: its gP and sgn are -gM and -sgn of this face
                Real ru[VL];
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) {
                    ru[v] = (gM[v] * e.D[Nv * j] - (j == 0 ? sig[v] : 0.0)) * rr[v + s * j];
                }
                for (size_t i = 0; i < Nv; ++i) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t v = 0; v < VL; ++v) {
                        const Real a = al[v + VL * i], b = cl[v + VL * i];
                        A[v + s * (i + Nv * j)] -= (a * ha[v] + b * ga0[v + top]) * ru[v] +
                                                   (j == 0 ? a * hc[v] + b * gc0[v + top] : 0.0);
                    }
                }
            }
            for (size_t iv = iv0; iv < iv1; ++iv) {
                Real* const x = c.x + l0 + nl * (kz + nez * iv);
                const Real* const x0 = x - nl;
                Real h[VL];
                for (size_t v = 0; v < VL; ++v) h[v] = 0.0;
                for (size_t q = 0; q < Nv; ++q) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t v = 0; v < VL; ++v) h[v] += rl[v + VL * q] * x0[v + s * q];
                }
                for (size_t i = 0; i < Nv; ++i) {
                    FELIB_OMP_SIMD(omp simd)
                    for (size_t v = 0; v < VL; ++v) {
                        x[v + s * i] -= al[v + VL * i] * h[v] + cl[v + VL * i] * x0[v + top];
                    }
                }
            }
        }

        Factorize<VL, Nv>(A, ipiv, s);
        if (kz + 1 < nez) {
            Substitute<VL, Nv>(A, ipiv, ga, s);
            Substitute<VL, Nv>(A, ipiv, gc, s);
        }
        for (size_t iv = iv0; iv < iv1; ++iv) Substitute<VL, Nv>(A, ipiv, c.x + l0 + nl * (kz + nez * iv), s);
    }

    for (size_t kz = nez - 1; kz-- > 0;) {
        const Real* const rr = c.rdens + l0 + nl * (kz + 1);
        const Real* const rg = c.rgsqrt + l0 + nl * (kz + 1);
        const Real* const ez = c.e33 + l0 + nl * (kz + 1);
        const Real* const mu = c.mu + l0 + nl * (kz + 1 + nez * isys);
        const Real* const ga = c.ga + l0 + nl * kz;
        const Real* const gc = c.gc + l0 + nl * kz;
        Real ru[VL * Nv];
        for (size_t j = 0; j < Nv; ++j) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t v = 0; v < VL; ++v) {
                const Real m0 = mu[v + top - nl], m1 = mu[v], sig = penalty * (m0 > m1 ? m0 : m1);
                ru[v + VL * j] =
                    -(0.5 * m1 * rg[v] * ez[v] * e.D[Nv * j] + (j == 0 ? sig : 0.0)) * rr[v + s * j];
            }
        }
        for (size_t iv = iv0; iv < iv1; ++iv) {
            Real* const x = c.x + l0 + nl * (kz + nez * iv);
            const Real* const x1 = x + nl;
            Real h[VL];
            for (size_t v = 0; v < VL; ++v) h[v] = 0.0;
            for (size_t q = 0; q < Nv; ++q) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) h[v] += ru[v + VL * q] * x1[v + s * q];
            }
            for (size_t i = 0; i < Nv; ++i) {
                FELIB_OMP_SIMD(omp simd)
                for (size_t v = 0; v < VL; ++v) x[v + s * i] -= ga[v + s * i] * h[v] + gc[v + s * i] * x1[v];
            }
        }
    }
}

struct Problem {
    Fields f;
    const std::vector<Var>& vars;  //< MOMX, MOMY, rho PT, rho q
    size_t ncol, nez;
    Real dt, penalty;
    const Real *D, *invM, *weight;
    Real* work;  //< device
    int* ipiv;
};

#ifndef _OPENACC
//! A buffer of the calling thread, at least n elements, kept between calls.
template <typename T>
T* ThreadBuffer(size_t n)
{
    static thread_local std::vector<T> buf;
    if (buf.size() < n) buf.resize(n);
    return buf.data();
}
#endif

template <size_t Nv>
void Run(const Problem& pr)
{
    ElemMat<Nv> e;
    std::copy(pr.D, pr.D + Nv * Nv, e.D);
    for (size_t i = 0; i < Nv; ++i) {
        for (size_t q = 0; q < Nv; ++q) {
            Real t = 0.0;
            for (size_t r = 0; r < Nv; ++r) t += pr.invM[i + Nv * r] * pr.D[q + Nv * r];
            e.P[i + Nv * q] = t * pr.weight[q];
            if (q == 0) e.invMDt[i] = t;
            if (q == Nv - 1) e.invMDt[i + Nv] = t;
        }
        e.invM[i] = pr.invM[i];
        e.invM[i + Nv] = pr.invM[i + Nv * (Nv - 1)];
    }
    const Fields f = pr.f;
    const size_t ncol = pr.ncol, nez = pr.nez, nvar = pr.vars.size();
    const Real dt = pr.dt, rdt = 1.0 / pr.dt, penalty = pr.penalty;
#ifdef _OPENACC
    const Columns c(pr.work, pr.ipiv, ncol, Nv, nez);
    utility::ParallelFor(ncol, Nv, nez, [=](size_t l, size_t k, size_t kz) { c.GatherCoef(f, l, l, k, kz, Nv); });
    for (size_t iv = 0; iv < nvar; ++iv) {
        const Var q = pr.vars[iv];
        utility::ParallelFor(ncol, Nv, nez, [=](size_t l, size_t k, size_t kz) {
            c.x[l + ncol * (k + Nv * (kz + nez * iv))] = q.Val(f, f.ix.Node(l, k, kz));
        });
    }
    utility::ParallelFor(ncol, [=](size_t l) { SolveSystem<1, Nv>(c, e, dt, penalty, l, 0, 0, 2); });
    utility::ParallelFor(ncol, [=](size_t l) { SolveSystem<1, Nv>(c, e, dt, penalty, l, 1, 2, nvar); });
    for (size_t iv = 0; iv < nvar; ++iv) {
        const Var q = pr.vars[iv];
        utility::ParallelFor(ncol, Nv, nez, [=](size_t l, size_t k, size_t kz) {
            const size_t n = f.ix.Node(l, k, kz);
            q.tend[n] = (c.x[l + ncol * (k + Nv * (kz + nez * iv))] - q.Val(f, n)) * rdt;
        });
    }
    utility::Fence();
#else
    constexpr size_t VL = AtmPhyBlDgmVDiff::kLanes;
    const size_t nblk = (ncol + VL - 1) / VL;
    FELIB_OMP(omp parallel for)
    for (size_t ib = 0; ib < nblk; ++ib) {
        const Columns c(ThreadBuffer<Real>(VL * Columns::Size(Nv, nez, nvar)), ThreadBuffer<int>(VL * Nv), VL, Nv, nez);
        // The lanes after the last column repeat it.
        size_t col[VL];
        for (size_t l = 0; l < VL; ++l) col[l] = std::min(ib * VL + l, ncol - 1);
        const size_t nl = std::min(VL, ncol - ib * VL);
        for (size_t kz = 0; kz < nez; ++kz) {
            for (size_t k = 0; k < Nv; ++k) {
                for (size_t l = 0; l < VL; ++l) c.GatherCoef(f, l, col[l], k, kz, Nv);
                for (size_t iv = 0; iv < nvar; ++iv) {
                    Real* const x = c.x + VL * (k + Nv * (kz + nez * iv));
                    for (size_t l = 0; l < VL; ++l) x[l] = pr.vars[iv].Val(f, f.ix.Node(col[l], k, kz));
                }
            }
        }
        SolveSystem<VL, Nv>(c, e, dt, penalty, 0, 0, 0, 2);
        SolveSystem<VL, Nv>(c, e, dt, penalty, 0, 1, 2, nvar);
        for (size_t iv = 0; iv < nvar; ++iv) {
            const Var& q = pr.vars[iv];
            for (size_t kz = 0; kz < nez; ++kz) {
                for (size_t k = 0; k < Nv; ++k) {
                    const Real* const x = c.x + VL * (k + Nv * (kz + nez * iv));
                    for (size_t l = 0; l < nl; ++l) {
                        const size_t n = f.ix.Node(col[l], k, kz);
                        q.tend[n] = (x[l] - q.Val(f, n)) * rdt;
                    }
                }
            }
        }
    }
#endif
}

constexpr size_t kNvMax = 16;

template <size_t... P>
void DispatchNv(size_t nv, const Problem& pr, std::index_sequence<P...>)
{
    ((nv == P + 2 && (Run<P + 2>(pr), true)) || ...);
}

}  // namespace

AtmPhyBlDgmVDiff::AtmPhyBlDgmVDiff(const mesh::MeshBase3D& mesh, const BlVDiffParams& params)
    : mesh_(&mesh), params_(params)
{
    const int porder_v = mesh.RefElem3D().Nnode_v() - 1;
    if (porder_v < 1 || porder_v + 1 > static_cast<int>(kNvMax)) {
        throw std::invalid_argument("AtmPhyBlDgmVDiff: the polynomial order in the vertical direction must be 1..15");
    }
    const element::LineElement line(porder_v, false);
    const size_t nv = static_cast<size_t>(porder_v) + 1;
    D1_.resize(nv * nv);
    invM1_.resize(nv * nv);
    weight_.resize(nv);
    for (size_t j = 0; j < nv; ++j) {
        for (size_t i = 0; i < nv; ++i) {
            D1_[i + nv * j] = line.Dx1()(i, j);
            invM1_[i + nv * j] = line.InvM()(i, j);
        }
        weight_[j] = line.IntWeightLgl()(j);
    }
}

void AtmPhyBlDgmVDiff::CalcTendency(const BlVDiffTendency& tend, const BlVDiffInput& in, const data::MeshField3D& Nu,
                                    const data::MeshField3D& Kh, Real dt)
{
    if (!(dt > 0.0)) throw std::invalid_argument("AtmPhyBlDgmVDiff::CalcTendency: dt must be positive");
    if (tend.RHOQ_t.size() != in.QTRC.size()) {
        throw std::invalid_argument("AtmPhyBlDgmVDiff::CalcTendency: the numbers of the tracers and tendencies differ");
    }
    std::vector<const data::MeshField3D*> all = {&in.DDENS, &in.MOMX,     &in.MOMY,     &in.PT, &in.DENS_hyd, &Nu,
                                                 &Kh,       &tend.RHOU_t, &tend.RHOV_t, &tend.RHOT_t};
    all.insert(all.end(), in.QTRC.begin(), in.QTRC.end());
    all.insert(all.end(), tend.RHOQ_t.begin(), tend.RHOQ_t.end());

    const auto& elem = mesh_->RefElem3D();
    const size_t nh2 = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v());
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lc = mesh_->LocalMesh(n);
        for (const auto* x : all) {
            if (&x->Local(n).Mesh() != &lc) {
                throw std::invalid_argument("AtmPhyBlDgmVDiff::CalcTendency: a field is not on the mesh");
            }
        }
        const auto m = lc.DeviceData();
        const size_t ncol = nh2 * m.Ne2D, nez = m.NeZ;
        if (ncol * nez == 0) continue;

        const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val.data(); };
        std::vector<Var> vars = {{val(in.MOMX), val(tend.RHOU_t), false},
                                 {val(in.MOMY), val(tend.RHOV_t), false},
                                 {val(in.PT), val(tend.RHOT_t), true}};
        for (size_t iq = 0; iq < in.QTRC.size(); ++iq) {
            vars.push_back({val(*in.QTRC[iq]), val(*tend.RHOQ_t[iq]), true});
        }
        Problem pr{{{nh2, nh2 * nv, static_cast<size_t>(elem.NfpTot()),
                     static_cast<size_t>(elem.Nfp_h() * elem.Nfaces_h()), m.Ne2D},
                    val(in.DDENS), val(in.DENS_hyd), val(Nu), val(Kh), m.Gsqrt.data(), m.GsqrtH.data(),
                    &m.Escale(0, 0, 2, 2), m.Fscale.data()},
                   vars, ncol, nez, dt, params_.C_IP * static_cast<Real>(nv * nv), D1_.data(), invM1_.data(),
                   weight_.data(), nullptr, nullptr};
        if (utility::kHasDevice) {
            const size_t size = ncol * Columns::Size(nv, nez, vars.size());
            if (work_.size() < size) work_ = utility::DualArray<Real>(size);
            if (ipiv_.size() < ncol * nv) ipiv_ = utility::DualArray<int>(ncol * nv);
            pr.work = work_.DeviceData();
            pr.ipiv = ipiv_.DeviceData();
        }
        DispatchNv(nv, pr, std::make_index_sequence<kNvMax - 1>{});
    }
}

}  // namespace bl_turbulence
}  // namespace FElib
