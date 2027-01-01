/*
 * @par Description
 * The parts of the kernels shared by the sub-grid scale turbulence schemes on the regional and the global domains
 * (internal: included only by the sources of the schemes). There is no corresponding Fortran module; the formulas
 * are those of atm_phy_tb_dgm_{dns,smg,globalsmg}_cal_grad and of the tendencies.
 *
 *  - The arrays read and written by the kernels: AtmosViews, AuxViews and DiagViews.
 *  - The quantities at a node, with the names of the Fortran local variables: Vec3, SymTensor.
 *  - CalStressFlux: the stress tensor and the heat flux on the regional domain, for DNS and SMAGORINSKY.
 *  - The face terms (del_flux) of the divergence of the fluxes: TendFluxViews and CalcDelFlux.
 *
 * The functions called at each node receive these structures by value.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "turbulence/scale_atm_phy_tb_dgm_common.hpp"

namespace FElib {
namespace turbulence {
namespace kernel {

// ---------------------------------------------------------------------------
// Arrays of a local mesh, (Np, NeA) each, read and written with the index i = p + Np * ke, VMapM or VMapP
// ---------------------------------------------------------------------------

inline Real* Val(MeshField3D& f, int n) { return f.Local(n).DeviceVal().data(); }
inline const Real* Val(const MeshField3D& f, int n) { return f.Local(n).DeviceVal().data(); }

//! The density.
struct Density {
    const Real *DDENS, *DENS_hyd;
    Real operator()(std::size_t i) const { return DENS_hyd[i] + DDENS[i]; }
};
inline Density GetDensity(const TbInput& in, int n) { return {Val(in.prg.DDENS, n), Val(in.DENS_hyd, n)}; }

//! The variables of the atmosphere.
struct AtmosViews {
    Density DENS;
    const Real *MOMX, *MOMY, *MOMZ, *PT;
};
inline AtmosViews GetAtmosViews(const TbInput& in, int n)
{
    return {GetDensity(in, n), Val(in.prg.MOMX, n), Val(in.prg.MOMY, n), Val(in.prg.MOMZ, n), Val(in.PT, n)};
}

//! A vector at a node, or the three components of a gradient.
struct Vec3 {
    Real x1, x2, x3;
};

//! The three arrays of a vector.
struct Vec3Views {
    Real *x1, *x2, *x3;
    Vec3 Get(std::size_t i) const { return {x1[i], x2[i], x3[i]}; }
    void Set(std::size_t i, Vec3 v) const
    {
        x1[i] = v.x1;
        x2[i] = v.x2;
        x3[i] = v.x3;
    }
    //! The component normal to a face.
    Real Normal(std::size_t i, Vec3 nvec) const { return x1[i] * nvec.x1 + x2[i] * nvec.x2 + x3[i] * nvec.x3; }
};
inline Vec3Views GetVec3Views(const Vec3Fields& f, int n) { return {Val(*f[0], n), Val(*f[1], n), Val(*f[2], n)}; }

//! A symmetric tensor at a node: the strain rate tensor or the stress tensor.
struct SymTensor {
    Real x11, x12, x22, x23, x31, x33;
};

//! The auxiliary and diagnostic variables. AtmPhyTbDgmCommon::CalGrad puts the gradients there, and CalStressFlux
//! replaces them with the variables of their names.
struct TbViews {
    Vec3Views T1, T2, T3;  //!< (T11, T12, T13), (T21, T22, T23), (T31, T32, T33)
    Vec3Views DF;
    Real *TKE, *Nu, *Kh;

    Vec3 GetGradDens(std::size_t i) const { return {TKE[i], Nu[i], Kh[i]}; }
    void SetStress(std::size_t i, SymTensor T) const
    {
        T1.Set(i, {T.x11, T.x12, T.x31});
        T2.Set(i, {T.x12, T.x22, T.x23});
        T3.Set(i, {T.x31, T.x23, T.x33});
    }
    void SetCoef(std::size_t i, EddyCoef coef) const
    {
        TKE[i] = coef.TKE;
        Nu[i] = coef.Nu;
        Kh[i] = coef.Kh;
    }
};
inline TbViews GetTbViews(const TbVars& tb, int n)
{
    const auto& a = tb.aux;
    return {GetVec3Views({a[kT11], a[kT12], a[kT13]}, n),
            GetVec3Views({a[kT21], a[kT22], a[kT23]}, n),
            GetVec3Views({a[kT31], a[kT32], a[kT33]}, n),
            GetVec3Views({a[kDF1], a[kDF2], a[kDF3]}, n),
            Val(*tb.diag[kTKE], n),
            Val(*tb.diag[kNu], n),
            Val(*tb.diag[kKh], n)};
}

// ---------------------------------------------------------------------------
// The stress tensor and the heat flux
// ---------------------------------------------------------------------------

//! grad q = (grad(rho q) - q grad(rho)) / rho
inline Vec3 CalcGradQ(Vec3 DrhoqDxi, Real Q, Vec3 DdensDxi, Real RDENS)
{
    return {(DrhoqDxi.x1 - Q * DdensDxi.x1) * RDENS, (DrhoqDxi.x2 - Q * DdensDxi.x2) * RDENS,
            (DrhoqDxi.x3 - Q * DdensDxi.x3) * RDENS};
}

//! The strain rate tensor S_ij = (du_i/dx_j + du_j/dx_i) / 2 from the gradients of u, v and w.
inline SymTensor CalcStrain(Vec3 DuDxi, Vec3 DvDxi, Vec3 DwDxi)
{
    SymTensor S;
    S.x11 = DuDxi.x1;
    S.x12 = 0.5 * (DvDxi.x1 + DuDxi.x2);
    S.x22 = DvDxi.x2;
    S.x23 = 0.5 * (DwDxi.x2 + DvDxi.x3);
    S.x31 = 0.5 * (DwDxi.x1 + DuDxi.x3);
    S.x33 = DwDxi.x3;
    return S;
}

//! The stress tensor T_ij = rho (2 Nu (S_ij - S_kk delta_ij / 3) - 2/3 TKE delta_ij).
inline SymTensor CalcStress(SymTensor S, EddyCoef c, Real DENS)
{
    const Real SkkOvThree = (S.x11 + S.x22 + S.x33) * (1.0 / 3.0);
    const Real coef = 2.0 * c.Nu;
    SymTensor T;
    T.x11 = DENS * (coef * (S.x11 - SkkOvThree) - c.TKEMulTwoOvThree);
    T.x12 = DENS * coef * S.x12;
    T.x22 = DENS * (coef * (S.x22 - SkkOvThree) - c.TKEMulTwoOvThree);
    T.x23 = DENS * coef * S.x23;
    T.x31 = DENS * coef * S.x31;
    T.x33 = DENS * (coef * (S.x33 - SkkOvThree) - c.TKEMulTwoOvThree);
    return T;
}

//! From the gradients of AtmPhyTbDgmCommon::CalGrad, the variables of tb in local mesh n on the regional domain.
//! @param calc_coef calc_coef(i, S2, DptDz) gives EddyCoef at node i, where S2 = 2 Sij Sij; called in the kernel.
template <typename CoefFn>
void CalStressFlux(int n, TbVars& tb, const TbInput& in, CoefFn calc_coef)
{
    const mesh::LocalMesh3D& lmesh = in.PT.Local(n).Mesh();
    const AtmosViews atm = GetAtmosViews(in, n);
    const TbViews v = GetTbViews(tb, n);

    utility::ParallelFor(std::size_t(lmesh.RefElem3D().Np()) * lmesh.Ne(), [=](std::size_t i) {
        const Real DENS = atm.DENS(i), RDENS = 1.0 / DENS;
        const Vec3 DdensDxi = v.GetGradDens(i);
        const Vec3 DuDxi = CalcGradQ(v.T1.Get(i), atm.MOMX[i] * RDENS, DdensDxi, RDENS);
        const Vec3 DvDxi = CalcGradQ(v.T2.Get(i), atm.MOMY[i] * RDENS, DdensDxi, RDENS);
        const Vec3 DwDxi = CalcGradQ(v.T3.Get(i), atm.MOMZ[i] * RDENS, DdensDxi, RDENS);
        const Vec3 DptDxi = CalcGradQ(v.DF.Get(i), atm.PT[i], DdensDxi, RDENS);

        const SymTensor S = CalcStrain(DuDxi, DvDxi, DwDxi);
        const Real S2 = 2.0 * (S.x11 * S.x11 + S.x22 * S.x22 + S.x33 * S.x33) +
                        4.0 * (S.x31 * S.x31 + S.x12 * S.x12 + S.x23 * S.x23);
        const EddyCoef coef = calc_coef(i, S2, DptDxi.x3);

        v.SetCoef(i, coef);
        v.SetStress(i, CalcStress(S, coef, DENS));
        v.DF.Set(i, {coef.Kh * DptDxi.x1, coef.Kh * DptDxi.x2, coef.Kh * DptDxi.x3});
    });
    utility::Fence();
}

// ---------------------------------------------------------------------------
// The divergence of the fluxes
// ---------------------------------------------------------------------------

//! The fluxes whose divergences are the tendencies: flux[v][d] is the component d of that of variable v (TbTend).
//! That of RHOT is divided by the density.
struct TendFluxViews {
    const Real* flux[kTbTendNum1][3];

    //! The component normal to the face (a member function, because nvc++ compiles lambdas with reference captures
    //! in the kernels incorrectly).
    Real Normal(std::size_t v, std::size_t i, Vec3 nvec) const
    {
        return flux[v][0][i] * nvec.x1 + flux[v][1][i] * nvec.x2 + flux[v][2][i] * nvec.x3;
    }
};
inline TendFluxViews GetTendFluxViews(const TbVars& tb, int n)
{
    const TbViews v = GetTbViews(tb, n);
    return {{{v.T1.x1, v.T1.x2, v.T1.x3},
             {v.T2.x1, v.T2.x2, v.T2.x3},
             {v.T3.x1, v.T3.x2, v.T3.x3},
             {v.DF.x1, v.DF.x2, v.DF.x3}}};
}

//! The jump (central flux) - (inner flux) of the normal flux: (fluxP - fluxM) / 2, or -fluxM at the walls, where the
//! central flux is zero. It is written with weights, because this is faster than a branch.
//! @param is_bound 1 at the walls, 0 elsewhere
inline Real CalcDelFlux(Real fluxM, Real fluxP, Real is_bound)
{
    const Real weightP = 0.5 * (1.0 - is_bound);
    return weightP * fluxP - (1.0 - weightP) * fluxM;
}

}  // namespace kernel
}  // namespace turbulence
}  // namespace FElib
