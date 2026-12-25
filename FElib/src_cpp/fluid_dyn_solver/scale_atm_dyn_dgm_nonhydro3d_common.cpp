#include "scale_atm_dyn_dgm_nonhydro3d_common.hpp"

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

namespace {

using data::LocalMeshFieldType;
using data::VariableInfo;

//! The fields are kNodesVal fields on the local mesh of the first one.
void CheckFields(const char* who, std::initializer_list<const LocalMeshField3D*> fields)
{
    const mesh::LocalMesh3D* m = &(*fields.begin())->Mesh();
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != m) throw std::invalid_argument(std::string(who) + ": the fields are on different local meshes");
        if (f->DataType() != LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(std::string(who) + ": the fields must be of type kNodesVal");
        }
    }
}

Real* Ptr(LocalMeshField3D& f) { return f.DeviceData().val.data(); }
const Real* Ptr(const LocalMeshField3D& f) { return f.DeviceData().val.data(); }

std::size_t Np(const LocalMeshField3D& f) { return static_cast<std::size_t>(f.Mesh().RefElem3D().Np()); }
std::size_t Ne(const LocalMeshField3D& f) { return static_cast<std::size_t>(f.Mesh().Ne()); }

}  // namespace

const std::array<VariableInfo, kPrgVarNum>& PrgVarInfo()
{
    static const std::array<VariableInfo, kPrgVarNum> info{{
        {kPrgVarDDENS, "DDENS", "deviation of density", "kg/m3", 3, "XYZ", "air_density"},
        {kPrgVarTHERM, "THERM", "THERM", "-", 3, "XYZ", ""},
        {kPrgVarMOMZ, "MOMZ", "momentum z", "kg/m2/s", 3, "XYZ", "northward_mass_flux_of_air"},
        {kPrgVarMOMX, "MOMX", "momentum x", "kg/m2/s", 3, "XYZ", "upward_mass_flux_of_air"},
        {kPrgVarMOMY, "MOMY", "momentum y", "kg/m2/s", 3, "XYZ", "eastward_mass_flux_of_air"},
    }};
    return info;
}

const std::array<VariableInfo, kAuxVarNum>& AuxVarInfo()
{
    static const std::array<VariableInfo, kAuxVarNum> info{{
        {kAuxVarPRESHYDRO, "PRES_hyd", "hydrostatic part of pressure", "Pa", 3, "XYZ", ""},
        {kAuxVarDENSHYDRO, "DENS_hyd", "hydrostatic part of density", "kg/m3", 3, "XYZ", ""},
        {kAuxVarTHERMHYDRO, "THERM_hyd", "hydrostatic part of THERM", "kg/m3", 3, "XYZ", ""},
        {kAuxVarPRES, "PRES", "pressure", "Pa", 3, "XYZ", "air_pressure"},
        {kAuxVarPT, "PT", "potential temperature", "K", 3, "XYZ", "potential_temperature"},
        {kAuxVarRtot, "RTOT", "Total gas constant", "J/kg/K", 3, "XYZ", ""},
        {kAuxVarCVtot, "CVTOT", "Total heat capacity", "J/kg/K", 3, "XYZ", ""},
        {kAuxVarCPtot, "CPTOT", "Total heat capacity", "J/kg/K", 3, "XYZ", ""},
        {kAuxVarQdry, "QDRY", "dry air", "kg/kg", 3, "XYZ", ""},
        {kAuxVarPRESHYDRO_REF, "PRES_hyd_REF", "hydrostatic reference pressure", "Pa", 3, "XYZ", ""},
    }};
    return info;
}

const std::array<VariableInfo, kPhyTendNum>& PhyTendInfo()
{
    static const std::array<VariableInfo, kPhyTendNum> info{{
        {kPhyTendDENS, "DENS_tp", "DENS_tp", "kg/m3/s", 3, "XYZ", "tendency of physical process for DENS"},
        {kPhyTendMOMX, "MOMX_tp", "MOMX_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMX"},
        {kPhyTendMOMY, "MOMY_tp", "MOMY_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMY"},
        {kPhyTendMOMZ, "MOMZ_tp", "MOMZ_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMZ"},
        {kPhyTendRHOT, "RHOT_tp", "RHOT_tp", "kg/m3.K/s", 3, "XYZ", "tendency of physical process for RHOT"},
        {kPhyTendRHOH, "RHOH_p", "RHOH_p", "kg/m3.J/s", 3, "XYZ", "heating of physical process for THERM"},
    }};
    return info;
}

void DRHOT2PRES(LocalMeshField3D& PRES, LocalMeshField3D& DPRES, const LocalMeshField3D& DRHOT,
                const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd, const LocalMeshField3D& Rtot,
                const LocalMeshField3D& CVtot, const LocalMeshField3D& CPtot)
{
    CheckFields("nonhydro3d::DRHOT2PRES", {&PRES, &DPRES, &DRHOT, &PRES_hyd, &THERM_hyd, &Rtot, &CVtot, &CPtot});
    const std::size_t np = Np(PRES);
    const Real P00 = common::Const().PRE00, rP0 = 1.0 / P00;
    Real* const pres = Ptr(PRES);
    Real* const dpres = Ptr(DPRES);
    const Real *const drhot = Ptr(DRHOT), *const phyd = Ptr(PRES_hyd), *const thyd = Ptr(THERM_hyd);
    const Real *const rtot = Ptr(Rtot), *const cv = Ptr(CVtot), *const cp = Ptr(CPtot);
    utility::ParallelFor(np, Ne(PRES), [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const Real rhot = thyd[i] + drhot[i];
        pres[i] = P00 * std::pow(rtot[i] * rP0 * rhot, cp[i] / cv[i]);
        dpres[i] = pres[i] - phyd[i];
    });
    utility::Fence();
}

namespace {

//! Kinetic energy and DENS * GRAV * zlev at node (p, ke) (Fortran EnTot2PRES, DRHOT2EnTot).
struct EnergyTerms {
    mesh::LocalMesh3DData<utility::DeviceSpace> m;
    utility::View<const int, 1, utility::DeviceSpace> h2d;
    Real grav;

    // Returns the kinetic energy; dens_gz = GRAV * DENS * zlev.
    Real operator()(std::size_t p, std::size_t ke, Real dens, Real momx, Real momy, Real momz, Real& dens_gz) const
    {
        const std::size_t ke2 = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const std::size_t ph = static_cast<std::size_t>(h2d(p));
        const Real g11 = m.G_ij(ph, ke2, 0, 0), g21 = m.G_ij(ph, ke2, 1, 0), g22 = m.G_ij(ph, ke2, 1, 1);
        // As in Fortran: mom_u1 = G11 MOMX + G21 MOMY, mom_u2 = G21 MOMX + G22 MOMY.
        const Real mom_u1 = g11 * momx + g21 * momy;
        const Real mom_u2 = g21 * momx + g22 * momy;
        dens_gz = grav * dens * m.zlev(p, ke);
        return 0.5 * (momx * mom_u1 + momy * mom_u2 + momz * momz) / dens;
    }
};

EnergyTerms MakeEnergyTerms(const LocalMeshField3D& f)
{
    return EnergyTerms{f.Mesh().DeviceData(), f.Mesh().RefElem3D().DeviceData().IndexH2Dto3D, common::Const().GRAV};
}

}  // namespace

void EnTot2PRES(LocalMeshField3D& PRES, LocalMeshField3D& DPRES, const LocalMeshField3D& DDENS,
                const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                const LocalMeshField3D& EnTot, const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& DENS_hyd,
                const LocalMeshField3D& Rtot, const LocalMeshField3D& CVtot)
{
    CheckFields("nonhydro3d::EnTot2PRES",
                {&PRES, &DPRES, &DDENS, &MOMX, &MOMY, &MOMZ, &EnTot, &PRES_hyd, &DENS_hyd, &Rtot, &CVtot});
    const std::size_t np = Np(PRES);
    const EnergyTerms en = MakeEnergyTerms(PRES);
    Real* const pres = Ptr(PRES);
    Real* const dpres = Ptr(DPRES);
    const Real *const ddens = Ptr(DDENS), *const momx = Ptr(MOMX), *const momy = Ptr(MOMY), *const momz = Ptr(MOMZ);
    const Real *const entot = Ptr(EnTot), *const phyd = Ptr(PRES_hyd), *const dhyd = Ptr(DENS_hyd);
    const Real *const rtot = Ptr(Rtot), *const cv = Ptr(CVtot);
    utility::ParallelFor(np, Ne(PRES), [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const Real dens = dhyd[i] + ddens[i];
        Real dens_gz = 0.0;
        const Real ke_ = en(p, ke, dens, momx[i], momy[i], momz[i], dens_gz);
        pres[i] = (entot[i] - dens_gz - ke_) * rtot[i] / cv[i];
        dpres[i] = pres[i] - phyd[i];
    });
    utility::Fence();
}

void DRHOT2EnTot(LocalMeshField3D& EnTot, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                 const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                 const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& THERM_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CVtot,
                 const LocalMeshField3D& CPtot)
{
    CheckFields("nonhydro3d::DRHOT2EnTot", {&EnTot, &DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DENS_hyd, &PRES_hyd,
                                            &THERM_hyd, &Rtot, &CVtot, &CPtot});
    (void)PRES_hyd;  // only for DPRES in Fortran, which is not used here
    const std::size_t np = Np(EnTot);
    const EnergyTerms en = MakeEnergyTerms(EnTot);
    const Real P00 = common::Const().PRE00, rP0 = 1.0 / P00;
    Real* const entot = Ptr(EnTot);
    const Real *const ddens = Ptr(DDENS), *const momx = Ptr(MOMX), *const momy = Ptr(MOMY), *const momz = Ptr(MOMZ);
    const Real *const drhot = Ptr(DRHOT), *const dhyd = Ptr(DENS_hyd), *const thyd = Ptr(THERM_hyd);
    const Real *const rtot = Ptr(Rtot), *const cv = Ptr(CVtot), *const cp = Ptr(CPtot);
    utility::ParallelFor(np, Ne(EnTot), [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const Real pres = P00 * std::pow(rtot[i] * rP0 * (thyd[i] + drhot[i]), cp[i] / cv[i]);
        const Real dens = dhyd[i] + ddens[i];
        Real dens_gz = 0.0;
        const Real ke_ = en(p, ke, dens, momx[i], momy[i], momz[i], dens_gz);
        entot[i] = pres * cv[i] / rtot[i] + ke_ + dens_gz;
    });
    utility::Fence();
}

void CalcRHOTHyd(LocalMeshField3D& RHOT_hyd, const LocalMeshField3D& PRES_hyd)
{
    CheckFields("nonhydro3d::CalcRHOTHyd", {&RHOT_hyd, &PRES_hyd});
    const std::size_t np = Np(RHOT_hyd);
    const auto c = common::Const();
    const Real P00 = c.PRE00, Rdry = c.Rdry, kappa = c.CVdry / c.CPdry;
    Real* const rhot = Ptr(RHOT_hyd);
    const Real* const phyd = Ptr(PRES_hyd);
    utility::ParallelFor(np, Ne(RHOT_hyd), [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        rhot[i] = P00 / Rdry * std::pow(phyd[i] / P00, kappa);
    });
    utility::Fence();
}

namespace {

//! X_dt += X_tp for X = DENS, MOMX, MOMY, MOMZ; therm_dt += f(i) with f from the EXNER function.
template <class F>
void AddPhyTend(const char* who, LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                LocalMeshField3D& MOMZ_dt, LocalMeshField3D& THERM_dt, const LocalMeshField3D& DENS_tp,
                const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp, const LocalMeshField3D& MOMZ_tp,
                const LocalMeshField3D& RHOT_tp, const LocalMeshField3D& RHOH_p, const LocalMeshField3D& DPRES,
                const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot, F f)
{
    CheckFields(who, {&DENS_dt, &MOMX_dt, &MOMY_dt, &MOMZ_dt, &THERM_dt, &DENS_tp, &MOMX_tp, &MOMY_tp, &MOMZ_tp,
                      &RHOT_tp, &RHOH_p, &DPRES, &PRES_hyd, &Rtot, &CPtot});
    const std::size_t np = Np(DENS_dt);
    const Real rP0 = 1.0 / common::Const().PRE00;
    Real *const dens_dt = Ptr(DENS_dt), *const momx_dt = Ptr(MOMX_dt), *const momy_dt = Ptr(MOMY_dt);
    Real *const momz_dt = Ptr(MOMZ_dt), *const therm_dt = Ptr(THERM_dt);
    const Real *const dens_tp = Ptr(DENS_tp), *const momx_tp = Ptr(MOMX_tp), *const momy_tp = Ptr(MOMY_tp);
    const Real *const momz_tp = Ptr(MOMZ_tp), *const rhot_tp = Ptr(RHOT_tp), *const rhoh_p = Ptr(RHOH_p);
    const Real *const dpres = Ptr(DPRES), *const phyd = Ptr(PRES_hyd), *const rtot = Ptr(Rtot), *const cp = Ptr(CPtot);
    utility::ParallelFor(np, Ne(DENS_dt), [=](std::size_t p, std::size_t ke) {
        const std::size_t i = p + np * ke;
        const Real exner = std::pow((phyd[i] + dpres[i]) * rP0, rtot[i] / cp[i]);
        dens_dt[i] += dens_tp[i];
        momx_dt[i] += momx_tp[i];
        momy_dt[i] += momy_tp[i];
        momz_dt[i] += momz_tp[i];
        therm_dt[i] += f(rhot_tp[i], rhoh_p[i], cp[i], exner);
    });
    utility::Fence();
}

struct RHOTTend {
    Real operator()(Real rhot_tp, Real rhoh_p, Real cp, Real exner) const { return rhot_tp + rhoh_p / (cp * exner); }
};
struct EnTotTend {
    Real operator()(Real rhot_tp, Real rhoh_p, Real cp, Real exner) const { return rhoh_p + (cp * exner) * rhot_tp; }
};

}  // namespace

void AddPhyTendRHOT(LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                    LocalMeshField3D& MOMZ_dt, LocalMeshField3D& RHOT_dt, const LocalMeshField3D& DENS_tp,
                    const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                    const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                    const LocalMeshField3D& RHOH_p, const LocalMeshField3D& DPRES, const LocalMeshField3D& PRES_hyd,
                    const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot)
{
    AddPhyTend("nonhydro3d::AddPhyTendRHOT", DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, DENS_tp, MOMX_tp, MOMY_tp,
               MOMZ_tp, RHOT_tp, RHOH_p, DPRES, PRES_hyd, Rtot, CPtot, RHOTTend{});
}

void AddPhyTendEnTot(LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                     LocalMeshField3D& MOMZ_dt, LocalMeshField3D& EnTot_dt, const LocalMeshField3D& DENS_tp,
                     const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                     const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                     const LocalMeshField3D& RHOH_p, const LocalMeshField3D& DPRES, const LocalMeshField3D& PRES_hyd,
                     const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot)
{
    AddPhyTend("nonhydro3d::AddPhyTendEnTot", DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, EnTot_dt, DENS_tp, MOMX_tp,
               MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, DPRES, PRES_hyd, Rtot, CPtot, EnTotTend{});
}

void CalcPhydHGrad(LocalMeshField3D& DPhydDx, LocalMeshField3D& DPhydDy, const LocalMeshField3D& PRES_hyd,
                   const LocalMeshField3D& PRES_hyd_ref)
{
    CheckFields("nonhydro3d::CalcPhydHGrad", {&DPhydDx, &DPhydDy, &PRES_hyd, &PRES_hyd_ref});
    const mesh::LocalMesh3D& lc = DPhydDx.Mesh();
    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();
    const std::size_t np = e.Np, nfp = e.NfpTot, ne = m.Ne, nall = np * m.NeA;
    const Real *const phyd = Ptr(PRES_hyd), *const pref = Ptr(PRES_hyd_ref);
    const Real* const gsqrt = m.Gsqrt.data();
    const Real* const gam = m.gam.data();
    const Real* const gi3 = m.GI3.data();  // (Np*NeA, 2)

    // Numerical flux (Fortran get_phyd_hgrad_numflux_generalhvc): (NfpTot, 2, Ne).
    utility::DualArray<Real> del(nfp * 2 * ne);
    Real* const d = del.DeviceData();
    utility::ParallelFor(nfp, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(fp, ke));
        const std::size_t ke2 = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const Real gh = m.GsqrtH(static_cast<std::size_t>(e.IndexH2Dto3D_bnd(fp)), ke2);
        const Real gvM = gsqrt[iM] / (gam[iM] * gam[iM]) / gh;
        const Real gvP = gsqrt[iP] / (gam[iP] * gam[iP]) / gh;
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1), nz = m.normal_fn(fp, ke, 2);
        const Real tmp1 = m.Fscale(fp, ke) * 0.5 * gvP * (phyd[iP] - pref[iP]);
        const Real tmp2 = m.Fscale(fp, ke) * 0.5 * gvM * (phyd[iM] - pref[iM]);
        d[fp + nfp * (0 + 2 * ke)] = (nx + gi3[iP] * nz) * tmp1 - (nx + gi3[iM] * nz) * tmp2;
        d[fp + nfp * (1 + 2 * ke)] = (ny + gi3[iP + nall] * nz) * tmp1 - (ny + gi3[iM + nall] * nz) * tmp2;
    });

    Real *const dx = Ptr(DPhydDx), *const dy = Ptr(DPhydDy);
#ifndef _OPENACC
    // On the host, element by element, with the matrices read along the columns. The terms are added
    // in the same order as in the kernel for the device below.
    using element::operation_detail::DenseMatVecHost;
    FELIB_OMP(omp parallel)
    {
        Real* const w = element::operation_detail::HostThreadBuffer(10 * np);
        Real *const gv = w, *const flux = w + np, *const fz1 = w + 2 * np, *const fz2 = w + 3 * np;
        Real *const df1 = w + 4 * np, *const df2 = w + 5 * np, *const df3x = w + 6 * np, *const df3y = w + 7 * np;
        Real *const l1 = w + 8 * np, *const l2 = w + 9 * np;
        FELIB_OMP(omp for)
        for (std::size_t ke = 0; ke < ne; ++ke) {
            const std::size_t ke2 = static_cast<std::size_t>(m.EMap3Dto2D(ke));
            for (std::size_t q = 0; q < np; ++q) {
                const std::size_t iq = q + np * ke;
                gv[q] = gsqrt[iq] /
                        (gam[iq] * gam[iq] * m.GsqrtH(static_cast<std::size_t>(e.IndexH2Dto3D(q)), ke2));
                flux[q] = gv[q] * (phyd[iq] - pref[iq]);
                fz1[q] = gi3[iq] * flux[q];
                fz2[q] = gi3[iq + nall] * flux[q];
            }
            DenseMatVecHost(np, np, e.Dx1.data(), flux, 1, df1);
            DenseMatVecHost(np, np, e.Dx2.data(), flux, 1, df2);
            DenseMatVecHost(np, np, e.Dx3.data(), fz1, 1, df3x);
            DenseMatVecHost(np, np, e.Dx3.data(), fz2, 1, df3y);
            DenseMatVecHost(np, nfp, e.Lift.data(), d + nfp * (0 + 2 * ke), 1, l1);
            DenseMatVecHost(np, nfp, e.Lift.data(), d + nfp * (1 + 2 * ke), 1, l2);
            for (std::size_t p = 0; p < np; ++p) {
                const Real e33 = m.Escale(p, ke, 2, 2);
                dx[p + np * ke] = (m.Escale(p, ke, 0, 0) * df1[p] + e33 * df3x[p] + l1[p]) / gv[p];
                dy[p + np * ke] = (m.Escale(p, ke, 1, 1) * df2[p] + e33 * df3y[p] + l2[p]) / gv[p];
            }
        }
    }
#else
    utility::ParallelFor(np, ne, [=](std::size_t p, std::size_t ke) {
        const std::size_t ke2 = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        // Flux = GsqrtV * (PRES_hyd - PRES_hyd_ref); Div(Flux, Flux, G13 Flux), Dz(G23 Flux).
        Real df1 = 0.0, df2 = 0.0, df3x = 0.0, df3y = 0.0, gvp = 1.0;
        for (std::size_t q = 0; q < np; ++q) {
            const std::size_t iq = q + np * ke;
            const Real gv = m.Gsqrt(q, ke) / (m.gam(q, ke) * m.gam(q, ke) *
                                              m.GsqrtH(static_cast<std::size_t>(e.IndexH2Dto3D(q)), ke2));
            if (q == p) gvp = gv;
            const Real flux = gv * (phyd[iq] - pref[iq]);
            df1 += e.Dx1(p, q) * flux;
            df2 += e.Dx2(p, q) * flux;
            df3x += e.Dx3(p, q) * (gi3[iq] * flux);
            df3y += e.Dx3(p, q) * (gi3[iq + nall] * flux);
        }
        Real l1 = 0.0, l2 = 0.0;
        for (std::size_t fp = 0; fp < nfp; ++fp) {
            l1 += e.Lift(p, fp) * d[fp + nfp * (0 + 2 * ke)];
            l2 += e.Lift(p, fp) * d[fp + nfp * (1 + 2 * ke)];
        }
        const Real e33 = m.Escale(p, ke, 2, 2);
        const Real gx = m.Escale(p, ke, 0, 0) * df1 + e33 * df3x + l1;
        const Real gy = m.Escale(p, ke, 1, 1) * df2 + e33 * df3y + l2;
        dx[p + np * ke] = gx / gvp;
        dy[p + np * ke] = gy / gvp;
    });
#endif
    utility::Fence();
}

void CalcPressure(MeshField3D& PRES, MeshField3D& DPRES, const MeshField3D& DDENS, const MeshField3D& MOMX,
                  const MeshField3D& MOMY, const MeshField3D& MOMZ, const MeshField3D& THERM,
                  const MeshField3D& PRES_hyd, const MeshField3D& DENS_hyd, const MeshField3D& THERM_hyd,
                  const MeshField3D& Rtot, const MeshField3D& CVtot, const MeshField3D& CPtot, bool entot_conserve)
{
    for (int n = 0; n < PRES.LocalMeshNum(); ++n) {
        if (entot_conserve) {
            EnTot2PRES(PRES.Local(n), DPRES.Local(n), DDENS.Local(n), MOMX.Local(n), MOMY.Local(n), MOMZ.Local(n),
                       THERM.Local(n), PRES_hyd.Local(n), DENS_hyd.Local(n), Rtot.Local(n), CVtot.Local(n));
        } else {
            DRHOT2PRES(PRES.Local(n), DPRES.Local(n), THERM.Local(n), PRES_hyd.Local(n), THERM_hyd.Local(n),
                       Rtot.Local(n), CVtot.Local(n), CPtot.Local(n));
        }
    }
}

void CalcThermPhyd(MeshField3D& THERM_hyd, const MeshField3D& PRES_hyd, const MeshField3D& DENS_hyd,
                   bool entot_conserve)
{
    (void)DENS_hyd;
    if (entot_conserve) {
        throw std::invalid_argument("nonhydro3d::CalcThermPhyd: the total energy scheme is not implemented");
    }
    for (int n = 0; n < THERM_hyd.LocalMeshNum(); ++n) CalcRHOTHyd(THERM_hyd.Local(n), PRES_hyd.Local(n));
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
