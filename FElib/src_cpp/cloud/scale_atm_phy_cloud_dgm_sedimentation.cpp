#include "cloud/scale_atm_phy_cloud_dgm_sedimentation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "cloud/scale_atm_phy_cloud_dgm_kernel.hpp"
#include "common/scale_const.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using kernel::CheckFields;
using kernel::HeatCapacity;
using kernel::MassViews;
using kernel::Val;
using std::size_t;

namespace {

const std::string kCaller = "Sedimentation";

// In the kernels, a node of the element ke = ke2D + Ne2D * ke_z is (p2D, pz), p = p2D + Nfp_v * pz. The faces are the
// bottom (f = 0) and the top (f = 1) ones, whose nodes are p2D, too.

//! The size of a local mesh, and the nodes on both sides of the horizontal faces (Fortran GetVmapZ1D).
struct Columns {
    size_t Nfp_v, Nnode_v, Np, Ne2D, NeZ, Ne;
    size_t fp_btm;  //!< the first face node of the bottom face in an element

    Columns(const element::ElementBase3D& elem, const mesh::LocalMesh3D& lmesh)
        : Nfp_v(elem.Nfp_v()),
          Nnode_v(elem.Nnode_v()),
          Np(elem.Np()),
          Ne2D(lmesh.Ne2D()),
          NeZ(lmesh.NeZ()),
          Ne(lmesh.Ne()),
          fp_btm(elem.Nfp_h() * elem.Nfaces_h())
    {
    }

    size_t Node(size_t p2D, size_t pz, size_t ke) const { return p2D + Nfp_v * (pz + Nnode_v * ke); }
    size_t FaceNode(size_t p2D, size_t f) const { return fp_btm + p2D + Nfp_v * f; }
    //! The node of the face in the element.
    size_t VMapM(size_t p2D, size_t f, size_t ke) const { return Node(p2D, f * (Nnode_v - 1), ke); }
    //! The node on the other side of the face; VMapM at the bottom and the top of the domain.
    size_t VMapP(size_t p2D, size_t f, size_t ke) const
    {
        if (f == 0) return ke >= Ne2D ? VMapM(p2D, 1, ke - Ne2D) : VMapM(p2D, 0, ke);
        return ke + Ne2D < Ne2D * NeZ ? VMapM(p2D, 0, ke + Ne2D) : VMapM(p2D, 1, ke);
    }
};

//! The vertical derivative Dz and the lifting of the two faces on a vertical line of nodes.
struct VerticalOperator {
    const Real *Dmat, *LiftMat;
    size_t Nnode_v;

    Real Dz(size_t pz, size_t k) const { return Dmat[pz + Nnode_v * k]; }
    Real Lift(size_t pz, size_t f) const { return LiftMat[pz + Nnode_v * f]; }
};

//! The geometry of a local mesh for the kernels.
struct Geometry {
    Columns col;
    VerticalOperator op;
    mesh::LocalMesh3DData<utility::DeviceSpace> lmesh;

    //! 1 / GsqrtV, GsqrtV = Gsqrt / (GsqrtH gam^2).
    Real RGsqrtV(size_t p2D, size_t p, size_t ke) const
    {
        const Real gam = lmesh.gam(p, ke);
        return 1.0 / (lmesh.Gsqrt(p, ke) / (lmesh.GsqrtH(p2D, ke % col.Ne2D) * (gam * gam)));
    }
};

//! A hydrometeor in a local mesh, with the work for it (Sedimentation::LocalWork).
struct Hydrometeor {
    HeatCapacity heat;
    const Real *TEMP, *vterm, *delz;
    Real *RHOQ, *DzRHOQ, *DzRHOE, *NDcoefEuler, *outward_flux, *fct_coef, *del_flux, *del_flux_ei, *dRHOQ, *dRHOE;

    //! The fluxes of the mass and the internal energy in the element.
    Real qflx(size_t i) const { return vterm[i] * RHOQ[i] - NDcoefEuler[i] * DzRHOQ[i]; }
    Real eflx(size_t i) const { return vterm[i] * RHOQ[i] * TEMP[i] * heat.CV - NDcoefEuler[i] * DzRHOE[i]; }
};

//! The numerical fluxes of the mass and the internal energy through a face, and those in the element at the face;
//! all of them times nz.
struct FaceFlux {
    Real numflux, numflux_ei, qflxM, eflxM;
};

FaceFlux CalcFaceFlux(const Columns& col, const Hydrometeor& q, size_t p2D, size_t f, size_t ke, Real nz)
{
    const size_t iM = col.VMapM(p2D, f, ke), iP = col.VMapP(p2D, f, ke);
    const Real CV = q.heat.CV;
    const Real RHOQ_M = q.RHOQ[iM], RHOQ_P = q.RHOQ[iP];
    const Real RHOQT_M = RHOQ_M * q.TEMP[iM], RHOQT_P = RHOQ_P * q.TEMP[iP];
    const Real NDcoef_M = q.NDcoefEuler[iM], NDcoef_P = q.NDcoefEuler[iP];
    const Real velM = q.vterm[iM] * nz, velP0 = q.vterm[iP] * nz;
    const Real alpha = nz * nz * std::max(std::abs(velM), std::abs(velP0));
    const Real velP = (f == 1 && iP == iM) ? -velM : velP0;  // no advective flux through the top of the domain

    FaceFlux flux;
    flux.numflux = 0.5 * (RHOQ_P * velP + RHOQ_M * velM - (NDcoef_P * q.DzRHOQ[iP] + NDcoef_M * q.DzRHOQ[iM]) * nz -
                          alpha * (RHOQ_P - RHOQ_M));
    flux.numflux_ei = 0.5 * (CV * (RHOQT_P * velP + RHOQT_M * velM) -
                             (NDcoef_P * q.DzRHOE[iP] + NDcoef_M * q.DzRHOE[iM]) * nz -
                             alpha * CV * (RHOQT_P - RHOQT_M));
    flux.qflxM = RHOQ_M * velM - NDcoef_M * q.DzRHOQ[iM] * nz;
    flux.eflxM = RHOQT_M * velM * CV - NDcoef_M * q.DzRHOE[iM] * nz;
    return flux;
}

// The parts of a step for a hydrometeor in a local mesh. The kernels are asynchronous.

//! The vertical gradients of rho q and its internal energy, and the numerical viscosity.
void CalcGradient(const Geometry& geom, const Hydrometeor& q)
{
    const Columns col = geom.col;
    utility::ParallelFor(col.Nfp_v, col.Nnode_v, col.Ne, [=](size_t p2D, size_t pz, size_t ke) {
        const size_t p = p2D + col.Nfp_v * pz, i = p + col.Np * ke;
        const Real CV = q.heat.CV;
        Real DzRHOQ = 0.0, DzRHOE = 0.0;
        for (size_t k = 0; k < col.Nnode_v; ++k) {
            const size_t ik = p2D + col.Nfp_v * k + col.Np * ke;  // faster on GPUs than col.Node
            DzRHOQ += geom.op.Dz(pz, k) * q.RHOQ[ik];
            DzRHOE += geom.op.Dz(pz, k) * (q.RHOQ[ik] * CV * q.TEMP[ik]);
        }
        const Real E33 = geom.lmesh.Escale(p, ke, 2, 2);
        DzRHOQ *= E33;
        DzRHOE *= E33;
        for (size_t f = 0; f < 2; ++f) {
            const size_t fp = col.FaceNode(p2D, f), iM = col.VMapM(p2D, f, ke), iP = col.VMapP(p2D, f, ke);
            const Real coef = 0.5 * geom.op.Lift(pz, f) * geom.lmesh.Fscale(fp, ke) * geom.lmesh.normal_fn(fp, ke, 2);
            DzRHOQ += coef * (q.RHOQ[iP] - q.RHOQ[iM]);
            DzRHOE += coef * CV * (q.RHOQ[iP] * q.TEMP[iP] - q.RHOQ[iM] * q.TEMP[iM]);
        }
        q.DzRHOQ[i] = DzRHOQ;
        q.DzRHOE[i] = DzRHOE;
        q.NDcoefEuler[i] = 0.5 * q.delz[ke] * std::abs(q.vterm[i]);
    });
}

//! The mass flowing out of the elements, and the factor of the element by which it does not exceed the mass of the
//! element (Fortran netOutwardFlux, fct_coef).
void CalcFctCoef(const Geometry& geom, const Hydrometeor& q, const Real* IntWeight_lgl, const Real* FaceIntWeight,
                 Real dt)
{
    const Columns col = geom.col;
    const Real rdt = 1.0 / dt;
    utility::ParallelForWithSums(
        col.Nfp_v, 2 * col.Ne,
        [=](size_t p2D, size_t face, Real& outward, Real&) {
            const size_t f = face % 2, ke = face / 2, fp = col.FaceNode(p2D, f);
            const Real J = geom.lmesh.J.data()[col.VMapM(p2D, f, ke)];
            const FaceFlux flux = CalcFaceFlux(col, q, p2D, f, ke, geom.lmesh.normal_fn(fp, ke, 2));
            outward = FaceIntWeight[p2D] * J * geom.lmesh.Fscale(fp, ke) * flux.numflux;
        },
        [=](size_t p2D, size_t face, Real outward, Real) {
            if (p2D == 0) q.outward_flux[face] = outward;
        });
    utility::ParallelForWithSums(
        col.Np, col.Ne,
        [=](size_t p, size_t ke, Real& mass, Real&) {
            const Real RGsqrtV = geom.RGsqrtV(p % col.Nfp_v, p, ke);
            mass = geom.lmesh.J(p, ke) * IntWeight_lgl[p] * q.RHOQ[p + col.Np * ke] / RGsqrtV;
        },
        [=](size_t p, size_t ke, Real mass, Real) {
            if (p > 0) return;
            const Real netOutwardFlux =
                std::max(0.0, q.outward_flux[2 * ke]) + std::max(0.0, q.outward_flux[1 + 2 * ke]);
            q.fct_coef[ke] = std::max(0.0, std::min(1.0, mass * rdt / (netOutwardFlux + 1.0e-10)));
        });
}

//! (the numerical flux multiplied by the factor of the element from which the water flows out) - (that in the element)
void CalcDelFlux(const Geometry& geom, const Hydrometeor& q)
{
    const Columns col = geom.col;
    utility::ParallelFor(col.Nfp_v, size_t(2), col.Ne, [=](size_t p2D, size_t f, size_t ke) {
        const Real nz = geom.lmesh.normal_fn(col.FaceNode(p2D, f), ke, 2);
        const FaceFlux flux = CalcFaceFlux(col, q, p2D, f, ke, nz);
        const size_t keP = col.VMapP(p2D, f, ke) / col.Np;
        const Real R = q.outward_flux[f + 2 * ke] >= 0.0 ? q.fct_coef[ke] : q.fct_coef[keP];
        q.del_flux[p2D + col.Nfp_v * (f + 2 * ke)] = flux.numflux * R - flux.qflxM;
        q.del_flux_ei[p2D + col.Nfp_v * (f + 2 * ke)] = flux.numflux_ei * R - flux.eflxM;
    });
}

//! The numerical fluxes at the surface: those in the element multiplied by the factor.
void AddSurfaceFlux(const Geometry& geom, const Hydrometeor& q, Real* sflx, Real* sflx_engi, Real weight)
{
    const Columns col = geom.col;
    utility::ParallelFor(col.Nfp_v, col.Ne2D, [=](size_t p2D, size_t ke2D) {
        const size_t i = col.Node(p2D, 0, ke2D);
        sflx[p2D + col.Nfp_v * ke2D] += q.qflx(i) * q.fct_coef[ke2D] * weight;
        sflx_engi[p2D + col.Nfp_v * ke2D] += q.eflx(i) * q.fct_coef[ke2D] * weight;
    });
}

//! dRHOQ and dRHOE, the changes of rho q and the internal energy; adds the mass flux to FLX_hydro.
void CalcChange(const Geometry& geom, const Hydrometeor& q, Real* FLX_hydro, Real dt, Real weight)
{
    const Columns col = geom.col;
    const Real GRAV = common::Const().GRAV;
    utility::ParallelFor(col.Nfp_v, col.Nnode_v, col.Ne, [=](size_t p2D, size_t pz, size_t ke) {
        const size_t p = p2D + col.Nfp_v * pz, i = p + col.Np * ke;
        Real div_q = 0.0, div_e = 0.0;  // the vertical derivatives of the fluxes
        for (size_t k = 0; k < col.Nnode_v; ++k) {
            const size_t ik = col.Node(p2D, k, ke);
            div_q += geom.op.Dz(pz, k) * q.qflx(ik);
            div_e += geom.op.Dz(pz, k) * q.eflx(ik);
        }
        const Real E33 = geom.lmesh.Escale(p, ke, 2, 2), qflx = q.qflx(i);
        div_q *= E33;
        div_e *= E33;
        for (size_t f = 0; f < 2; ++f) {
            const Real coef = geom.op.Lift(pz, f) * geom.lmesh.Fscale(col.FaceNode(p2D, f), ke);
            div_q += coef * q.del_flux[p2D + col.Nfp_v * (f + 2 * ke)];
            div_e += coef * q.del_flux_ei[p2D + col.Nfp_v * (f + 2 * ke)];
        }
        const Real RGsqrtV = geom.RGsqrtV(p2D, p, ke);
        q.dRHOQ[i] = -dt * div_q * RGsqrtV;
        q.dRHOE[i] = -dt * (div_e * RGsqrtV + qflx * GRAV);
        FLX_hydro[i] += qflx * weight;
    });
}

//! The new state, without negative values and with the same mass of the hydrometeor in the element.
void UpdateState(const Geometry& geom, const Hydrometeor& q, MassViews mass, Real* RHOE, const Real* IntWeight_lgl)
{
    const size_t Np = geom.col.Np;
    const Real *const Gsqrt = geom.lmesh.Gsqrt.data(), *const J = geom.lmesh.J.data();
    utility::ParallelForWithSums(
        Np, geom.col.Ne,
        [=](size_t p, size_t ke, Real& RHOQ0, Real& RHOQ1) {
            const size_t i = p + Np * ke;
            const Real int_w = Gsqrt[i] * J[i] * IntWeight_lgl[p], RHOQ_new = q.RHOQ[i] + q.dRHOQ[i];
            RHOQ0 = int_w * RHOQ_new;
            RHOQ1 = int_w * std::max(0.0, RHOQ_new);
        },
        [=](size_t p, size_t ke, Real RHOQ0, Real RHOQ1) {
            const Real fac = RHOQ0 / (RHOQ1 + 1.0e-32);
            const size_t i = p + Np * ke;
            const Real RHOQ_old = q.RHOQ[i];
            const Real dDENS = fac * std::max(0.0, RHOQ_old + q.dRHOQ[i]) - RHOQ_old;
            q.RHOQ[i] = RHOQ_old + dDENS;
            mass.Add(i, dDENS, q.heat);
            RHOE[i] += q.dRHOE[i];
        });
}

}  // namespace

Sedimentation::LocalWork::LocalWork(const mesh::LocalMesh3D& lmesh, int Np, int Nfp_v, int Nnode_v)
    : delz(lmesh.Ne()),
      DzRHOQ(size_t(Np) * lmesh.Ne()),
      DzRHOE(DzRHOQ.size()),
      NDcoefEuler(DzRHOQ.size()),
      outward_flux(2 * lmesh.Ne()),
      fct_coef(lmesh.Ne()),
      del_flux(size_t(2 * Nfp_v) * lmesh.Ne()),
      del_flux_ei(del_flux.size()),
      dRHOQ(DzRHOQ.size()),
      dRHOE(DzRHOQ.size())
{
    const auto EToV = lmesh.EToV();
    const auto pos_ev = lmesh.pos_ev();
    for (int ke = 0; ke < lmesh.Ne(); ++ke) {
        delz.HostData()[ke] = (pos_ev(EToV(ke, 4), 2) - pos_ev(EToV(ke, 0), 2)) / Nnode_v;
    }
    delz.UpdateDevice();
}

Sedimentation::Sedimentation(const mesh::MeshBase3D& mesh, const atmosphere::HydrometeorTable& hydro, int nwaters,
                             int nices)
    : mesh_(&mesh), hydro_(hydro), nwaters_(nwaters), nices_(nices)
{
    if (nwaters < 0 || nices < 0) throw std::invalid_argument(kCaller + ": wrong number of the hydrometeors");
    const auto& elem = mesh.RefElem3D();
    const element::HexahedralElement lumped_elem(elem.PolyOrder_h(), elem.PolyOrder_v(), true);
    const size_t Nfp_v = elem.Nfp_v(), Nnode_v = elem.Nnode_v();
    const size_t Nfaces_h = elem.Nfaces_h(), fp_btm = elem.Nfp_h() * elem.Nfaces_h();

    Dmat_ = utility::DualArray<Real>(Nnode_v * Nnode_v);
    LiftMat_ = utility::DualArray<Real>(Nnode_v * 2);
    const auto Dmat = Dmat_.HostView<2>(Nnode_v, Nnode_v), LiftMat = LiftMat_.HostView<2>(Nnode_v, size_t(2));
    for (size_t pz = 0; pz < Nnode_v; ++pz) {
        for (size_t k = 0; k < Nnode_v; ++k) Dmat(pz, k) = elem.Dx3()(Nfp_v * pz, Nfp_v * k);
        for (size_t f = 0; f < 2; ++f) LiftMat(pz, f) = lumped_elem.Lift()(Nfp_v * pz, fp_btm + Nfp_v * f);
    }
    Dmat_.UpdateDevice();
    LiftMat_.UpdateDevice();

    const size_t Nfaces = Nfaces_h + 2, NfpTot = elem.NfpTot();
    const utility::DualArray<Real> weight(Nfaces * NfpTot);  // of all the faces
    elem.GenFaceIntWeight(weight.HostView<2>(Nfaces, NfpTot));
    FaceIntWeight_ = utility::DualArray<Real>(Nfp_v);
    for (size_t p2D = 0; p2D < Nfp_v; ++p2D) {
        FaceIntWeight_.HostData()[p2D] = weight.HostView<2>(Nfaces, NfpTot)(Nfaces_h, fp_btm + p2D);
    }
    FaceIntWeight_.UpdateDevice();

    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        work_.emplace_back(mesh.LocalMesh(n), elem.Np(), elem.Nfp_v(), elem.Nnode_v());
    }
}

void Sedimentation::CheckStepArgs(const SedimentationState& s, const SedimentationFluxes& flux, const MeshField3D& TEMP,
                                  const std::vector<const MeshField3D*>& vterm) const
{
    const size_t QHA = nwaters_ + nices_;
    if (s.RHOQ.size() != QHA || vterm.size() != QHA) {
        throw std::invalid_argument(kCaller + ": the number of the fields is not that of the hydrometeors");
    }
    CheckFields(kCaller, *mesh_, vterm);
    CheckFields(kCaller, *mesh_, {s.RHOQ.begin(), s.RHOQ.end()});
    CheckFields(kCaller, *mesh_, {&s.DENS, &s.CPtot, &s.CVtot, &s.RHOE, &flux.FLX_hydro, &TEMP});
    kernel::CheckFields2D(kCaller, *mesh_, {&flux.SFLX_rain, &flux.SFLX_snow, &flux.SFLX_ENGI});
}

void Sedimentation::Step(const SedimentationState& s, const SedimentationFluxes& flux, const MeshField3D& TEMP,
                         const std::vector<const MeshField3D*>& vterm, Real dt, Real flux_weight)
{
    CheckStepArgs(s, flux, TEMP, vterm);
    const auto& elem = mesh_->RefElem3D();
    const Real *const IntWeight_lgl = elem.DeviceData().IntWeightLgl.data(),
                      *const FaceIntWeight = FaceIntWeight_.DeviceData();
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const Columns col(elem, lmesh);
        const Geometry geom{col, {Dmat_.DeviceData(), LiftMat_.DeviceData(), col.Nnode_v}, lmesh.DeviceData()};
        const MassViews mass{Val(s.DENS, n), Val(s.CPtot, n), Val(s.CVtot, n)};
        const LocalWork& w = work_[n];

        kernel::MultiplyHeatByDens(mass, col.Np * col.Ne);
        for (int iq = 0; iq < nwaters_ + nices_; ++iq) {
            const bool is_ice = iq >= nwaters_;
            const Hydrometeor q{kernel::GetHeatCapacity(hydro_, is_ice),
                                Val(TEMP, n),
                                Val(*vterm[iq], n),
                                w.delz.DeviceData(),
                                Val(*s.RHOQ[iq], n),
                                w.DzRHOQ.DeviceData(),
                                w.DzRHOE.DeviceData(),
                                w.NDcoefEuler.DeviceData(),
                                w.outward_flux.DeviceData(),
                                w.fct_coef.DeviceData(),
                                w.del_flux.DeviceData(),
                                w.del_flux_ei.DeviceData(),
                                w.dRHOQ.DeviceData(),
                                w.dRHOE.DeviceData()};
            CalcGradient(geom, q);
            CalcFctCoef(geom, q, IntWeight_lgl, FaceIntWeight, dt);
            CalcDelFlux(geom, q);
            AddSurfaceFlux(geom, q, Val(is_ice ? flux.SFLX_snow : flux.SFLX_rain, n), Val(flux.SFLX_ENGI, n),
                           flux_weight);
            CalcChange(geom, q, Val(flux.FLX_hydro, n), dt, flux_weight);
            UpdateState(geom, q, mass, Val(s.RHOE, n), IntWeight_lgl);
        }
        kernel::DivideHeatByDens(mass, col.Np * col.Ne);
    }
    utility::Fence();
}

void Sedimentation::CalcMomentumTendency(const MomentumTends& tend, const MomentumFields& mom, const MeshField3D& DENS,
                                         const MeshField3D& FLX_hydro) const
{
    const std::vector<MeshField3D*> MOM_t{&tend.MOMX_t, &tend.MOMY_t, &tend.MOMZ_t};
    const std::vector<const MeshField3D*> MOM{&mom.MOMX, &mom.MOMY, &mom.MOMZ};
    CheckFields(kCaller, *mesh_, {MOM_t.begin(), MOM_t.end()});
    CheckFields(kCaller, *mesh_, MOM);
    CheckFields(kCaller, *mesh_, {&DENS, &FLX_hydro});

    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const Columns col(mesh_->RefElem3D(), lmesh);
        const Geometry geom{col, {Dmat_.DeviceData(), LiftMat_.DeviceData(), col.Nnode_v}, lmesh.DeviceData()};
        const Real *const dens = Val(DENS, n), *const mflx = Val(FLX_hydro, n);
        for (int c = 0; c < 3; ++c) {
            Real* const mom_t = Val(*MOM_t[c], n);
            const Real* const mom_c = Val(*MOM[c], n);
            utility::ParallelFor(col.Nfp_v, col.Nnode_v, col.Ne, [=](size_t p2D, size_t pz, size_t ke) {
                const size_t p = p2D + col.Nfp_v * pz;
                Real div = 0.0;  // the vertical derivative of the flux
                for (size_t k = 0; k < col.Nnode_v; ++k) {
                    const size_t ik = col.Node(p2D, k, ke);
                    div += geom.op.Dz(pz, k) * (mflx[ik] * mom_c[ik] / dens[ik]);
                }
                div *= geom.lmesh.Escale(p, ke, 2, 2);
                for (size_t f = 0; f < 2; ++f) {
                    const size_t fp = col.FaceNode(p2D, f), iM = col.VMapM(p2D, f, ke), iP = col.VMapP(p2D, f, ke);
                    const Real nz = geom.lmesh.normal_fn(fp, ke, 2);
                    const Real velM = mflx[iM] * nz / dens[iM], velP = mflx[iP] * nz / dens[iP];
                    const Real alpha = nz * nz * std::max(std::abs(velM), std::abs(velP));
                    div += geom.op.Lift(pz, f) * geom.lmesh.Fscale(fp, ke) * 0.5 *
                           (mom_c[iP] * velP - mom_c[iM] * velM - alpha * (mom_c[iP] - mom_c[iM]));
                }
                mom_t[p + col.Np * ke] = -div * geom.RGsqrtV(p2D, p, ke);
            });
        }
    }
    utility::Fence();
}

}  // namespace cloud
}  // namespace FElib
