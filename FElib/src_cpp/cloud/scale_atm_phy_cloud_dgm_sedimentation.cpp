#include "cloud/scale_atm_phy_cloud_dgm_sedimentation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

#include "common/scale_const.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace cloud {

using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("Sedimentation: " + msg); }

template <typename Field>
Real* Val(Field& f, int n)
{
    return f.Local(n).DeviceData().val.data();
}
template <typename Field>
const Real* Val(const Field& f, int n)
{
    return f.Local(n).DeviceData().val.data();
}

//! The columns of the elements: the node h + Nh v of the element ke = ke2D + Ne2D ke_z.
struct Column {
    size_t Nh, Nv, Ne2D, NeZ;

    //! The node h of the bottom (f = 0) or top (f = 1) face of the element.
    size_t Inner(size_t h, size_t f, size_t ke) const { return h + Nh * (f * (Nv - 1) + Nv * ke); }
    //! The node on the other side of the face; Inner at the bottom and the top of the domain.
    size_t Outer(size_t h, size_t f, size_t ke) const
    {
        if (f == 0) return ke >= Ne2D ? Inner(h, 1, ke - Ne2D) : Inner(h, 0, ke);
        return ke + Ne2D < Ne2D * NeZ ? Inner(h, 0, ke + Ne2D) : Inner(h, 1, ke);
    }
};

//! 1 / GsqrtV, GsqrtV = Gsqrt / (GsqrtH gam^2), at the node p of the element ke.
struct RGsqrtV {
    const Real *gsqrt, *gsqrth, *gam;
    size_t Nh, Np, Ne2D;

    explicit RGsqrtV(const mesh::LocalMesh3DData<utility::DeviceSpace>& m, const Column& col)
        : gsqrt(m.Gsqrt.data()),
          gsqrth(m.GsqrtH.data()),
          gam(m.gam.data()),
          Nh(col.Nh),
          Np(col.Nh * col.Nv),
          Ne2D(col.Ne2D)
    {
    }
    Real operator()(size_t p, size_t ke) const
    {
        const size_t i = p + Np * ke;
        return 1.0 / (gsqrt[i] / (gsqrth[p % Nh + Nh * (ke % Ne2D)] * (gam[i] * gam[i])));
    }
};

//! The numerical fluxes through a face, and the fluxes in the element at the face, times nz.
struct FaceFlux {
    Real q, e, q_in, e_in;
};

//! Calculates FaceFlux of a hydrometeor.
struct FaceFluxKernel {
    Column col;
    const Real *rhoq, *temp, *vterm, *dzq, *dze, *nu;
    Real cv;

    FaceFlux operator()(size_t h, size_t f, size_t ke, Real nz) const
    {
        const size_t im = col.Inner(h, f, ke), ip = col.Outer(h, f, ke);
        const Real qM = rhoq[im], qP = rhoq[ip], eM = qM * temp[im], eP = qP * temp[ip];
        const Real vM = vterm[im] * nz, vP0 = vterm[ip] * nz;
        const Real alpha = nz * nz * std::max(std::abs(vM), std::abs(vP0));
        const Real vP = (f == 1 && ip == im) ? -vM : vP0;  // no advective flux through the top
        FaceFlux r;
        r.q = 0.5 * (qP * vP + qM * vM - (nu[ip] * dzq[ip] + nu[im] * dzq[im]) * nz - alpha * (qP - qM));
        r.e = 0.5 * (cv * (eP * vP + eM * vM) - (nu[ip] * dze[ip] + nu[im] * dze[im]) * nz - alpha * cv * (eP - eM));
        r.q_in = qM * vM - nu[im] * dzq[im] * nz;
        r.e_in = eM * vM * cv - nu[im] * dze[im] * nz;
        return r;
    }
};

}  // namespace

Sedimentation::Sedimentation(const mesh::MeshBase3D& mesh, const atmosphere::HydrometeorTable& hydro, int nwaters,
                             int nices)
    : mesh_(&mesh), hydro_(hydro), nwaters_(nwaters), nices_(nices)
{
    if (nwaters < 0 || nices < 0) Invalid("wrong number of the hydrometeors");
    const auto& elem = mesh.RefElem3D();
    const element::HexahedralElement lumped(elem.PolyOrder_h(), elem.PolyOrder_v(), true);
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v());
    const size_t np = nh * nv, fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    const size_t nfaces_h = static_cast<size_t>(elem.Nfaces_h()), nfptot = static_cast<size_t>(elem.NfpTot());

    dmat_ = utility::DualArray<Real>(nv * nv);
    lift_ = utility::DualArray<Real>(nv * 2);
    const auto d = dmat_.HostView<2>(nv, nv), l = lift_.HostView<2>(nv, size_t(2));
    for (size_t v = 0; v < nv; ++v) {
        for (size_t k = 0; k < nv; ++k) d(v, k) = elem.Dx3()(nh * v, nh * k);
        for (size_t f = 0; f < 2; ++f) l(v, f) = lumped.Lift()(nh * v, fp_btm + nh * f);
    }
    dmat_.UpdateDevice();
    lift_.UpdateDevice();

    const utility::DualArray<Real> w((nfaces_h + 2) * nfptot);
    const auto wf = w.HostView<2>(nfaces_h + 2, nfptot);
    elem.GenFaceIntWeight(wf);
    wh_ = utility::DualArray<Real>(nh);
    for (size_t h = 0; h < nh; ++h) wh_.HostData()[h] = wf(nfaces_h, fp_btm + h);
    wh_.UpdateDevice();

    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lc = mesh.LocalMesh(n);
        const size_t ne = static_cast<size_t>(lc.Ne()), len = np * ne;
        using Array = utility::DualArray<Real>;
        LocalWork wk{Array(ne),  Array(len), Array(len),    Array(len),         Array(len),
                     Array(len), Array(ne),  Array(2 * ne), Array(nh * 4 * ne)};
        for (size_t ke = 0; ke < ne; ++ke) {
            const size_t btm = static_cast<size_t>(lc.EToV()(ke, 0)), top = static_cast<size_t>(lc.EToV()(ke, 4));
            wk.dz.HostData()[ke] = (lc.pos_ev()(top, 2) - lc.pos_ev()(btm, 2)) / static_cast<Real>(nv);
        }
        wk.dz.UpdateDevice();
        work_.push_back(std::move(wk));
    }
}

void Sedimentation::Check(const std::vector<const MeshField3D*>& fields) const
{
    for (const MeshField3D* f : fields) {
        if (f == nullptr || &f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
}

void Sedimentation::Step(const SedimentationState& s, const SedimentationFluxes& flux, const MeshField3D& TEMP,
                         const std::vector<const MeshField3D*>& vterm, Real dt, Real flux_weight)
{
    const size_t nq = static_cast<size_t>(nwaters_ + nices_);
    if (s.RHOQ.size() != nq || vterm.size() != nq) Invalid("the number of the fields is not that of the hydrometeors");
    Check(vterm);
    Check({s.RHOQ.begin(), s.RHOQ.end()});
    Check({&s.DENS, &s.CPtot, &s.CVtot, &s.RHOE, &flux.FLX_hydro, &TEMP});
    for (const MeshField2D* f : {&flux.SFLX_rain, &flux.SFLX_snow, &flux.SFLX_ENGI}) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }

    const auto& elem = mesh_->RefElem3D();
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v()), np = nh * nv;
    const size_t fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    const Real *const dmat = dmat_.DeviceData(), *const lift = lift_.DeviceData(), *const wh = wh_.DeviceData();
    const Real* const w3 = elem.DeviceData().IntWeightLgl.data();
    const Real grav = common::Const().GRAV, rdt = 1.0 / dt;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto m = mesh_->LocalMesh(n).DeviceData();
        const auto escale = m.Escale;
        const auto fscale = m.Fscale;
        const auto normal = m.normal_fn;
        const Real *const jac = m.J.data(), *const gsqrt = m.Gsqrt.data();
        const size_t ne = m.Ne, ne2d = m.Ne2D;
        const Column col{nh, nv, ne2d, m.NeZ};
        const RGsqrtV rgsqrtv(m, col);
        LocalWork& wk = work_[static_cast<size_t>(n)];
        const Real* const dz = wk.dz.DeviceData();
        Real *const dzq = wk.dzq.DeviceData(), *const dze = wk.dze.DeviceData(), *const nu = wk.nu.DeviceData();
        Real *const dq = wk.dq.DeviceData(), *const de = wk.de.DeviceData(), *const fct = wk.fct.DeviceData();
        Real *const outflux = wk.outflux.DeviceData(), *const delq = wk.delflx.DeviceData();
        Real* const dele = delq + nh * 2 * ne;
        Real *const dens = Val(s.DENS, n), *const rhoe = Val(s.RHOE, n), *const flx = Val(flux.FLX_hydro, n);
        Real *const cptot = Val(s.CPtot, n), *const cvtot = Val(s.CVtot, n);  // times the density in the loop
        Real* const sflx_e = Val(flux.SFLX_ENGI, n);
        const Real* const temp = Val(TEMP, n);

        utility::ParallelFor(np * ne, [=](size_t i) {
            cptot[i] *= dens[i];
            cvtot[i] *= dens[i];
        });
        for (size_t iq = 0; iq < nq; ++iq) {
            const bool ice = iq >= static_cast<size_t>(nwaters_);
            const Real cp = ice ? hydro_.CP_ICE : hydro_.CP_WATER, cv = ice ? hydro_.CV_ICE : hydro_.CV_WATER;
            Real* const rhoq = Val(*s.RHOQ[iq], n);
            Real* const sflx = Val(ice ? flux.SFLX_snow : flux.SFLX_rain, n);
            const Real* const vt = Val(*vterm[iq], n);

            // the gradients of rho q and its internal energy, and the numerical viscosity
            utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
                const size_t h = p % nh, v = p / nh, i = p + np * ke;
                Real q = 0.0, e = 0.0;
                for (size_t k = 0; k < nv; ++k) {
                    const size_t ik = h + nh * k + np * ke;
                    q += dmat[v + nv * k] * rhoq[ik];
                    e += dmat[v + nv * k] * (rhoq[ik] * cv * temp[ik]);
                }
                const Real e33 = escale(p, ke, 2, 2);
                q *= e33;
                e *= e33;
                for (size_t f = 0; f < 2; ++f) {
                    const size_t fp = fp_btm + h + nh * f, im = col.Inner(h, f, ke), ip = col.Outer(h, f, ke);
                    const Real c = 0.5 * lift[v + nv * f] * fscale(fp, ke) * normal(fp, ke, 2);
                    q += c * (rhoq[ip] - rhoq[im]);
                    e += c * cv * (rhoq[ip] * temp[ip] - rhoq[im] * temp[im]);
                }
                dzq[i] = q;
                dze[i] = e;
                nu[i] = 0.5 * dz[ke] * std::abs(vt[i]);
            });

            // the factor of the element, by which its outflow does not exceed its mass
            const FaceFluxKernel face{col, rhoq, temp, vt, dzq, dze, nu, cv};
            utility::ParallelForWithSums(
                nh, 2 * ne,
                [=](size_t h, size_t kf, Real& out, Real&) {  // of the bottom or top face, outward
                    const size_t f = kf % 2, ke = kf / 2, fp = fp_btm + h + nh * f;
                    out = wh[h] * jac[col.Inner(h, f, ke)] * fscale(fp, ke) * face(h, f, ke, normal(fp, ke, 2)).q;
                },
                [=](size_t h, size_t kf, Real out, Real) {
                    if (h == 0) outflux[kf] = out;
                });
            utility::ParallelForWithSums(
                np, ne,
                [=](size_t p, size_t ke, Real& mass, Real&) {
                    mass = jac[p + np * ke] * w3[p] * rhoq[p + np * ke] / rgsqrtv(p, ke);
                },
                [=](size_t p, size_t ke, Real mass, Real) {
                    if (p > 0) return;
                    const Real out = std::max(0.0, outflux[2 * ke]) + std::max(0.0, outflux[1 + 2 * ke]);
                    fct[ke] = std::max(0.0, std::min(1.0, mass * rdt / (out + 1.0e-10)));
                });
            utility::ParallelFor(nh, size_t(2), ne, [=](size_t h, size_t f, size_t ke) {
                const FaceFlux r = face(h, f, ke, normal(fp_btm + h + nh * f, ke, 2));
                const size_t ke_out = col.Outer(h, f, ke) / np;
                const Real c = outflux[f + 2 * ke] >= 0.0 ? fct[ke] : fct[ke_out];
                delq[h + nh * (f + 2 * ke)] = r.q * c - r.q_in;
                dele[h + nh * (f + 2 * ke)] = r.e * c - r.e_in;
            });

            // the numerical fluxes at the surface: those in the element multiplied by the factor
            utility::ParallelFor(nh, ne2d, [=](size_t h, size_t ke) {
                const size_t i = h + np * ke;
                sflx[h + nh * ke] += (vt[i] * rhoq[i] - nu[i] * dzq[i]) * fct[ke] * flux_weight;
                sflx_e[h + nh * ke] += (vt[i] * rhoq[i] * temp[i] * cv - nu[i] * dze[i]) * fct[ke] * flux_weight;
            });

            // the fluxes in the elements
            utility::ParallelFor(np, ne, [=](size_t p, size_t ke) {
                const size_t h = p % nh, v = p / nh, i = p + np * ke;
                Real q = 0.0, e = 0.0;
                for (size_t k = 0; k < nv; ++k) {
                    const size_t ik = h + nh * k + np * ke;
                    q += dmat[v + nv * k] * (vt[ik] * rhoq[ik] - nu[ik] * dzq[ik]);
                    e += dmat[v + nv * k] * (vt[ik] * rhoq[ik] * temp[ik] * cv - nu[ik] * dze[ik]);
                }
                const Real e33 = escale(p, ke, 2, 2), qflx = vt[i] * rhoq[i] - nu[i] * dzq[i];
                q *= e33;
                e *= e33;
                for (size_t f = 0; f < 2; ++f) {
                    const Real c = lift[v + nv * f] * fscale(fp_btm + h + nh * f, ke);
                    q += c * delq[h + nh * (f + 2 * ke)];
                    e += c * dele[h + nh * (f + 2 * ke)];
                }
                const Real rgv = rgsqrtv(p, ke);
                dq[i] = -dt * q * rgv;
                de[i] = -dt * (e * rgv + qflx * grav);
                flx[i] += qflx * flux_weight;
            });

            // the new state: without negative values, and with the same mass in the element
            utility::ParallelForWithSums(
                np, ne,
                [=](size_t p, size_t ke, Real& m0, Real& m1) {
                    const size_t i = p + np * ke;
                    const Real wj = gsqrt[i] * jac[i] * w3[p], q = rhoq[i] + dq[i];
                    m0 = wj * q;
                    m1 = wj * std::max(0.0, q);
                },
                [=](size_t p, size_t ke, Real m0, Real m1) {
                    const Real fac = m0 / (m1 + 1.0e-32);
                    const size_t i = p + np * ke;
                    const Real q0 = rhoq[i], d = fac * std::max(0.0, q0 + dq[i]) - q0;
                    rhoq[i] = q0 + d;
                    dens[i] += d;
                    cptot[i] += cp * d;
                    cvtot[i] += cv * d;
                    rhoe[i] += de[i];
                });
        }
        utility::ParallelFor(np * ne, [=](size_t i) {
            cptot[i] /= dens[i];
            cvtot[i] /= dens[i];
        });
    }
    utility::Fence();
}

void Sedimentation::CalcMomentumTendency(MeshField3D& MOMX_t, MeshField3D& MOMY_t, MeshField3D& MOMZ_t,
                                         const MeshField3D& DENS, const MeshField3D& MOMX, const MeshField3D& MOMY,
                                         const MeshField3D& MOMZ, const MeshField3D& FLX_hydro) const
{
    Check({&MOMX_t, &MOMY_t, &MOMZ_t, &DENS, &MOMX, &MOMY, &MOMZ, &FLX_hydro});
    const auto& elem = mesh_->RefElem3D();
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v()), np = nh * nv;
    const size_t fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    const Real *const dmat = dmat_.DeviceData(), *const lift = lift_.DeviceData();
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto m = mesh_->LocalMesh(n).DeviceData();
        const auto escale = m.Escale;
        const auto fscale = m.Fscale;
        const auto normal = m.normal_fn;
        const Column col{nh, nv, m.Ne2D, m.NeZ};
        const RGsqrtV rgsqrtv(m, col);
        const Real *const dens = Val(DENS, n), *const flx = Val(FLX_hydro, n);
        MeshField3D* const out[3] = {&MOMX_t, &MOMY_t, &MOMZ_t};
        const MeshField3D* const in[3] = {&MOMX, &MOMY, &MOMZ};
        for (int c = 0; c < 3; ++c) {
            Real* const mom_t = Val(*out[c], n);
            const Real* const mom = Val(*in[c], n);
            utility::ParallelFor(np, m.Ne, [=](size_t p, size_t ke) {
                const size_t h = p % nh, v = p / nh;
                Real t = 0.0;
                for (size_t k = 0; k < nv; ++k) {
                    const size_t ik = h + nh * k + np * ke;
                    t += dmat[v + nv * k] * (flx[ik] * mom[ik] / dens[ik]);
                }
                t *= escale(p, ke, 2, 2);
                for (size_t f = 0; f < 2; ++f) {
                    const size_t fp = fp_btm + h + nh * f, im = col.Inner(h, f, ke), ip = col.Outer(h, f, ke);
                    const Real nz = normal(fp, ke, 2), vM = flx[im] * nz / dens[im], vP = flx[ip] * nz / dens[ip];
                    const Real alpha = nz * nz * std::max(std::abs(vM), std::abs(vP));
                    t += lift[v + nv * f] * fscale(fp, ke) * 0.5 *
                         (mom[ip] * vP - mom[im] * vM - alpha * (mom[ip] - mom[im]));
                }
                mom_t[p + np * ke] = -t * rgsqrtv(p, ke);
            });
        }
    }
    utility::Fence();
}

}  // namespace cloud
}  // namespace FElib
