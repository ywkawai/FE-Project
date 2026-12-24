#include "scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_localmesh_2d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

namespace {

using data::LocalMeshFieldType;
using CV2 = utility::DeviceView<const Real, 2>;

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

CV2 Val(const LocalMeshField3D& f) { return f.DeviceData().val; }

//! The (d, d) component of Escale (Np, Ne, 3, 3) as an (Np, Ne) view.
CV2 EscaleDiag(const mesh::LocalMesh3DData<utility::DeviceSpace>& m, std::size_t np, std::size_t d)
{
    return CV2(&m.Escale(0, 0, d, d), np, m.Ne);
}

}  // namespace

// ---------------------------------------------------------------------------

void CheckFaceNormal(const mesh::LocalMesh3D& lmesh)
{
    constexpr Real kRelTol = 1.0e-10;
    const auto& elem = lmesh.RefElem3D();
    const std::size_t nfptot = static_cast<std::size_t>(elem.NfpTot());
    const std::size_t nfp_hface = static_cast<std::size_t>(elem.Nfp_h() * elem.Nfaces_h());
    const auto n = lmesh.normal_fn();  // (NfpTot, Ne, 3)
    Real err = 0.0, nmax = 0.0;
    for (std::size_t ke = 0; ke < static_cast<std::size_t>(lmesh.Ne()); ++ke) {
        for (std::size_t fp = 0; fp < nfptot; ++fp) {
            for (std::size_t d = 0; d < 3; ++d) {
                const Real a = std::abs(n(fp, ke, d));
                nmax = std::max(nmax, a);
                const bool zero = (fp < nfp_hface) ? (d == 2) : (d < 2);
                if (zero) err = std::max(err, a);
            }
        }
    }
    if (err > kRelTol * nmax) {
        std::ostringstream s;
        s << "nonhydro3d::CheckFaceNormal: the normal vector at face nodes has a component that should be zero"
          << " (err=" << err << ", lcdomID=" << lmesh.LcdomID() << ")";
        throw std::runtime_error(s.str());
    }
}

void CheckFaceNormal(const mesh::MeshBase3D& mesh)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) CheckFaceNormal(mesh.LocalMesh(n));
}

// ---------------------------------------------------------------------------

void GetEbndFlux(utility::DeviceView<Real, 3> del_flux, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                 const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                 const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& THERM_hyd)
{
    CheckFields("nonhydro3d::GetEbndFlux",
                {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DPRES, &DENS_hyd, &PRES_hyd, &THERM_hyd});
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    const auto m = lc.DeviceData();
    const auto& elem = lc.RefElem3D();
    const std::size_t nfptot = static_cast<std::size_t>(elem.NfpTot()), ne = m.Ne;
    const std::size_t nfp_hface = static_cast<std::size_t>(elem.Nfp_h() * elem.Nfaces_h());
    if (del_flux.extent(0) != nfptot || del_flux.extent(1) != static_cast<std::size_t>(kPrgVarNum) ||
        del_flux.extent(2) != ne) {
        throw std::invalid_argument("nonhydro3d::GetEbndFlux: del_flux must be (NfpTot, 5, Ne)");
    }
    if (ne == 0) return;

    const Real* const ddens = Val(DDENS).data();
    const Real* const momx = Val(MOMX).data();
    const Real* const momy = Val(MOMY).data();
    const Real* const momz = Val(MOMZ).data();
    const Real* const drhot = Val(DRHOT).data();
    const Real* const dpres = Val(DPRES).data();
    const Real* const dens_hyd = Val(DENS_hyd).data();
    const Real* const pres_hyd = Val(PRES_hyd).data();
    const Real* const therm_hyd = Val(THERM_hyd).data();
    const Real* const gsqrt = m.Gsqrt.data();
    const Real* const g13 = &m.GI3(0, 0, 0);
    const Real* const g23 = &m.GI3(0, 0, 1);
    const Real gamm = common::Const().CPdry / common::Const().CVdry;

    // Fortran calc_del_flux_elem_generalvc: the lateral faces (fp < nfp_hface; nz = 0) and
    // the top/bottom faces (nx = ny = 0) are handled separately, which removes the terms
    // multiplied by a zero normal component (CheckFaceNormal). sqrt(G_V) = sqrt(G) (regional).
    // They are two loops, as in Fortran, so that the host loops have no branch and are
    // vectorized (Lateral: std::true_type or std::false_type).
    const auto kernel = [=](std::size_t fp, std::size_t ke, auto lateral) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t ip = static_cast<std::size_t>(m.VMapP(fp, ke));
        const Real gsM = gsqrt[im], gsP = gsqrt[ip];
        const Real rdensM = 1.0 / (ddens[im] + dens_hyd[im]);
        const Real rdensP = 1.0 / (ddens[ip] + dens_hyd[ip]);
        const Real momxM = momx[im], momxP = momx[ip];
        const Real momyM = momy[im], momyP = momy[ip];
        const Real momzM = momz[im], momzP = momz[ip];
        const Real dpM = dpres[im], dpP = dpres[ip];
        const Real hf = 0.5 * m.Fscale(fp, ke);

        Real mnM, mnP, alpha, presM, presP;  // presX: the pressure terms of MOMZ, MOMX, MOMY below
        Real pzM = 0.0, pzP = 0.0, pxM = 0.0, pxP = 0.0, pyM = 0.0, pyP = 0.0;
        if constexpr (decltype(lateral)::value) {
            const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1);
            mnM = momxM * nx + momyM * ny;
            mnP = momxP * nx + momyP * ny;
            const Real a = (std::abs(nx) + std::abs(ny)) * gamm;
            presM = std::sqrt(a * (pres_hyd[im] + dpM) * rdensM);
            presP = std::sqrt(a * (pres_hyd[ip] + dpP) * rdensP);
            pxM = nx * gsM * dpM;
            pxP = nx * gsP * dpP;
            pyM = ny * gsM * dpM;
            pyP = ny * gsP * dpP;
        } else {
            const Real nz = m.normal_fn(fp, ke, 2);
            const Real rgsM = 1.0 / gsM, rgsP = 1.0 / gsP;
            const Real g13M = g13[im], g13P = g13[ip], g23M = g23[im], g23P = g23[ip];
            // contravariant vertical mass flux times nz
            mnM = (momzM * rgsM + g13M * momxM + g23M * momyM) * nz;
            mnP = (momzP * rgsP + g13P * momxP + g23P * momyP) * nz;
            presM = std::sqrt((rgsM * rgsM + g13M * g13M + g23M * g23M) * std::abs(nz) * gamm *
                              (pres_hyd[im] + dpM) * rdensM);
            presP = std::sqrt((rgsP * rgsP + g13P * g13P + g23P * g23P) * std::abs(nz) * gamm *
                              (pres_hyd[ip] + dpP) * rdensP);
            pzM = nz * dpM;
            pzP = nz * dpP;
            pxM = nz * g13M * gsM * dpM;
            pxP = nz * g13P * gsP * dpP;
            pyM = nz * g23M * gsM * dpM;
            pyP = nz * g23P * gsP * dpP;
        }
        const Real velM = mnM * rdensM, velP = mnP * rdensP;
        alpha = std::max(presM + std::abs(velM), presP + std::abs(velP));

        del_flux(fp, kPrgVarDDENS, ke) = hf * (gsP * mnP - gsM * mnM - alpha * (gsP * ddens[ip] - gsM * ddens[im]));
        del_flux(fp, kPrgVarDRHOT, ke) =
            hf * (gsP * (therm_hyd[ip] + drhot[ip]) * velP - gsM * (therm_hyd[im] + drhot[im]) * velM -
                  alpha * (gsP * drhot[ip] - gsM * drhot[im]));
        del_flux(fp, kPrgVarMOMZ, ke) =
            hf * (gsP * momzP * velP - gsM * momzM * velM + (pzP - pzM) - alpha * (gsP * momzP - gsM * momzM));
        del_flux(fp, kPrgVarMOMX, ke) =
            hf * (gsP * momxP * velP - gsM * momxM * velM + (pxP - pxM) - alpha * (gsP * momxP - gsM * momxM));
        del_flux(fp, kPrgVarMOMY, ke) =
            hf * (gsP * momyP * velP - gsM * momyM * velM + (pyP - pyM) - alpha * (gsP * momyP - gsM * momyM));
    };
    utility::ParallelFor(nfp_hface, ne, [=](std::size_t fp, std::size_t ke) { kernel(fp, ke, std::true_type{}); });
    utility::ParallelFor(nfptot - nfp_hface, ne,
                         [=](std::size_t f, std::size_t ke) { kernel(nfp_hface + f, ke, std::false_type{}); });
}

// ---------------------------------------------------------------------------

RhotHeve::RhotHeve(const mesh::MeshBase3D& mesh) { CheckFaceNormal(mesh); }

void RhotHeve::Reserve(std::size_t np, std::size_t nfptot, std::size_t ne, bool use_work)
{
    const std::size_t nd = nfptot * kPrgVarNum * ne;
    if (del_flux_.size() < nd) del_flux_ = utility::DualArray<Real>(nd);
    const std::size_t nw = use_work ? np * 3 * kPrgVarNum * ne : 0;
    if (work_.size() < nw) work_ = utility::DualArray<Real>(nw);
}

template <typename ElemOp>
void RhotHeve::CalTend(LocalMeshField3D& DENS_dt, LocalMeshField3D& MOMX_dt, LocalMeshField3D& MOMY_dt,
                       LocalMeshField3D& MOMZ_dt, LocalMeshField3D& RHOT_dt, const LocalMeshField3D& DDENS,
                       const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                       const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES,
                       const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                       const LocalMeshField3D& THERM_hyd, const LocalMeshField2D& CORIOLIS,
                       const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot, const LocalMeshField3D& DPhydDx,
                       const LocalMeshField3D& DPhydDy, const LocalMeshField3D& DENS_tp,
                       const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp,
                       const LocalMeshField3D& MOMZ_tp, const LocalMeshField3D& RHOT_tp,
                       const LocalMeshField3D& RHOH_p, const ElemOp& op)
{
    CheckFields("nonhydro3d::RhotHeve::CalTend", {&DDENS, &DENS_dt, &MOMX_dt, &MOMY_dt, &MOMZ_dt, &RHOT_dt});
    const TendViews dt{DENS_dt.DeviceData().val, MOMX_dt.DeviceData().val, MOMY_dt.DeviceData().val,
                       MOMZ_dt.DeviceData().val, RHOT_dt.DeviceData().val};
    CalTend(dt, DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, CORIOLIS, Rtot, CPtot, DPhydDx,
            DPhydDy, DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, op);
}

template <typename ElemOp>
void RhotHeve::CalTend(const TendViews& dt, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX,
                       const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT,
                       const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd,
                       const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd,
                       const LocalMeshField2D& CORIOLIS, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot,
                       const LocalMeshField3D& DPhydDx, const LocalMeshField3D& DPhydDy,
                       const LocalMeshField3D& DENS_tp, const LocalMeshField3D& MOMX_tp,
                       const LocalMeshField3D& MOMY_tp, const LocalMeshField3D& MOMZ_tp,
                       const LocalMeshField3D& RHOT_tp, const LocalMeshField3D& RHOH_p, const ElemOp& op)
{
    CheckFields("nonhydro3d::RhotHeve::CalTend",
                {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DPRES, &DENS_hyd, &PRES_hyd, &THERM_hyd, &Rtot, &CPtot,
                 &DPhydDx, &DPhydDy, &DENS_tp, &MOMX_tp, &MOMY_tp, &MOMZ_tp, &RHOT_tp, &RHOH_p});
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    if (lc.LcMesh2D() == nullptr || &CORIOLIS.Mesh() != lc.LcMesh2D() ||
        CORIOLIS.DataType() != LocalMeshFieldType::kNodesVal) {
        throw std::invalid_argument("nonhydro3d::RhotHeve::CalTend: CORIOLIS must be a kNodesVal field on LcMesh2D()");
    }
    const auto m = lc.DeviceData();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem3D().Np());
    const std::size_t nfptot = static_cast<std::size_t>(lc.RefElem3D().NfpTot());
    const std::size_t ne = m.Ne;
    const auto o = op.DeviceOp();
    if (o.Np() != np || o.NfpTot() != nfptot) {
        throw std::invalid_argument("nonhydro3d::RhotHeve::CalTend: the element operator does not match the element");
    }
    for (const auto* v : {&dt.DENS_dt, &dt.MOMX_dt, &dt.MOMY_dt, &dt.MOMZ_dt, &dt.RHOT_dt}) {
        if (v->extent(0) != np || v->extent(1) < ne || (ne > 0 && v->data() == nullptr)) {
            throw std::invalid_argument("nonhydro3d::RhotHeve::CalTend: a tendency array is not (Np, n >= Ne)");
        }
    }
    if (ne == 0) return;

    // FusedDiv uses the work array on the device only.
    constexpr bool kUseWork = utility::kHasDevice;
    Reserve(np, nfptot, ne, kUseWork);
    const auto del_flux = del_flux_.DeviceView<3>(nfptot, static_cast<std::size_t>(kPrgVarNum), ne);
    const auto work = kUseWork ? work_.DeviceView<4>(np, std::size_t{3}, static_cast<std::size_t>(kPrgVarNum), ne)
                               : utility::DeviceView<Real, 4>();

    GetEbndFlux(del_flux, DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd);

    struct In {
        CV2 ddens, momx, momy, momz, drhot, dpres, dens_hyd, pres_hyd, therm_hyd, rtot, cptot, dphyddx, dphyddy;
        CV2 dens_tp, momx_tp, momy_tp, momz_tp, rhot_tp, rhoh_p;
        CV2 gsqrt, g13, g23, gsqrth, coriolis;
        utility::DeviceView<const int, 1> emap;
        Real grav;
    };
    const In in{Val(DDENS),
                Val(MOMX),
                Val(MOMY),
                Val(MOMZ),
                Val(DRHOT),
                Val(DPRES),
                Val(DENS_hyd),
                Val(PRES_hyd),
                Val(THERM_hyd),
                Val(Rtot),
                Val(CPtot),
                Val(DPhydDx),
                Val(DPhydDy),
                Val(DENS_tp),
                Val(MOMX_tp),
                Val(MOMY_tp),
                Val(MOMZ_tp),
                Val(RHOT_tp),
                Val(RHOH_p),
                m.Gsqrt,
                CV2(&m.GI3(0, 0, 0), np, m.NeA),
                CV2(&m.GI3(0, 0, 1), np, m.NeA),
                m.GsqrtH,
                CORIOLIS.DeviceData().val,
                m.EMap3Dto2D,
                common::Const().GRAV};
    const utility::DeviceView<Real, 2> dens_dt = dt.DENS_dt, momx_dt = dt.MOMX_dt, momy_dt = dt.MOMY_dt,
                                       momz_dt = dt.MOMZ_dt, rhot_dt = dt.RHOT_dt;

    // The fluxes at a node (Fortran cal_tend: Flux(p,1:3,VID)).
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][kPrgVarNum]) {
        const std::size_t n = nd.n, ke = nd.ke;
        const std::size_t ke2d = static_cast<std::size_t>(in.emap(ke));
        const Real g = in.gsqrt(n, ke);
        const Real rgsqrtv = in.gsqrth(nd.ij, ke2d) / g;  // 1 / GsqrtV, GsqrtV = Gsqrt / GsqrtH
        const Real rdens = 1.0 / (in.ddens(n, ke) + in.dens_hyd(n, ke));
        const Real momx = in.momx(n, ke), momy = in.momy(n, ke), momz = in.momz(n, ke);
        const Real g13 = in.g13(n, ke), g23 = in.g23(n, ke);

        const Real mx = g * momx, my = g * momy;
        const Real mz = g * (momz * rgsqrtv + g13 * momx + g23 * momy);
        F[0][kPrgVarDDENS] = mx;
        F[1][kPrgVarDDENS] = my;
        F[2][kPrgVarDDENS] = mz;

        const Real pt = (in.therm_hyd(n, ke) + in.drhot(n, ke)) * rdens;
        F[0][kPrgVarDRHOT] = mx * pt;
        F[1][kPrgVarDRHOT] = my * pt;
        F[2][kPrgVarDRHOT] = mz * pt;

        const Real gdpres = g * in.dpres(n, ke);
        const Real w = momz * rdens;
        F[0][kPrgVarMOMZ] = mx * w;
        F[1][kPrgVarMOMZ] = my * w;
        F[2][kPrgVarMOMZ] = mz * w + gdpres * rgsqrtv;

        const Real u = momx * rdens;
        F[0][kPrgVarMOMX] = mx * u + gdpres;
        F[1][kPrgVarMOMX] = my * u;
        F[2][kPrgVarMOMX] = mz * u + gdpres * g13;

        const Real v = momy * rdens;
        F[0][kPrgVarMOMY] = mx * v;
        F[1][kPrgVarMOMY] = my * v + gdpres;
        F[2][kPrgVarMOMY] = mz * v + gdpres * g23;
    };

    // The vertically filtered DDENS. With the general operator (a dense matrix) on the host, it is
    // calculated here for whole elements, which is much faster than at each node in tend.
    constexpr bool kDrhoArray = !utility::kHasDevice && std::is_same_v<ElemOp, element::ElementOperationGeneral>;
    if (kDrhoArray && drho_.size() < np * ne) drho_ = utility::DualArray<Real>(np * ne);
    const utility::DeviceView<Real, 2> drho_all(drho_.DeviceView().data(), np, kDrhoArray ? ne : 0);
    if constexpr (kDrhoArray) element::ApplyVFilterPM1(o, CV2(in.ddens.data(), np, ne), drho_all);

    // The tendencies at a node; div = (E11 Dx Fx + E22 Dy Fy + E33 Dz Fz + Lift del_flux) / Gsqrt.
    const auto tend = [=](const auto& op_, const element::NodeIndex& nd, const Real(&div)[kPrgVarNum]) {
        const std::size_t n = nd.n, ke = nd.ke;
        const std::size_t ke2d = static_cast<std::size_t>(in.emap(ke));
        Real drho;
        if constexpr (kDrhoArray) {
            drho = drho_all(n, ke);
        } else {
            const Real* dd = &in.ddens(0, ke);
            drho = op_.VFilterPM1([&](std::size_t q) { return dd[q]; }, nd.ij % op_.nh, nd.ij / op_.nh, nd.k);
        }
        const Real drhot = in.drhot(n, ke);

        dens_dt(n, ke) = -div[kPrgVarDDENS] + in.dens_tp(n, ke);
        // RHOT_tp + RHOH_p / (CPtot * EXNER), EXNER = PRES / (Rtot * RHOT)
        rhot_dt(n, ke) = -div[kPrgVarDRHOT] + in.rhot_tp(n, ke) +
                         in.rhoh_p(n, ke) * in.rtot(n, ke) * (in.therm_hyd(n, ke) + drhot) /
                             (in.cptot(n, ke) * (in.pres_hyd(n, ke) + in.dpres(n, ke)));
        momz_dt(n, ke) = -div[kPrgVarMOMZ] - in.grav * drho + in.momz_tp(n, ke);

        const Real cor = in.coriolis(nd.ij, ke2d);
        momx_dt(n, ke) = -in.dphyddx(n, ke) + cor * in.momy(n, ke) - div[kPrgVarMOMX] + in.momx_tp(n, ke);
        momy_dt(n, ke) = -in.dphyddy(n, ke) - cor * in.momx(n, ke) - div[kPrgVarMOMY] + in.momy_tp(n, ke);
    };

    const element::DivMetric metric{EscaleDiag(m, np, 0), EscaleDiag(m, np, 1), EscaleDiag(m, np, 2),
                                    CV2(m.Gsqrt.data(), np, ne)};
    element::FusedDiv<kPrgVarNum>(o, ne, flux, del_flux, metric, tend, work);
    utility::Fence();
}

template void RhotHeve::CalTend<element::ElementOperationTensorProd3D>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ElementOperationTensorProd3D&);
template void RhotHeve::CalTend<element::ElementOperationGeneral>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ElementOperationGeneral&);
template void RhotHeve::CalTend<element::ElementOperationTensorProd3D>(
    const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const element::ElementOperationTensorProd3D&);
template void RhotHeve::CalTend<element::ElementOperationGeneral>(
    const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const LocalMeshField3D&, const element::ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
