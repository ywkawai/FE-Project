#include "scale_atm_dyn_dgm_globalnonhydro3d_rhot.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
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
        if (&f->Mesh() != m)
            throw std::invalid_argument(std::string(who) + ": the fields are on different local meshes");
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

void GetEbndFluxGlobal(utility::DeviceView<Real, 3> del_flux, const LocalMeshField3D& DDENS,
                       const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY, const LocalMeshField3D& MOMZ,
                       const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES, const LocalMeshField3D& DENS_hyd,
                       const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd, bool hevi)
{
    CheckFields("nonhydro3d::GetEbndFluxGlobal",
                {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DPRES, &DENS_hyd, &PRES_hyd, &THERM_hyd});
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    const auto m = lc.DeviceData();
    const auto& elem = lc.RefElem3D();
    const std::size_t nfptot = static_cast<std::size_t>(elem.NfpTot()), ne = m.Ne;
    const std::size_t nfp_hface = static_cast<std::size_t>(elem.Nfp_h() * elem.Nfaces_h());
    if (del_flux.extent(0) != nfptot || del_flux.extent(1) != static_cast<std::size_t>(kPrgVarNum) ||
        del_flux.extent(2) != ne) {
        throw std::invalid_argument("nonhydro3d::GetEbndFluxGlobal: del_flux must be (NfpTot, 5, Ne)");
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
    const auto h2d = elem.DeviceData().IndexH2Dto3D_bnd;
    const Real gamm = common::Const().CPdry / common::Const().CVdry;

    // The lateral faces (nz = 0) and the top/bottom faces (nx = ny = 0) are separate loops, as
    // in GetEbndFlux. G^ij and sqrt(G_H) are those of the own element on both sides.
    // The lateral faces are the same in HEVE and HEVI.
    utility::ParallelFor(nfp_hface, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t ip = static_cast<std::size_t>(m.VMapP(fp, ke));
        const std::size_t ij = static_cast<std::size_t>(h2d(fp)), ke2d = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const Real g11 = m.GIJ(ij, ke2d, 0, 0), g12 = m.GIJ(ij, ke2d, 0, 1), g22 = m.GIJ(ij, ke2d, 1, 1);
        const Real nx = m.normal_fn(fp, ke, 0), ny = m.normal_fn(fp, ke, 1);
        const Real gsM = gsqrt[im], gsP = gsqrt[ip];
        const Real rdensM = 1.0 / (ddens[im] + dens_hyd[im]);
        const Real rdensP = 1.0 / (ddens[ip] + dens_hyd[ip]);
        const Real mnM = momx[im] * nx + momy[im] * ny;
        const Real mnP = momx[ip] * nx + momy[ip] * ny;
        const Real velM = mnM * rdensM, velP = mnP * rdensP;
        const Real a = (std::abs(g11 * nx) + std::abs(g22 * ny)) * gamm;
        const Real alpha = std::max(std::sqrt(a * (pres_hyd[im] + dpres[im]) * rdensM) + std::abs(velM),
                                    std::sqrt(a * (pres_hyd[ip] + dpres[ip]) * rdensP) + std::abs(velP));
        const Real hf = 0.5 * m.Fscale(fp, ke);
        const Real dgdp = gsP * dpres[ip] - gsM * dpres[im];

        del_flux(fp, kPrgVarDDENS, ke) = hf * (gsP * mnP - gsM * mnM - alpha * (gsP * ddens[ip] - gsM * ddens[im]));
        del_flux(fp, kPrgVarDRHOT, ke) =
            hf * (gsP * (therm_hyd[ip] + drhot[ip]) * velP - gsM * (therm_hyd[im] + drhot[im]) * velM -
                  alpha * (gsP * drhot[ip] - gsM * drhot[im]));
        del_flux(fp, kPrgVarMOMZ, ke) =
            hf * (gsP * momz[ip] * velP - gsM * momz[im] * velM - alpha * (gsP * momz[ip] - gsM * momz[im]));
        del_flux(fp, kPrgVarMOMX, ke) =
            hf * (gsP * momx[ip] * velP - gsM * momx[im] * velM + (g11 * nx + g12 * ny) * dgdp -
                  alpha * (gsP * momx[ip] - gsM * momx[im]));
        del_flux(fp, kPrgVarMOMY, ke) =
            hf * (gsP * momy[ip] * velP - gsM * momy[im] * velM + (g12 * nx + g22 * ny) * dgdp -
                  alpha * (gsP * momy[ip] - gsM * momy[im]));
    });

    // The top and bottom faces. HEVI: the fluxes of DDENS and DRHOT, the vertical pressure
    // gradient and the penalty terms are in the implicit part.
    const auto vertical = [=](std::size_t fp, std::size_t ke, auto is_hevi) {
        const std::size_t im = static_cast<std::size_t>(m.VMapM(fp, ke));
        const std::size_t ip = static_cast<std::size_t>(m.VMapP(fp, ke));
        const std::size_t ij = static_cast<std::size_t>(h2d(fp)), ke2d = static_cast<std::size_t>(m.EMap3Dto2D(ke));
        const Real g11 = m.GIJ(ij, ke2d, 0, 0), g12 = m.GIJ(ij, ke2d, 0, 1), g22 = m.GIJ(ij, ke2d, 1, 1);
        const Real gsqrth = m.GsqrtH(ij, ke2d), nz = m.normal_fn(fp, ke, 2);
        const Real gsM = gsqrt[im], gsP = gsqrt[ip];
        const Real rgvM = gsqrth / gsM, rgvP = gsqrth / gsP;  // 1 / GsqrtV
        const Real g13M = g13[im], g13P = g13[ip], g23M = g23[im], g23P = g23[ip];
        const Real gxzM = g11 * g13M + g12 * g23M, gxzP = g11 * g13P + g12 * g23P;
        const Real gyzM = g12 * g13M + g22 * g23M, gyzP = g12 * g13P + g22 * g23P;
        const Real rdensM = 1.0 / (ddens[im] + dens_hyd[im]);
        const Real rdensP = 1.0 / (ddens[ip] + dens_hyd[ip]);
        // contravariant vertical mass flux times nz
        const Real mnM = (momz[im] * rgvM + g13M * momx[im] + g23M * momy[im]) * nz;
        const Real mnP = (momz[ip] * rgvP + g13P * momx[ip] + g23P * momy[ip]) * nz;
        const Real velM = mnM * rdensM, velP = mnP * rdensP;
        const Real hf = 0.5 * m.Fscale(fp, ke);
        const Real pM = nz * gsM * dpres[im], pP = nz * gsP * dpres[ip];

        const Real fz = gsP * momz[ip] * velP - gsM * momz[im] * velM;
        const Real fx = gsP * momx[ip] * velP - gsM * momx[im] * velM + (gxzP * pP - gxzM * pM);
        const Real fy = gsP * momy[ip] * velP - gsM * momy[im] * velM + (gyzP * pP - gyzM * pM);
        if constexpr (decltype(is_hevi)::value) {
            del_flux(fp, kPrgVarDDENS, ke) = 0.0;
            del_flux(fp, kPrgVarDRHOT, ke) = 0.0;
            del_flux(fp, kPrgVarMOMZ, ke) = hf * fz;
            del_flux(fp, kPrgVarMOMX, ke) = hf * fx;
            del_flux(fp, kPrgVarMOMY, ke) = hf * fy;
        } else {
            const Real gnnM = (rgvM * rgvM + g13M * gxzM + g23M * gyzM) * std::abs(nz);
            const Real gnnP = (rgvP * rgvP + g13P * gxzP + g23P * gyzP) * std::abs(nz);
            const Real alpha =
                std::max(std::sqrt(gnnM * gamm * (pres_hyd[im] + dpres[im]) * rdensM) + std::abs(velM),
                         std::sqrt(gnnP * gamm * (pres_hyd[ip] + dpres[ip]) * rdensP) + std::abs(velP));
            del_flux(fp, kPrgVarDDENS, ke) =
                hf * (gsP * mnP - gsM * mnM - alpha * (gsP * ddens[ip] - gsM * ddens[im]));
            del_flux(fp, kPrgVarDRHOT, ke) =
                hf * (gsP * (therm_hyd[ip] + drhot[ip]) * velP - gsM * (therm_hyd[im] + drhot[im]) * velM -
                      alpha * (gsP * drhot[ip] - gsM * drhot[im]));
            del_flux(fp, kPrgVarMOMZ, ke) =
                hf * (fz + (rgvP * pP - rgvM * pM) - alpha * (gsP * momz[ip] - gsM * momz[im]));
            del_flux(fp, kPrgVarMOMX, ke) = hf * (fx - alpha * (gsP * momx[ip] - gsM * momx[im]));
            del_flux(fp, kPrgVarMOMY, ke) = hf * (fy - alpha * (gsP * momy[ip] - gsM * momy[im]));
        }
    };
    const std::size_t nfp_vface = nfptot - nfp_hface;
    if (hevi) {
        utility::ParallelFor(nfp_vface, ne,
                             [=](std::size_t f, std::size_t ke) { vertical(nfp_hface + f, ke, std::true_type{}); });
    } else {
        utility::ParallelFor(nfp_vface, ne,
                             [=](std::size_t f, std::size_t ke) { vertical(nfp_hface + f, ke, std::false_type{}); });
    }
}

// ---------------------------------------------------------------------------

template <bool kHevi>
GlobalRhotTend<kHevi>::GlobalRhotTend(const mesh::MeshCubedSphereDom3D& mesh) : mesh_(&mesh)
{
    CheckFaceNormal(mesh);
    panel_coef_.reserve(static_cast<std::size_t>(mesh.LocalMeshNum()));
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const mesh::LocalMesh2D& lc2 = *mesh.LocalMesh(n).LcMesh2D();
        const auto pos = lc2.pos_en();  // (Np2D, Ne2D, 2)
        const std::size_t np2 = pos.extent(0), ne2 = pos.extent(1);
        const int panel = lc2.PanelID();
        panel_coef_.emplace_back(np2 * ne2 * 4);
        const auto c = panel_coef_.back().template HostView<3>(np2, ne2, std::size_t{4});
        for (std::size_t ke = 0; ke < ne2; ++ke) {
            for (std::size_t p = 0; p < np2; ++p) {
                const Real x = std::tan(pos(p, ke, 0)), y = std::tan(pos(p, ke, 1));
                const Real two_ov_del2 = 2.0 / (1.0 + x * x + y * y);
                c(p, ke, 0) = x;
                c(p, ke, 1) = y;
                c(p, ke, 2) = two_ov_del2;
                c(p, ke, 3) = two_ov_del2 * (panel < 4 ? y : (panel == 4 ? 1.0 : -1.0));
            }
        }
        panel_coef_.back().UpdateDevice();
    }
}

template <bool kHevi>
template <typename ElemOp>
void GlobalRhotTend<kHevi>::CalTend(
    const TendViews& dt, const LocalMeshField3D& DDENS, const LocalMeshField3D& MOMX, const LocalMeshField3D& MOMY,
    const LocalMeshField3D& MOMZ, const LocalMeshField3D& DRHOT, const LocalMeshField3D& DPRES,
    const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& THERM_hyd,
    const LocalMeshField2D& /*CORIOLIS*/, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot,
    const LocalMeshField3D& DPhydDx, const LocalMeshField3D& DPhydDy, const LocalMeshField3D& DENS_tp,
    const LocalMeshField3D& MOMX_tp, const LocalMeshField3D& MOMY_tp, const LocalMeshField3D& MOMZ_tp,
    const LocalMeshField3D& RHOT_tp, const LocalMeshField3D& RHOH_p, const ElemOp& op)
{
    constexpr const char* kWho = kHevi ? "nonhydro3d::GlobalRhotHevi::CalTend" : "nonhydro3d::GlobalRhotHeve::CalTend";
    CheckFields(kWho, {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DPRES, &DENS_hyd, &PRES_hyd, &THERM_hyd, &Rtot, &CPtot,
                       &DPhydDx, &DPhydDy, &DENS_tp, &MOMX_tp, &MOMY_tp, &MOMZ_tp, &RHOT_tp, &RHOH_p});
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    const int id = lc.LcdomID();
    if (id < 0 || id >= mesh_->LocalMeshNum() || &mesh_->LocalMesh(id) != &lc) {
        throw std::invalid_argument(std::string(kWho) + ": the fields are not on the mesh of the constructor");
    }
    const auto m = lc.DeviceData();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem3D().Np());
    const std::size_t np2 = static_cast<std::size_t>(lc.RefElem3D().Nfp_v());
    const std::size_t nfptot = static_cast<std::size_t>(lc.RefElem3D().NfpTot());
    const std::size_t ne = m.Ne;
    const auto o = op.DeviceOp();
    if (o.Np() != np || o.NfpTot() != nfptot) {
        throw std::invalid_argument(std::string(kWho) + ": the element operator does not match the element");
    }
    for (const auto* v : {&dt.DENS_dt, &dt.MOMX_dt, &dt.MOMY_dt, &dt.MOMZ_dt, &dt.RHOT_dt}) {
        if (v->extent(0) != np || v->extent(1) < ne || (ne > 0 && v->data() == nullptr)) {
            throw std::invalid_argument(std::string(kWho) + ": a tendency array is not (Np, n >= Ne)");
        }
    }
    if (ne == 0) return;

    // FusedDiv uses the work array on the device only.
    constexpr bool kUseWork = utility::kHasDevice;
    const std::size_t nd = nfptot * kPrgVarNum * ne, nw = kUseWork ? np * 3 * kPrgVarNum * ne : 0;
    if (del_flux_.size() < nd) del_flux_ = utility::DualArray<Real>(nd);
    if (work_.size() < nw) work_ = utility::DualArray<Real>(nw);
    const auto del_flux = del_flux_.template DeviceView<3>(nfptot, static_cast<std::size_t>(kPrgVarNum), ne);
    const auto work = kUseWork
                          ? work_.template DeviceView<4>(np, std::size_t{3}, static_cast<std::size_t>(kPrgVarNum), ne)
                          : utility::DeviceView<Real, 4>();

    GetEbndFluxGlobal(del_flux, DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, kHevi);

    struct In {
        CV2 ddens, momx, momy, momz, drhot, dpres, dens_hyd, pres_hyd, therm_hyd, rtot, cptot, dphyddx, dphyddy;
        CV2 dens_tp, momx_tp, momy_tp, momz_tp, rhot_tp, rhoh_p;
        CV2 gsqrt, g13, g23, gsqrth, g11, g12, g22;
        CV2 x, y, two_ov_del2, cor;  // panel_coef_
        utility::DeviceView<const int, 1> emap;
        Real grav, ohm;
    };
    const Real* const pc = panel_coef_[static_cast<std::size_t>(id)].DeviceData();
    const std::size_t n2 = np2 * m.Ne2D;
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
                CV2(&m.GIJ(0, 0, 0, 0), np2, m.Ne2D),
                CV2(&m.GIJ(0, 0, 0, 1), np2, m.Ne2D),
                CV2(&m.GIJ(0, 0, 1, 1), np2, m.Ne2D),
                CV2(pc, np2, m.Ne2D),
                CV2(pc + n2, np2, m.Ne2D),
                CV2(pc + n2 * 2, np2, m.Ne2D),
                CV2(pc + n2 * 3, np2, m.Ne2D),
                m.EMap3Dto2D,
                common::Const().GRAV,
                common::Const().OHM};
    const utility::DeviceView<Real, 2> dens_dt = dt.DENS_dt, momx_dt = dt.MOMX_dt, momy_dt = dt.MOMY_dt,
                                       momz_dt = dt.MOMZ_dt, rhot_dt = dt.RHOT_dt;

    // The fluxes at a node (Fortran cal_tend: Flux(p,1:3,VID)). HEVI: the vertical fluxes of
    // DDENS and DRHOT, and the vertical pressure gradient are in the implicit part.
    const auto flux = [=](const auto&, const element::NodeIndex& nd, Real(&F)[3][kPrgVarNum]) {
        const std::size_t n = nd.n, ke = nd.ke;
        const std::size_t ke2d = static_cast<std::size_t>(in.emap(ke));
        const Real g = in.gsqrt(n, ke);
        const Real rgsqrtv = in.gsqrth(nd.ij, ke2d) / g;  // 1 / GsqrtV, GsqrtV = Gsqrt / GsqrtH
        const Real rdens = 1.0 / (in.ddens(n, ke) + in.dens_hyd(n, ke));
        const Real momx = in.momx(n, ke), momy = in.momy(n, ke), momz = in.momz(n, ke);
        const Real g13 = in.g13(n, ke), g23 = in.g23(n, ke);
        const Real g11 = in.g11(nd.ij, ke2d), g12 = in.g12(nd.ij, ke2d), g22 = in.g22(nd.ij, ke2d);

        const Real mx = g * momx, my = g * momy;
        const Real mz = g * (momz * rgsqrtv + g13 * momx + g23 * momy);
        F[0][kPrgVarDDENS] = mx;
        F[1][kPrgVarDDENS] = my;
        F[2][kPrgVarDDENS] = kHevi ? 0.0 : mz;

        const Real pt = (in.therm_hyd(n, ke) + in.drhot(n, ke)) * rdens;
        F[0][kPrgVarDRHOT] = mx * pt;
        F[1][kPrgVarDRHOT] = my * pt;
        F[2][kPrgVarDRHOT] = kHevi ? 0.0 : mz * pt;

        const Real gdpres = g * in.dpres(n, ke);
        const Real w = momz * rdens;
        F[0][kPrgVarMOMZ] = mx * w;
        F[1][kPrgVarMOMZ] = my * w;
        F[2][kPrgVarMOMZ] = kHevi ? mz * w : mz * w + gdpres * rgsqrtv;

        const Real u = momx * rdens;
        F[0][kPrgVarMOMX] = mx * u + g11 * gdpres;
        F[1][kPrgVarMOMX] = my * u + g12 * gdpres;
        F[2][kPrgVarMOMX] = mz * u + gdpres * (g11 * g13 + g12 * g23);

        const Real v = momy * rdens;
        F[0][kPrgVarMOMY] = mx * v + g12 * gdpres;
        F[1][kPrgVarMOMY] = my * v + g22 * gdpres;
        F[2][kPrgVarMOMY] = mz * v + gdpres * (g12 * g13 + g22 * g23);
    };

    // The vertically filtered DDENS for the buoyancy of HEVE: see RhotHeve::CalTend.
    constexpr bool kDrhoArray =
        !kHevi && !utility::kHasDevice && std::is_same_v<ElemOp, element::ElementOperationGeneral>;
    if (kDrhoArray && drho_.size() < np * ne) drho_ = utility::DualArray<Real>(np * ne);
    const utility::DeviceView<Real, 2> drho_all(drho_.DeviceView().data(), np, kDrhoArray ? ne : 0);
    if constexpr (kDrhoArray) element::ApplyVFilterPM1(o, CV2(in.ddens.data(), np, ne), drho_all);

    // The tendencies at a node; div = (E11 Dx Fx + E22 Dy Fy + E33 Dz Fz + Lift del_flux) / Gsqrt.
    const auto tend = [=](const auto& op_, const element::NodeIndex& nd, const Real(&div)[kPrgVarNum]) {
        const std::size_t n = nd.n, ke = nd.ke, ij = nd.ij;
        const std::size_t ke2d = static_cast<std::size_t>(in.emap(ke));
        Real buoy = 0.0;
        if constexpr (kDrhoArray) {
            buoy = in.grav * drho_all(n, ke);
        } else if constexpr (!kHevi) {
            const Real* dd = &in.ddens(0, ke);
            buoy = in.grav * op_.VFilterPM1([&](std::size_t q) { return dd[q]; }, ij % op_.nh, ij / op_.nh, nd.k);
        }
        const Real drhot = in.drhot(n, ke);

        dens_dt(n, ke) = -div[kPrgVarDDENS] + in.dens_tp(n, ke);
        // RHOT_tp + RHOH_p / (CPtot * EXNER), EXNER = PRES / (Rtot * RHOT)
        rhot_dt(n, ke) = -div[kPrgVarDRHOT] + in.rhot_tp(n, ke) +
                         in.rhoh_p(n, ke) * in.rtot(n, ke) * (in.therm_hyd(n, ke) + drhot) /
                             (in.cptot(n, ke) * (in.pres_hyd(n, ke) + in.dpres(n, ke)));
        momz_dt(n, ke) = -div[kPrgVarMOMZ] - buoy + in.momz_tp(n, ke);

        // The metric terms of the cubed sphere and the Coriolis force
        const Real x = in.x(ij, ke2d), y = in.y(ij, ke2d);
        const Real t2 = in.two_ov_del2(ij, ke2d), f = in.ohm * in.cor(ij, ke2d);
        const Real xy = x * y, x2 = 1.0 + x * x, y2 = 1.0 + y * y;
        const Real momx = in.momx(n, ke), momy = in.momy(n, ke);
        const Real rdens = 1.0 / (in.ddens(n, ke) + in.dens_hyd(n, ke));
        const Real sx = y2 * momy - xy * momx, sy = xy * momy - x2 * momx;
        const Real srcx = sx * (t2 * y * momx * rdens + f);
        const Real srcy = sy * (f - t2 * x * momy * rdens);

        const Real g11 = in.g11(ij, ke2d), g12 = in.g12(ij, ke2d), g22 = in.g22(ij, ke2d);
        const Real px = in.dphyddx(n, ke), py = in.dphyddy(n, ke);
        momx_dt(n, ke) = -(g11 * px + g12 * py) + srcx - div[kPrgVarMOMX] + in.momx_tp(n, ke);
        momy_dt(n, ke) = -(g12 * px + g22 * py) + srcy - div[kPrgVarMOMY] + in.momy_tp(n, ke);
    };

    const element::DivMetric metric{EscaleDiag(m, np, 0), EscaleDiag(m, np, 1), EscaleDiag(m, np, 2),
                                    CV2(m.Gsqrt.data(), np, ne)};
    element::FusedDiv<kPrgVarNum>(o, ne, flux, del_flux, metric, tend, work);
    utility::Fence();
}

template class GlobalRhotTend<false>;
template class GlobalRhotTend<true>;

#define FELIB_INSTANTIATE_CALTEND(kHevi, ElemOp)                                                                    \
    template void GlobalRhotTend<kHevi>::CalTend<ElemOp>(                                                           \
        const TendViews&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,                \
        const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,         \
        const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField2D&, const LocalMeshField3D&,         \
        const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,         \
        const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,         \
        const LocalMeshField3D&, const ElemOp&);
FELIB_INSTANTIATE_CALTEND(false, element::ElementOperationTensorProd3D)
FELIB_INSTANTIATE_CALTEND(false, element::ElementOperationGeneral)
FELIB_INSTANTIATE_CALTEND(true, element::ElementOperationTensorProd3D)
FELIB_INSTANTIATE_CALTEND(true, element::ElementOperationGeneral)
#undef FELIB_INSTANTIATE_CALTEND

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
