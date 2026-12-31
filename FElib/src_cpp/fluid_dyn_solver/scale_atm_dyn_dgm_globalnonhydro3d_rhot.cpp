#include "scale_atm_dyn_dgm_globalnonhydro3d_rhot.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_numflux.hpp"
#include "mesh/scale_localmesh_2d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using std::size_t;

namespace {

//! The horizontal metric at a face node. It is that of the element itself (M) on both sides.
struct FaceMetric {
    Real G11, G12, G22, GsqrtH;
};

//! One side of a lateral face (nz = 0).
inline FaceSide CalcLateralFaceSide(const NumFluxInput& in, int i, const FaceMetric& metric, Real nx, Real ny,
                                    Real gamm)
{
    const auto& [G11, G12, G22, GsqrtH] = metric;
    FaceSide s = CalcFaceSideCommon(in, i);
    s.mn = s.MOMX * nx + s.MOMY * ny;
    s.vel = s.mn * s.RDENS;
    s.cs2 = (std::abs(G11 * nx) + std::abs(G22 * ny)) * gamm * s.PRES * s.RDENS;
    s.presX = (G11 * nx + G12 * ny) * (s.Gsqrt * s.DPRES);
    s.presY = (G12 * nx + G22 * ny) * (s.Gsqrt * s.DPRES);
    s.presZ = 0.0;
    return s;
}

//! One side of a top or bottom face (nx = ny = 0). GsqrtV = Gsqrt / GsqrtH.
inline FaceSide CalcTopBottomFaceSide(const NumFluxInput& in, int i, const FaceMetric& metric, Real nz, Real gamm)
{
    const auto& [G11, G12, G22, GsqrtH] = metric;
    FaceSide s = CalcFaceSideCommon(in, i);
    const Real RGsqrtV = GsqrtH / s.Gsqrt, G13 = in.G13[i], G23 = in.G23[i];
    const Real Gxz = G11 * G13 + G12 * G23;
    const Real Gyz = G12 * G13 + G22 * G23;
    s.mn = (s.MOMZ * RGsqrtV + G13 * s.MOMX + G23 * s.MOMY) * nz;
    s.vel = s.mn * s.RDENS;
    s.cs2 = (RGsqrtV * RGsqrtV + G13 * Gxz + G23 * Gyz) * std::abs(nz) * gamm * s.PRES * s.RDENS;
    s.presX = Gxz * (nz * s.Gsqrt * s.DPRES);
    s.presY = Gyz * (nz * s.Gsqrt * s.DPRES);
    s.presZ = RGsqrtV * (nz * s.Gsqrt * s.DPRES);
    return s;
}

}  // namespace

template <bool kHevi>
void CalcDelFluxGlobal(utility::DeviceView<Real, 3> del_flux, const PrgFields& prg, const HydroFields& hyd,
                       const LocalMeshField3D& DPRES)
{
    const mesh::LocalMesh3D& mesh = prg.DDENS.Mesh();
    const auto& elem = mesh.RefElem3D();
    const auto lmesh = mesh.DeviceData();
    const int Ne = mesh.Ne();
    const int NfpTot = elem.NfpTot();
    const int Nfp_hface = elem.Nfp_h() * elem.Nfaces_h();

    const NumFluxInput in = GetNumFluxInput(prg, hyd, DPRES);
    const Real gamm = common::Const().CPdry / common::Const().CVdry;

    const auto IndexH2Dto3D_bnd = elem.DeviceData().IndexH2Dto3D_bnd;
    const auto face_metric = [=](size_t fp, size_t ke) {
        const int ij = IndexH2Dto3D_bnd(fp), ke2D = lmesh.EMap3Dto2D(ke);
        return FaceMetric{lmesh.GIJ(ij, ke2D, 0, 0), lmesh.GIJ(ij, ke2D, 0, 1), lmesh.GIJ(ij, ke2D, 1, 1),
                          lmesh.GsqrtH(ij, ke2D)};
    };

    // The lateral faces and the top/bottom faces are separate loops, as in CalcDelFlux.
    // The lateral faces are the same in HEVE and HEVI.
    utility::ParallelFor(Nfp_hface, Ne, [=](size_t fp, size_t ke) {
        const FaceMetric metric = face_metric(fp, ke);
        const Real nx = lmesh.normal_fn(fp, ke, 0), ny = lmesh.normal_fn(fp, ke, 1);
        const FaceSide M = CalcLateralFaceSide(in, lmesh.VMapM(fp, ke), metric, nx, ny, gamm);
        const FaceSide P = CalcLateralFaceSide(in, lmesh.VMapP(fp, ke), metric, nx, ny, gamm);
        CalcRusanovDelFlux(del_flux, fp, ke, M, P, lmesh.Fscale(fp, ke));
    });
    utility::ParallelFor(NfpTot - Nfp_hface, Ne, [=](size_t fp_v, size_t ke) {
        const size_t fp = Nfp_hface + fp_v;
        const FaceMetric metric = face_metric(fp, ke);
        const Real nz = lmesh.normal_fn(fp, ke, 2);
        const FaceSide M = CalcTopBottomFaceSide(in, lmesh.VMapM(fp, ke), metric, nz, gamm);
        const FaceSide P = CalcTopBottomFaceSide(in, lmesh.VMapP(fp, ke), metric, nz, gamm);
        if constexpr (kHevi) {
            CalcHeviTopBottomDelFlux(del_flux, fp, ke, M, P, lmesh.Fscale(fp, ke));
        } else {
            CalcRusanovDelFlux(del_flux, fp, ke, M, P, lmesh.Fscale(fp, ke));
        }
    });
}

template void CalcDelFluxGlobal<false>(utility::DeviceView<Real, 3>, const PrgFields&, const HydroFields&,
                                       const LocalMeshField3D&);
template void CalcDelFluxGlobal<true>(utility::DeviceView<Real, 3>, const PrgFields&, const HydroFields&,
                                      const LocalMeshField3D&);

// ---------------------------------------------------------------------------

template <bool kHevi>
GlobalRhotTend<kHevi>::GlobalRhotTend(const mesh::MeshCubedSphereDom3D& mesh) : mesh_(&mesh)
{
    CheckFaceNormal(mesh);
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const mesh::LocalMesh2D& lmesh2D = *mesh.LocalMesh(n).LcMesh2D();
        const auto pos_en = lmesh2D.pos_en();  // (Np2D, Ne2D, 2)
        const int Np2D = pos_en.extent(0), Ne2D = pos_en.extent(1);
        const int panelID = lmesh2D.PanelID();

        auto& array = panel_coef_.emplace_back(Np2D * Ne2D * 4);
        const auto coef = array.template HostView<3>(Np2D, Ne2D, 4);
        for (int ke2D = 0; ke2D < Ne2D; ++ke2D) {
            for (int p = 0; p < Np2D; ++p) {
                const Real X = std::tan(pos_en(p, ke2D, 0)), Y = std::tan(pos_en(p, ke2D, 1));
                const Real twoOVdel2 = 2.0 / (1.0 + X * X + Y * Y);
                coef(p, ke2D, 0) = X;
                coef(p, ke2D, 1) = Y;
                coef(p, ke2D, 2) = twoOVdel2;
                coef(p, ke2D, 3) = twoOVdel2 * (panelID < 4 ? Y : (panelID == 4 ? 1.0 : -1.0));
            }
        }
        array.UpdateDevice();
    }
}

template <bool kHevi>
template <typename ElemOp>
void GlobalRhotTend<kHevi>::CalTend(const TendViews& dt, const TendInput& input, const ElemOp& elem_op)
{
    const std::string caller = kHevi ? "nonhydro3d::GlobalRhotHevi::CalTend" : "nonhydro3d::GlobalRhotHeve::CalTend";
    const auto device_op = elem_op.DeviceOp();
    CheckTendArgs(caller, dt, input, device_op.Np(), device_op.NfpTot());

    const mesh::LocalMesh3D& mesh = input.prg.DDENS.Mesh();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();
    const int n = mesh.LcdomID();
    if (n < 0 || n >= mesh_->LocalMeshNum() || &mesh_->LocalMesh(n) != &mesh) {
        throw std::invalid_argument(caller + ": the fields are not on the mesh of the constructor");
    }

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(del_flux_, NfpTot, kPrgVarNum, Ne);
    CalcDelFluxGlobal<kHevi>(del_flux, input.prg, input.hyd, input.DPRES);

    // 2. The fluxes at a node: Flux[direction][variable]. In HEVI, the vertical fluxes of DDENS
    //    and DRHOT, and the vertical pressure gradient are in the implicit part.
    const TendInputViews in = GetTendInputViews(input);
    const auto GIJ = mesh.DeviceData().GIJ;  // (Np2D, Ne2D, 2, 2)
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][kPrgVarNum]) {
        const size_t p = node.n, ke = node.ke, ij = node.ij, ke2D = in.EMap3Dto2D(ke);
        const Real G11 = GIJ(ij, ke2D, 0, 0), G12 = GIJ(ij, ke2D, 0, 1), G22 = GIJ(ij, ke2D, 1, 1);
        const Real Gsqrt = in.Gsqrt(p, ke), G13 = in.G13(p, ke), G23 = in.G23(p, ke);
        const Real RGsqrtV = in.GsqrtH(ij, ke2D) / Gsqrt;  // GsqrtV = Gsqrt / GsqrtH
        const Real RDENS = 1.0 / (in.DDENS(p, ke) + in.DENS_hyd(p, ke));
        const Real MOMX = in.MOMX(p, ke), MOMY = in.MOMY(p, ke), MOMZ = in.MOMZ(p, ke);
        const Real GsqrtDPRES = Gsqrt * in.DPRES(p, ke);

        const Real FluxX = Gsqrt * MOMX;
        const Real FluxY = Gsqrt * MOMY;
        const Real FluxZ = Gsqrt * (MOMZ * RGsqrtV + G13 * MOMX + G23 * MOMY);
        Flux[0][kPrgVarDDENS] = FluxX;
        Flux[1][kPrgVarDDENS] = FluxY;
        Flux[2][kPrgVarDDENS] = kHevi ? 0.0 : FluxZ;

        const Real pt = (in.THERM_hyd(p, ke) + in.DRHOT(p, ke)) * RDENS;
        Flux[0][kPrgVarDRHOT] = FluxX * pt;
        Flux[1][kPrgVarDRHOT] = FluxY * pt;
        Flux[2][kPrgVarDRHOT] = kHevi ? 0.0 : FluxZ * pt;

        const Real w = MOMZ * RDENS;
        Flux[0][kPrgVarMOMZ] = FluxX * w;
        Flux[1][kPrgVarMOMZ] = FluxY * w;
        Flux[2][kPrgVarMOMZ] = kHevi ? FluxZ * w : FluxZ * w + GsqrtDPRES * RGsqrtV;

        const Real u = MOMX * RDENS;
        Flux[0][kPrgVarMOMX] = FluxX * u + G11 * GsqrtDPRES;
        Flux[1][kPrgVarMOMX] = FluxY * u + G12 * GsqrtDPRES;
        Flux[2][kPrgVarMOMX] = FluxZ * u + GsqrtDPRES * (G11 * G13 + G12 * G23);

        const Real v = MOMY * RDENS;
        Flux[0][kPrgVarMOMY] = FluxX * v + G12 * GsqrtDPRES;
        Flux[1][kPrgVarMOMY] = FluxY * v + G22 * GsqrtDPRES;
        Flux[2][kPrgVarMOMY] = FluxZ * v + GsqrtDPRES * (G12 * G13 + G22 * G23);
    };

    // 3. The tendencies at a node, from the divergence of the fluxes:
    //    DFlux = (E11 Dx FluxX + E22 Dy FluxY + E33 Dz FluxZ + Lift del_flux) / Gsqrt
    //    In HEVI, the buoyancy is in the implicit part.
    FilteredDDENS<ElemOp> filtered_DDENS;
    if (!kHevi) filtered_DDENS = FilteredDDENS<ElemOp>(device_op, in.DDENS, Ne, drho_);
    const utility::DeviceView<const Real, 3> panel_coef(panel_coef_[n].DeviceData(), GIJ.extent(0), GIJ.extent(1), 4);
    const Real Grav = common::Const().GRAV, OHM = common::Const().OHM;
    const auto tend = [=](const auto& op, const element::NodeIndex& node, const Real(&DFlux)[kPrgVarNum]) {
        const size_t p = node.n, ke = node.ke, ij = node.ij, ke2D = in.EMap3Dto2D(ke);
        const Real drho = kHevi ? 0.0 : filtered_DDENS(op, node);

        dt.DENS_dt(p, ke) = -DFlux[kPrgVarDDENS] + in.DENS_tp(p, ke);

        // RHOT_tp + RHOH_p / (CPtot * EXNER), where EXNER = PRES / (Rtot * RHOT)
        const Real RHOT = in.THERM_hyd(p, ke) + in.DRHOT(p, ke);
        const Real PRES = in.PRES_hyd(p, ke) + in.DPRES(p, ke);
        dt.RHOT_dt(p, ke) = -DFlux[kPrgVarDRHOT] + in.RHOT_tp(p, ke)
                            + in.RHOH_p(p, ke) * in.Rtot(p, ke) * RHOT / (in.CPtot(p, ke) * PRES);

        dt.MOMZ_dt(p, ke) = -DFlux[kPrgVarMOMZ] - Grav * drho + in.MOMZ_tp(p, ke);

        // The metric terms of the cubed sphere and the Coriolis force (see the header file)
        const Real X = panel_coef(ij, ke2D, 0), Y = panel_coef(ij, ke2D, 1), twoOVdel2 = panel_coef(ij, ke2D, 2);
        const Real cor = OHM * panel_coef(ij, ke2D, 3);
        const Real MOMX = in.MOMX(p, ke), MOMY = in.MOMY(p, ke);
        const Real RDENS = 1.0 / (in.DDENS(p, ke) + in.DENS_hyd(p, ke));
        const Real srcX = ((1.0 + Y * Y) * MOMY - X * Y * MOMX) * (twoOVdel2 * Y * MOMX * RDENS + cor);
        const Real srcY = (X * Y * MOMY - (1.0 + X * X) * MOMX) * (cor - twoOVdel2 * X * MOMY * RDENS);

        const Real G11 = GIJ(ij, ke2D, 0, 0), G12 = GIJ(ij, ke2D, 0, 1), G22 = GIJ(ij, ke2D, 1, 1);
        const Real DPhydDx = in.DPhydDx(p, ke), DPhydDy = in.DPhydDy(p, ke);
        dt.MOMX_dt(p, ke) = -(G11 * DPhydDx + G12 * DPhydDy) + srcX - DFlux[kPrgVarMOMX] + in.MOMX_tp(p, ke);
        dt.MOMY_dt(p, ke) = -(G12 * DPhydDx + G22 * DPhydDy) + srcY - DFlux[kPrgVarMOMY] + in.MOMY_tp(p, ke);
    };

    // Calculate them at all nodes. Only the GPU needs the array of the fluxes.
    utility::DeviceView<Real, 4> flux_work;
    if (utility::kHasDevice) flux_work = ReserveView<4>(flux_work_, Np, 3, kPrgVarNum, Ne);
    element::FusedDiv<kPrgVarNum>(device_op, Ne, flux, del_flux, GetDivMetric(mesh.DeviceData()), tend, flux_work);
    utility::Fence();
}

template class GlobalRhotTend<false>;
template class GlobalRhotTend<true>;

using element::ElementOperationGeneral;
using element::ElementOperationTensorProd3D;
template void GlobalRhotTend<false>::CalTend(const TendViews&, const TendInput&, const ElementOperationTensorProd3D&);
template void GlobalRhotTend<false>::CalTend(const TendViews&, const TendInput&, const ElementOperationGeneral&);
template void GlobalRhotTend<true>::CalTend(const TendViews&, const TendInput&, const ElementOperationTensorProd3D&);
template void GlobalRhotTend<true>::CalTend(const TendViews&, const TendInput&, const ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
