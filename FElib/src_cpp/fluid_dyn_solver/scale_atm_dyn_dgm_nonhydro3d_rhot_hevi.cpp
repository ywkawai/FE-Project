#include "scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.hpp"

#include <cmath>
#include <stdexcept>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

// The explicit part. The implicit part (CalVi, Release) is in
// scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_vi.cpp.

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using std::size_t;

RhotHevi::RhotHevi(const mesh::MeshBase3D& mesh, bool reuse_lu) : store_(mesh.LocalMeshNum()), reuse_lu_(reuse_lu)
{
    CheckFaceNormal(mesh);
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const mesh::LocalMesh3D& lmesh = mesh.LocalMesh(n);
        const auto& elem = lmesh.RefElem3D();
        const auto normal_fn = lmesh.normal_fn();
        const int fp_bottom = elem.Nfp_h() * elem.Nfaces_h(), fp_top = fp_bottom + elem.Nfp_v();
        for (int ke = 0; ke < lmesh.Ne(); ++ke) {
            for (int fp = fp_bottom; fp < elem.NfpTot(); ++fp) {
                const Real nz = fp < fp_top ? -1.0 : 1.0;
                if (std::abs(normal_fn(fp, ke, 2) - nz) > 1.0e-14) {
                    throw std::runtime_error(
                        "nonhydro3d::RhotHevi: the normal vector of a vertical face is not (0, 0, +-1)");
                }
            }
        }
    }

    const auto& elem = mesh.LocalMesh(0).RefElem3D();
    const int Nv = elem.Nnode_v();
    if (Nv < 2 || Nv > 16) throw std::invalid_argument("nonhydro3d::RhotHevi: Nnode_v must be in 2..16");
    const element::ElementOperationTensorProd3D elem_op(elem);
    const auto host_op = elem_op.HostOp();
    Dz_.assign(host_op.Dv.data(), host_op.Dv.data() + Nv * Nv);
    LiftV_.assign(host_op.LiftV.data(), host_op.LiftV.data() + Nv * 2);
    VFilter_.assign(host_op.VFilter.data(), host_op.VFilter.data() + Nv * Nv);
}

template <typename ElemOp>
void RhotHevi::CalTend(const TendViews& dt, const TendInput& input, const ElemOp& elem_op)
{
    const auto device_op = elem_op.DeviceOp();
    CheckTendArgs("nonhydro3d::RhotHevi::CalTend", dt, input, device_op.Np(), device_op.NfpTot());

    const mesh::LocalMesh3D& mesh = input.prg.DDENS.Mesh();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(del_flux_, NfpTot, kPrgVarNum, Ne);
    CalcDelFlux</*kHevi=*/true>(del_flux, input.prg, input.hyd, input.DPRES);

    // 2. The fluxes at a node: Flux[direction][variable]. The vertical fluxes of DDENS and DRHOT,
    //    and the vertical pressure gradient are in the implicit part.
    const TendInputViews in = GetTendInputViews(input);
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][kPrgVarNum]) {
        const size_t p = node.n, ke = node.ke;
        const Real Gsqrt = in.Gsqrt(p, ke), G13 = in.G13(p, ke), G23 = in.G23(p, ke);
        const Real RGsqrtV = in.GsqrtH(node.ij, in.EMap3Dto2D(ke)) / Gsqrt;  // GsqrtV = Gsqrt / GsqrtH
        const Real RDENS = 1.0 / (in.DDENS(p, ke) + in.DENS_hyd(p, ke));
        const Real MOMX = in.MOMX(p, ke), MOMY = in.MOMY(p, ke), MOMZ = in.MOMZ(p, ke);
        const Real GsqrtDPRES = Gsqrt * in.DPRES(p, ke);

        const Real FluxX = Gsqrt * MOMX;
        const Real FluxY = Gsqrt * MOMY;
        const Real FluxZ = Gsqrt * (MOMZ * RGsqrtV + G13 * MOMX + G23 * MOMY);
        Flux[0][kPrgVarDDENS] = FluxX;
        Flux[1][kPrgVarDDENS] = FluxY;
        Flux[2][kPrgVarDDENS] = 0.0;

        const Real pt = (in.THERM_hyd(p, ke) + in.DRHOT(p, ke)) * RDENS;
        Flux[0][kPrgVarDRHOT] = FluxX * pt;
        Flux[1][kPrgVarDRHOT] = FluxY * pt;
        Flux[2][kPrgVarDRHOT] = 0.0;

        const Real w = MOMZ * RDENS;
        Flux[0][kPrgVarMOMZ] = FluxX * w;
        Flux[1][kPrgVarMOMZ] = FluxY * w;
        Flux[2][kPrgVarMOMZ] = FluxZ * w;

        const Real u = MOMX * RDENS;
        Flux[0][kPrgVarMOMX] = FluxX * u + GsqrtDPRES;
        Flux[1][kPrgVarMOMX] = FluxY * u;
        Flux[2][kPrgVarMOMX] = FluxZ * u + GsqrtDPRES * G13;

        const Real v = MOMY * RDENS;
        Flux[0][kPrgVarMOMY] = FluxX * v;
        Flux[1][kPrgVarMOMY] = FluxY * v + GsqrtDPRES;
        Flux[2][kPrgVarMOMY] = FluxZ * v + GsqrtDPRES * G23;
    };

    // 3. The tendencies at a node, from the divergence of the fluxes:
    //    DFlux = (E11 Dx FluxX + E22 Dy FluxY + E33 Dz FluxZ + Lift del_flux) / Gsqrt
    //    The buoyancy is in the implicit part.
    const auto tend = [=](const auto& /*op*/, const element::NodeIndex& node, const Real(&DFlux)[kPrgVarNum]) {
        const size_t p = node.n, ke = node.ke;
        const Real cor = in.CORIOLIS(node.ij, in.EMap3Dto2D(ke));

        dt.DENS_dt(p, ke) = -DFlux[kPrgVarDDENS] + in.DENS_tp(p, ke);

        // RHOT_tp + RHOH_p / (CPtot * EXNER), where EXNER = PRES / (Rtot * RHOT)
        const Real RHOT = in.THERM_hyd(p, ke) + in.DRHOT(p, ke);
        const Real PRES = in.PRES_hyd(p, ke) + in.DPRES(p, ke);
        dt.RHOT_dt(p, ke) = -DFlux[kPrgVarDRHOT] + in.RHOT_tp(p, ke)
                            + in.RHOH_p(p, ke) * in.Rtot(p, ke) * RHOT / (in.CPtot(p, ke) * PRES);

        dt.MOMZ_dt(p, ke) = -DFlux[kPrgVarMOMZ] + in.MOMZ_tp(p, ke);
        dt.MOMX_dt(p, ke) = -in.DPhydDx(p, ke) + cor * in.MOMY(p, ke) - DFlux[kPrgVarMOMX] + in.MOMX_tp(p, ke);
        dt.MOMY_dt(p, ke) = -in.DPhydDy(p, ke) - cor * in.MOMX(p, ke) - DFlux[kPrgVarMOMY] + in.MOMY_tp(p, ke);
    };

    // Calculate them at all nodes. Only the GPU needs the array of the fluxes.
    utility::DeviceView<Real, 4> flux_work;
    if (utility::kHasDevice) flux_work = ReserveView<4>(flux_work_, Np, 3, kPrgVarNum, Ne);
    element::FusedDiv<kPrgVarNum>(device_op, Ne, flux, del_flux, GetDivMetric(mesh.DeviceData()), tend, flux_work);
    utility::Fence();
}

template void RhotHevi::CalTend(const TendViews&, const TendInput&, const element::ElementOperationTensorProd3D&);
template void RhotHevi::CalTend(const TendViews&, const TendInput&, const element::ElementOperationGeneral&);

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
