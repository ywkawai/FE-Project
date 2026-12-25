#include "scale_atm_dyn_dgm_bnd.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

AtmDynBndParams::AtmDynBndParams()
{
    vel_bc.fill(mesh::kBndTypeNospecName);
    thermal_bc.fill(mesh::kBndTypeNospecName);
    thermal_fixval.fill(common::Const().UNDEF8);
}

AtmDynBnd::AtmDynBnd(const AtmDynBndParams& params, const mesh::MeshBase3D& mesh) : mesh_(&mesh)
{
    for (int b = 0; b < kDomBndNum; ++b) {
        vel_bc_ids_[b] = mesh::BndTypeNameToID(params.vel_bc[b]);
        thermal_bc_ids_[b] = mesh::BndTypeNameToID(params.thermal_bc[b]);
        thermal_fixval_[b] = params.thermal_fixval[b];
    }

    // Fortran SetBCInfo and bnd_Init_lc
    const auto tile_map = mesh.TileID_globalMap();
    const auto face_map = mesh.TileFaceID_globalMap();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const mesh::LocalMesh3D& lc = mesh.LocalMesh(n);
        const auto& elem = lc.RefElem3D();
        // The boundary nodes in the order of the halo: south, east, north, west, bottom, top.
        const int nh = elem.Nfp_h() * lc.NeZ(), nv = elem.Nfp_v() * lc.NeX() * lc.NeY();
        const int sizes[kDomBndNum] = {nh * lc.NeX(), nh * lc.NeY(), nh * lc.NeX(), nh * lc.NeY(), nv, nv};
        int total = 0;
        for (int s : sizes) total += s;

        mesh::MeshBndInfo vel(total, "velBC"), thermal(total, "thermalBC");
        vel.Set(0, total, mesh::kBndTypeNospecID);
        thermal.Set(0, total, mesh::kBndTypeNospecID);
        const int tile = lc.TileID();
        int is = 0;
        for (int b = 0; b < kDomBndNum; ++b) {
            const int ie = is + sizes[b];
            if (tile_map(static_cast<std::size_t>(b), static_cast<std::size_t>(tile)) == tile &&
                face_map(static_cast<std::size_t>(b), static_cast<std::size_t>(tile)) == b) {
                vel.Set(is, ie, vel_bc_ids_[b]);
                thermal.Set(is, ie, thermal_bc_ids_[b], thermal_fixval_[b]);
            }
            is = ie;
        }
        // The face nodes with a velocity boundary condition (used by ApplyBCPrgVars)
        vel.SetFacenodeList({mesh::kBndTypeSlipID, mesh::kBndTypeNoslipID}, lc.VMapP(), elem.Np() * lc.Ne());
        // ... and with a thermal one (used by ApplyBCNumdiffOdd and ApplyBCGradTb*)
        thermal.SetFacenodeList({mesh::kBndTypeAdiabatID, mesh::kBndTypeFixvalID}, lc.VMapP(), elem.Np() * lc.Ne());
        vel_bc_list_.push_back(std::move(vel));
        thermal_bc_list_.push_back(std::move(thermal));
    }
}

void AtmDynBnd::CheckFields(const char* who, int lcdomID, std::initializer_list<const LocalMeshField3D*> fields) const
{
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != &mesh_->LocalMesh(lcdomID) || f->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(std::string("AtmDynBnd::") + who +
                                        ": the fields must be kNodesVal fields on local mesh " +
                                        std::to_string(lcdomID));
        }
    }
}

void AtmDynBnd::ApplyBCPrgVars(int lcdomID, LocalMeshField3D& MOMX, LocalMeshField3D& MOMY,
                               LocalMeshField3D& MOMZ) const
{
    const mesh::LocalMesh3D& lc = mesh_->LocalMesh(lcdomID);
    CheckFields("ApplyBCPrgVars", lcdomID, {&MOMX, &MOMY, &MOMZ});
    const auto bc = VelBC(lcdomID).DeviceData();
    if (bc.fnode_num == 0) return;

    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();
    const std::size_t np = e.Np, nea = m.NeA;
    Real* const momx = MOMX.DeviceData().val.data();
    Real* const momy = MOMY.DeviceData().val.data();
    Real* const momz = MOMZ.DeviceData().val.data();
    const Real* const gsqrt = m.Gsqrt.data();
    const Real* const g13 = m.GI3.data();
    const Real* const g23 = m.GI3.data() + np * nea;
    constexpr int kSlip = mesh::kBndTypeSlipID, kNoslip = mesh::kBndTypeNoslipID;

    // Fortran applyBC_prgvars_core: only the face nodes with a slip or noslip condition are visited.
    utility::ParallelFor(bc.fnode_num, [=](std::size_t ib) {
        const std::size_t p = static_cast<std::size_t>(bc.fnode_p(ib));
        const std::size_t ke = static_cast<std::size_t>(bc.fnode_ke(ib));
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(p, ke));
        const std::size_t iP = static_cast<std::size_t>(m.VMapP(p, ke));
        const int type = bc.fnode_type(ib);
        if (type == kSlip) {
            const std::size_t ke2D = static_cast<std::size_t>(m.EMap3Dto2D(ke));
            const std::size_t h = static_cast<std::size_t>(e.IndexH2Dto3D_bnd(p));
            const Real nx = m.normal_fn(p, ke, 0), ny = m.normal_fn(p, ke, 1), nz = m.normal_fn(p, ke, 2);
            const Real gsqrtV = gsqrt[iM] / m.GsqrtH(h, ke2D);
            const Real G11 = m.GIJ(h, ke2D, 0, 0), G12 = m.GIJ(h, ke2D, 0, 1), G22 = m.GIJ(h, ke2D, 1, 1);
            const Real g13_ = g13[iM], g23_ = g23[iM];
            const Real mx = momx[iM], my = momy[iM], mz = momz[iM];

            const Real momw = mz / gsqrtV + g13_ * mx + g23_ * my;
            const Real a = gsqrtV * g13_, c = gsqrtV * g23_;
            const Real fac = nz * gsqrtV * gsqrtV /
                             (1.0 + G11 * a * a + 2.0 * G12 * (gsqrtV * gsqrtV * g13_ * g23_) + G22 * c * c);
            const Real mom_normal = mx * nx + my * ny + momw * nz;
            momx[iP] = mx - 2.0 * mom_normal * (nx + fac * (G11 * g13_ + G12 * g23_));
            momy[iP] = my - 2.0 * mom_normal * (ny + fac * (G12 * g13_ + G22 * g23_));
            momz[iP] = mz - 2.0 * mom_normal * fac / gsqrtV;
        } else if (type == kNoslip) {
            momx[iP] = -momx[iM];
            momy[iP] = -momy[iM];
            momz[iP] = -momz[iM];
        }
    });
    utility::Fence();
}

std::vector<bool> AtmDynBnd::InquireBoundFlag(int lcdomID) const
{
    const mesh::LocalMesh3D& lc = mesh_->LocalMesh(lcdomID);
    const auto vmapP = lc.VMapP();
    const auto list = VelBC(lcdomID).list();
    const std::size_t nfp = vmapP.extent(0), ne = vmapP.extent(1);
    const int np_interior = lc.RefElem3D().Np() * lc.Ne();
    std::vector<bool> is_bound(nfp * ne, false);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t fp = 0; fp < nfp; ++fp) {
            const int b = vmapP(fp, ke) - np_interior;
            if (b < 0) continue;
            const int t = list(static_cast<std::size_t>(b));
            is_bound[fp + nfp * ke] = (t == mesh::kBndTypeSlipID || t == mesh::kBndTypeNoslipID);
        }
    }
    return is_bound;
}

namespace {
//! The direction of the momentum component var_id (0: x, 1: y, 2: z), or -1 for a scalar.
int MomDirection(int var_id)
{
    switch (var_id) {
        case nonhydro3d::kPrgVarMOMX: return 0;
        case nonhydro3d::kPrgVarMOMY: return 1;
        case nonhydro3d::kPrgVarMOMZ: return 2;
        default: return -1;
    }
}
}  // namespace

void AtmDynBnd::ApplyBCNumdiffEven(int lcdomID, LocalMeshField3D& var, int var_id) const
{
    CheckFields("ApplyBCNumdiffEven", lcdomID, {&var});
    const auto bc = VelBC(lcdomID).DeviceData();
    const int dir = MomDirection(var_id);
    if (bc.fnode_num == 0 || dir < 0) return;

    const auto m = mesh_->LocalMesh(lcdomID).DeviceData();
    const std::size_t d = static_cast<std::size_t>(dir);
    Real* const v = var.DeviceData().val.data();
    utility::ParallelFor(bc.fnode_num, [=](std::size_t ib) {
        const std::size_t p = static_cast<std::size_t>(bc.fnode_p(ib)), ke = static_cast<std::size_t>(bc.fnode_ke(ib));
        const Real vM = v[m.VMapM(p, ke)], n = m.normal_fn(p, ke, d);
        v[m.VMapP(p, ke)] = bc.fnode_type(ib) == mesh::kBndTypeSlipID ? vM - 2.0 * (vM * n) * n : -vM;
    });
    utility::Fence();
}

void AtmDynBnd::ApplyBCNumdiffOdd(int lcdomID, LocalMeshField3D& Gx, LocalMeshField3D& Gy, LocalMeshField3D& Gz,
                                  int var_id) const
{
    CheckFields("ApplyBCNumdiffOdd", lcdomID, {&Gx, &Gy, &Gz});
    const int dir = MomDirection(var_id);
    const auto bc = (dir < 0 ? ThermalBC(lcdomID) : VelBC(lcdomID)).DeviceData();
    if (bc.fnode_num == 0) return;

    const auto m = mesh_->LocalMesh(lcdomID).DeviceData();
    const int type = dir < 0 ? mesh::kBndTypeAdiabatID : mesh::kBndTypeSlipID;
    // The derivative of a momentum component in its own direction is not changed.
    const bool set_x = dir != 0, set_y = dir != 1, set_z = dir != 2;
    Real *const gx = Gx.DeviceData().val.data(), *const gy = Gy.DeviceData().val.data();
    Real* const gz = Gz.DeviceData().val.data();
    utility::ParallelFor(bc.fnode_num, [=](std::size_t ib) {
        if (bc.fnode_type(ib) != type) return;
        const std::size_t p = static_cast<std::size_t>(bc.fnode_p(ib)), ke = static_cast<std::size_t>(bc.fnode_ke(ib));
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(p, ke)), iP = static_cast<std::size_t>(m.VMapP(p, ke));
        const Real nx = m.normal_fn(p, ke, 0), ny = m.normal_fn(p, ke, 1), nz = m.normal_fn(p, ke, 2);
        const Real grad_normal = gx[iM] * nx + gy[iM] * ny + gz[iM] * nz;
        if (set_x) gx[iP] = gx[iM] - 2.0 * grad_normal * nx;
        if (set_y) gy[iP] = gy[iM] - 2.0 * grad_normal * ny;
        if (set_z) gz[iP] = gz[iM] - 2.0 * grad_normal * nz;
    });
    utility::Fence();
}

void AtmDynBnd::CopyToWallHalo(int lcdomID, LocalMeshField3D& var) const
{
    CheckFields("CopyToWallHalo", lcdomID, {&var});
    const auto bc = VelBC(lcdomID).DeviceData();
    if (bc.fnode_num == 0) return;
    const auto m = mesh_->LocalMesh(lcdomID).DeviceData();
    Real* const v = var.DeviceData().val.data();
    utility::ParallelFor(bc.fnode_num, [=](std::size_t ib) {
        const std::size_t p = static_cast<std::size_t>(bc.fnode_p(ib)), ke = static_cast<std::size_t>(bc.fnode_ke(ib));
        v[m.VMapP(p, ke)] = v[m.VMapM(p, ke)];
    });
    utility::Fence();
}

std::vector<bool> AtmDynBnd::InquireNumdiffOddFlag(int lcdomID) const
{
    const mesh::LocalMesh3D& lc = mesh_->LocalMesh(lcdomID);
    const std::size_t nfp = static_cast<std::size_t>(lc.RefElem3D().NfpTot());
    std::vector<bool> is_bound(nfp * static_cast<std::size_t>(lc.Ne()), false);
    const auto set = [&](const mesh::MeshBndInfo& bc, int type) {
        for (std::size_t i = 0; i < static_cast<std::size_t>(bc.FnodeNum()); ++i) {
            if (bc.fnode_type()(i) != type) continue;
            is_bound[static_cast<std::size_t>(bc.fnode_p()(i)) + nfp * static_cast<std::size_t>(bc.fnode_ke()(i))] = true;
        }
    };
    set(VelBC(lcdomID), mesh::kBndTypeSlipID);
    set(ThermalBC(lcdomID), mesh::kBndTypeAdiabatID);
    return is_bound;
}

void AtmDynBnd::ApplyBCGradTbVars(int lcdomID, LocalMeshField3D& DDENS, LocalMeshField3D& MOMX,
                                  LocalMeshField3D& MOMY, LocalMeshField3D& MOMZ, LocalMeshField3D& PT,
                                  const LocalMeshField3D& PRES, const LocalMeshField3D& DENS_hyd,
                                  const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot) const
{
    CheckFields("ApplyBCGradTbVars", lcdomID, {&DDENS, &MOMX, &MOMY, &MOMZ, &PT, &PRES, &DENS_hyd, &Rtot, &CPtot});
    ApplyBCPrgVars(lcdomID, MOMX, MOMY, MOMZ);
    const auto bc = ThermalBC(lcdomID).DeviceData();
    if (bc.fnode_num == 0) return;

    const auto m = mesh_->LocalMesh(lcdomID).DeviceData();
    const std::size_t nin = static_cast<std::size_t>(mesh_->RefElem3D().Np()) * m.Ne;
    Real *const ddens = DDENS.DeviceData().val.data(), *const pt = PT.DeviceData().val.data();
    const Real *const pres = PRES.DeviceData().val.data(), *const dens_hyd = DENS_hyd.DeviceData().val.data();
    const Real *const rtot = Rtot.DeviceData().val.data(), *const cptot = CPtot.DeviceData().val.data();
    const Real pre00 = common::Const().PRE00;
    utility::ParallelFor(bc.fnode_num, [=](std::size_t ib) {
        if (bc.fnode_type(ib) != mesh::kBndTypeFixvalID) return;
        const std::size_t p = static_cast<std::size_t>(bc.fnode_p(ib)), ke = static_cast<std::size_t>(bc.fnode_ke(ib));
        const std::size_t iM = static_cast<std::size_t>(m.VMapM(p, ke)), iP = static_cast<std::size_t>(m.VMapP(p, ke));
        const Real tempP = 2.0 * bc.val(iP - nin) - pres[iM] / ((dens_hyd[iM] + ddens[iM]) * rtot[iM]);
        pt[iP] = tempP * std::pow(pre00 / pres[iM], rtot[iM] / cptot[iM]);
        ddens[iP] = pres[iM] / (rtot[iM] * tempP) - dens_hyd[iM];
    });
    utility::Fence();
}

namespace {
//! The metrics at face node p of element ke for the conditions of the turbulence: the normal vector
//! (nx, ny, nz) of the face, the vector with which the normal component is reversed (v), and G13, G23, 1/GsqrtV.
struct WallMetric {
    Real nx, ny, nz, v[3], g13, g23, rgsqrtV;
    //! The component of the flux (a, b, c) normal to the face.
    Real Normal(Real a, Real b, Real c) const { return a * nx + b * ny + (c * rgsqrtV + g13 * a + g23 * b) * nz; }
};
template <typename MeshData, typename ElemData>
inline WallMetric GetWallMetric(const MeshData& m, const ElemData& e, std::size_t p, std::size_t ke)
{
    const std::size_t iM = static_cast<std::size_t>(m.VMapM(p, ke)), ke2D = static_cast<std::size_t>(m.EMap3Dto2D(ke));
    const std::size_t h = static_cast<std::size_t>(e.IndexH2Dto3D_bnd(p)), np = e.Np;
    WallMetric w;
    w.nx = m.normal_fn(p, ke, 0);
    w.ny = m.normal_fn(p, ke, 1);
    w.nz = m.normal_fn(p, ke, 2);
    const Real gsqrtV = m.Gsqrt.data()[iM] / m.GsqrtH(h, ke2D);
    const Real G11 = m.GIJ(h, ke2D, 0, 0), G12 = m.GIJ(h, ke2D, 0, 1), G22 = m.GIJ(h, ke2D, 1, 1);
    w.g13 = m.GI3.data()[iM];
    w.g23 = m.GI3.data()[iM + np * m.NeA];
    w.rgsqrtV = 1.0 / gsqrtV;
    const Real a = gsqrtV * w.g13, c = gsqrtV * w.g23;
    const Real fac = w.nz * gsqrtV * gsqrtV / (1.0 + G11 * a * a + 2.0 * G12 * a * c + G22 * c * c);
    w.v[0] = w.nx + fac * (G11 * w.g13 + G12 * w.g23);
    w.v[1] = w.ny + fac * (G12 * w.g13 + G22 * w.g23);
    w.v[2] = fac / gsqrtV;
    return w;
}
}  // namespace

void AtmDynBnd::ApplyBCGradTbStress(int lcdomID, const std::array<LocalMeshField3D*, 9>& T,
                                    const std::array<LocalMeshField3D*, 3>& DF) const
{
    for (const auto* f : T) CheckFields("ApplyBCGradTbStress", lcdomID, {f});
    for (const auto* f : DF) CheckFields("ApplyBCGradTbStress", lcdomID, {f});
    const mesh::LocalMesh3D& lc = mesh_->LocalMesh(lcdomID);
    const auto m = lc.DeviceData();
    const auto e = lc.RefElem3D().DeviceData();

    const auto vbc = VelBC(lcdomID).DeviceData();
    if (vbc.fnode_num > 0) {
        struct Ptr9 {
            Real* p[9];
        } t;
        for (std::size_t i = 0; i < 9; ++i) t.p[i] = T[i]->DeviceData().val.data();
        utility::ParallelFor(vbc.fnode_num, [=](std::size_t ib) {
            if (vbc.fnode_type(ib) != mesh::kBndTypeSlipID) return;
            const std::size_t p = static_cast<std::size_t>(vbc.fnode_p(ib));
            const std::size_t ke = static_cast<std::size_t>(vbc.fnode_ke(ib));
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(p, ke));
            const std::size_t iP = static_cast<std::size_t>(m.VMapP(p, ke));
            const WallMetric w = GetWallMetric(m, e, p, ke);
            // the stress on the wall, and its tangential part
            Real s[3];
            s[0] = w.Normal(t.p[0][iM], t.p[1][iM], t.p[2][iM]);
            s[1] = w.Normal(t.p[3][iM], t.p[4][iM], t.p[5][iM]);
            s[2] = t.p[6][iM] * w.nx + t.p[7][iM] * w.ny + t.p[8][iM] * w.rgsqrtV * w.nz;
            const Real sn = s[0] * w.v[0] + s[1] * w.v[1] + s[2] * w.v[2];
            for (int i = 0; i < 3; ++i) {
                const Real st = s[i] - sn * w.v[i];
                for (int j = 0; j < 3; ++j) t.p[3 * i + j][iP] = t.p[3 * i + j][iM] - 2.0 * st * w.v[j];
            }
        });
    }
    const auto tbc = ThermalBC(lcdomID).DeviceData();
    if (tbc.fnode_num > 0) {
        Real *const df1 = DF[0]->DeviceData().val.data(), *const df2 = DF[1]->DeviceData().val.data();
        Real* const df3 = DF[2]->DeviceData().val.data();
        utility::ParallelFor(tbc.fnode_num, [=](std::size_t ib) {
            if (tbc.fnode_type(ib) != mesh::kBndTypeAdiabatID) return;
            const std::size_t p = static_cast<std::size_t>(tbc.fnode_p(ib));
            const std::size_t ke = static_cast<std::size_t>(tbc.fnode_ke(ib));
            const std::size_t iM = static_cast<std::size_t>(m.VMapM(p, ke));
            const std::size_t iP = static_cast<std::size_t>(m.VMapP(p, ke));
            const WallMetric w = GetWallMetric(m, e, p, ke);
            const Real normal_flux = w.Normal(df1[iM], df2[iM], df3[iM]);
            df1[iP] = df1[iM] - 2.0 * normal_flux * w.v[0];
            df2[iP] = df2[iM] - 2.0 * normal_flux * w.v[1];
            df3[iP] = df3[iM] - 2.0 * normal_flux * w.v[2];
        });
    }
    utility::Fence();
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
