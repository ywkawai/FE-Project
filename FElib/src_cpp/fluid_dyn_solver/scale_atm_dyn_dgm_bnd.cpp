#include "scale_atm_dyn_dgm_bnd.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "common/scale_const.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using std::size_t;

namespace {

using BndData = mesh::MeshBndInfoData<utility::DeviceSpace>;
using MeshData = mesh::LocalMesh3DData<utility::DeviceSpace>;
using ElemData = element::ElementBase3DData<utility::DeviceSpace>;

//! A face node with a boundary condition.
struct BndNode {
    size_t fp, ke;  //!< face node and element
};
inline BndNode GetBndNode(const BndData& bc, size_t ib)
{
    const size_t fp = bc.fnode_p(ib), ke = bc.fnode_ke(ib);
    return {fp, ke};
}
//! The nodes on the inner side (iM) and in the halo (iP), as the indices of a (Np, NeA) field as a 1D array.
inline size_t GetIndexM(const MeshData& lmesh, const BndNode& node) { return lmesh.VMapM(node.fp, node.ke); }
inline size_t GetIndexP(const MeshData& lmesh, const BndNode& node) { return lmesh.VMapP(node.fp, node.ke); }

//! The metrics at a boundary node for the reflection of a vector at the wall.
struct WallMetric {
    Real nx, ny, nz;
    Real G13, G23, RGsqrtV;
    Real normal_vec[3];  //!< the reflection of (F1, F2, F3) is F - 2 CalcNormalFlux(F1, F2, F3) normal_vec

    //! The component of (F1, F2, F3) normal to the wall.
    Real CalcNormalFlux(Real F1, Real F2, Real F3) const
    {
        const Real VECW = F3 * RGsqrtV + G13 * F1 + G23 * F2;
        return F1 * nx + F2 * ny + VECW * nz;
    }
};
inline WallMetric GetWallMetric(const MeshData& lmesh, const ElemData& elem, const BndNode& node)
{
    const size_t iM = GetIndexM(lmesh, node), Np = elem.Np;
    const size_t p2D = elem.IndexH2Dto3D_bnd(node.fp), ke2D = lmesh.EMap3Dto2D(node.ke);
    const Real G11 = lmesh.GIJ(p2D, ke2D, 0, 0), G12 = lmesh.GIJ(p2D, ke2D, 0, 1), G22 = lmesh.GIJ(p2D, ke2D, 1, 1);
    const Real GsqrtV = lmesh.Gsqrt.data()[iM] / lmesh.GsqrtH(p2D, ke2D);

    WallMetric m;
    m.nx = lmesh.normal_fn(node.fp, node.ke, 0);
    m.ny = lmesh.normal_fn(node.fp, node.ke, 1);
    m.nz = lmesh.normal_fn(node.fp, node.ke, 2);
    m.G13 = lmesh.GI3.data()[iM];
    m.G23 = lmesh.GI3.data()[iM + Np * lmesh.NeA];
    m.RGsqrtV = 1.0 / GsqrtV;

    const Real GsqrtV_G13 = GsqrtV * m.G13, GsqrtV_G23 = GsqrtV * m.G23;
    const Real fac = m.nz * GsqrtV * GsqrtV /
                     (1.0 + G11 * GsqrtV_G13 * GsqrtV_G13 + 2.0 * G12 * GsqrtV_G13 * GsqrtV_G23 +
                      G22 * GsqrtV_G23 * GsqrtV_G23);
    m.normal_vec[0] = m.nx + fac * (G11 * m.G13 + G12 * m.G23);
    m.normal_vec[1] = m.ny + fac * (G12 * m.G13 + G22 * m.G23);
    m.normal_vec[2] = fac * m.RGsqrtV;
    return m;
}

//! The device array of a field as a 1D array, for the indices iM and iP.
Real* Val1D(const LocalMeshField3D& f) { return f.DeviceVal().data(); }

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

// ---------------------------------------------------------------------------
// Setup
// ---------------------------------------------------------------------------

AtmDynBndParams::AtmDynBndParams()
{
    vel_bc.fill(mesh::kBndTypeNospecName);
    thermal_bc.fill(mesh::kBndTypeNospecName);
    thermal_fixval.fill(common::Const().UNDEF8);
}

AtmDynBnd::AtmDynBnd(const AtmDynBndParams& params, const mesh::MeshBase3D& mesh)
    : mesh_(&mesh), thermal_fixval_(params.thermal_fixval)
{
    for (int b = 0; b < kDomBndNum; ++b) {
        vel_bc_ids_[b] = mesh::BndTypeNameToID(params.vel_bc[b]);
        thermal_bc_ids_[b] = mesh::BndTypeNameToID(params.thermal_bc[b]);
    }
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) SetBCInfo(mesh.LocalMesh(n));
}

void AtmDynBnd::SetBCInfo(const mesh::LocalMesh3D& lmesh)
{
    const auto& elem = lmesh.RefElem3D();
    const int NeX = lmesh.NeX(), NeY = lmesh.NeY(), NeZ = lmesh.NeZ();
    // The boundary nodes are in the order of the halo: south, east, north, west, bottom, top.
    const int bnd_size_h = elem.Nfp_h() * NeZ, bnd_size_v = elem.Nfp_v() * NeX * NeY;
    const int dom_bnd_sizes[kDomBndNum] = {bnd_size_h * NeX, bnd_size_h * NeY, bnd_size_h * NeX,
                                           bnd_size_h * NeY, bnd_size_v,       bnd_size_v};
    int bnd_buf_size = 0;
    for (int size : dom_bnd_sizes) bnd_buf_size += size;

    mesh::MeshBndInfo velBC(bnd_buf_size, "velBC"), thermalBC(bnd_buf_size, "thermalBC");  // NONSPEC everywhere
    const auto tileID_globalMap = mesh_->TileID_globalMap();
    const auto tileFaceID_globalMap = mesh_->TileFaceID_globalMap();
    const int tileID = lmesh.TileID();
    int is = 0;
    for (int b = 0; b < kDomBndNum; ++b) {
        const int ie = is + dom_bnd_sizes[b];
        if (tileID_globalMap(b, tileID) == tileID && tileFaceID_globalMap(b, tileID) == b) {
            velBC.Set(is, ie, vel_bc_ids_[b]);
            thermalBC.Set(is, ie, thermal_bc_ids_[b], thermal_fixval_[b]);
        }
        is = ie;
    }
    // The lists of the face nodes that the functions ApplyBC* visit
    const int Np_interior = elem.Np() * lmesh.Ne();
    velBC.SetFacenodeList({mesh::kBndTypeSlipID, mesh::kBndTypeNoslipID}, lmesh.VMapP(), Np_interior);
    thermalBC.SetFacenodeList({mesh::kBndTypeAdiabatID, mesh::kBndTypeFixvalID}, lmesh.VMapP(), Np_interior);
    vel_bc_list_.push_back(std::move(velBC));
    thermal_bc_list_.push_back(std::move(thermalBC));
}

void AtmDynBnd::CheckFields(const std::string& caller, int domID,
                            std::initializer_list<const LocalMeshField3D*> fields) const
{
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != &mesh_->LocalMesh(domID) || f->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument("AtmDynBnd::" + caller +
                                        ": the fields must be kNodesVal fields on local mesh " + std::to_string(domID));
        }
    }
}

// ---------------------------------------------------------------------------
// Flags of the face nodes
// ---------------------------------------------------------------------------

namespace {
//! Sets is_bound (NfpTot * Ne) at the face nodes with the boundary type bnd_type.
void SetBoundFlag(std::vector<bool>& is_bound, const mesh::MeshBndInfo& bc, int bnd_type, int NfpTot)
{
    for (int ib = 0; ib < bc.FnodeNum(); ++ib) {
        if (bc.fnode_type()(ib) == bnd_type) is_bound[bc.fnode_p()(ib) + NfpTot * bc.fnode_ke()(ib)] = true;
    }
}
}  // namespace

std::vector<bool> AtmDynBnd::InquireBoundFlag(int domID) const
{
    const int NfpTot = mesh_->RefElem3D().NfpTot();
    std::vector<bool> is_bound(NfpTot * mesh_->LocalMesh(domID).Ne(), false);
    SetBoundFlag(is_bound, VelBC(domID), mesh::kBndTypeSlipID, NfpTot);
    SetBoundFlag(is_bound, VelBC(domID), mesh::kBndTypeNoslipID, NfpTot);
    return is_bound;
}

std::vector<bool> AtmDynBnd::InquireNumdiffOddFlag(int domID) const
{
    const int NfpTot = mesh_->RefElem3D().NfpTot();
    std::vector<bool> is_bound(NfpTot * mesh_->LocalMesh(domID).Ne(), false);
    SetBoundFlag(is_bound, VelBC(domID), mesh::kBndTypeSlipID, NfpTot);
    SetBoundFlag(is_bound, ThermalBC(domID), mesh::kBndTypeAdiabatID, NfpTot);
    return is_bound;
}

// ---------------------------------------------------------------------------
// Dynamical core
// ---------------------------------------------------------------------------

void AtmDynBnd::ApplyBCPrgVars(int domID, LocalMeshField3D& MOMX_, LocalMeshField3D& MOMY_,
                               LocalMeshField3D& MOMZ_) const
{
    CheckFields("ApplyBCPrgVars", domID, {&MOMX_, &MOMY_, &MOMZ_});
    const BndData bc = VelBC(domID).DeviceData();
    if (bc.fnode_num == 0) return;

    const MeshData lmesh = mesh_->LocalMesh(domID).DeviceData();
    const ElemData elem = mesh_->RefElem3D().DeviceData();
    Real *const MOMX = Val1D(MOMX_), *const MOMY = Val1D(MOMY_), *const MOMZ = Val1D(MOMZ_);
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        const BndNode node = GetBndNode(bc, ib);
        const size_t iM = GetIndexM(lmesh, node), iP = GetIndexP(lmesh, node);
        const int bnd_type = bc.fnode_type(ib);
        if (bnd_type == mesh::kBndTypeSlipID) {
            const WallMetric m = GetWallMetric(lmesh, elem, node);
            const Real MOMX_M = MOMX[iM], MOMY_M = MOMY[iM], MOMZ_M = MOMZ[iM];
            const Real mom_normal = m.CalcNormalFlux(MOMX_M, MOMY_M, MOMZ_M);
            MOMX[iP] = MOMX_M - 2.0 * mom_normal * m.normal_vec[0];
            MOMY[iP] = MOMY_M - 2.0 * mom_normal * m.normal_vec[1];
            MOMZ[iP] = MOMZ_M - 2.0 * mom_normal * m.normal_vec[2];
        } else if (bnd_type == mesh::kBndTypeNoslipID) {
            MOMX[iP] = -MOMX[iM];
            MOMY[iP] = -MOMY[iM];
            MOMZ[iP] = -MOMZ[iM];
        }
    });
    utility::Fence();
}

// ---------------------------------------------------------------------------
// Numerical diffusion
// ---------------------------------------------------------------------------

void AtmDynBnd::ApplyBCNumdiffEven(int domID, LocalMeshField3D& var, int var_id) const
{
    CheckFields("ApplyBCNumdiffEven", domID, {&var});
    const BndData bc = VelBC(domID).DeviceData();
    const int dir = MomDirection(var_id);
    if (bc.fnode_num == 0 || dir < 0) return;

    const MeshData lmesh = mesh_->LocalMesh(domID).DeviceData();
    const size_t idir = dir;
    Real* const Var = Val1D(var);
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        const BndNode node = GetBndNode(bc, ib);
        const Real VarM = Var[GetIndexM(lmesh, node)];
        const Real normal = lmesh.normal_fn(node.fp, node.ke, idir);
        const bool is_slip = bc.fnode_type(ib) == mesh::kBndTypeSlipID;
        Var[GetIndexP(lmesh, node)] = is_slip ? VarM - 2.0 * (VarM * normal) * normal : -VarM;
    });
    utility::Fence();
}

void AtmDynBnd::ApplyBCNumdiffOdd(int domID, LocalMeshField3D& Gx, LocalMeshField3D& Gy, LocalMeshField3D& Gz,
                                  int var_id) const
{
    CheckFields("ApplyBCNumdiffOdd", domID, {&Gx, &Gy, &Gz});
    const int dir = MomDirection(var_id);
    const bool is_scalar = dir < 0;
    const BndData bc = (is_scalar ? ThermalBC(domID) : VelBC(domID)).DeviceData();
    if (bc.fnode_num == 0) return;

    const MeshData lmesh = mesh_->LocalMesh(domID).DeviceData();
    const int bnd_type = is_scalar ? mesh::kBndTypeAdiabatID : mesh::kBndTypeSlipID;
    // The derivative of a momentum component in its own direction is not changed.
    const bool set_x = dir != 0, set_y = dir != 1, set_z = dir != 2;
    Real *const GxVar = Val1D(Gx), *const GyVar = Val1D(Gy), *const GzVar = Val1D(Gz);
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        if (bc.fnode_type(ib) != bnd_type) return;
        const BndNode node = GetBndNode(bc, ib);
        const size_t iM = GetIndexM(lmesh, node), iP = GetIndexP(lmesh, node);
        const Real nx = lmesh.normal_fn(node.fp, node.ke, 0);
        const Real ny = lmesh.normal_fn(node.fp, node.ke, 1);
        const Real nz = lmesh.normal_fn(node.fp, node.ke, 2);
        const Real grad_normal = GxVar[iM] * nx + GyVar[iM] * ny + GzVar[iM] * nz;
        if (set_x) GxVar[iP] = GxVar[iM] - 2.0 * grad_normal * nx;
        if (set_y) GyVar[iP] = GyVar[iM] - 2.0 * grad_normal * ny;
        if (set_z) GzVar[iP] = GzVar[iM] - 2.0 * grad_normal * nz;
    });
    utility::Fence();
}

void AtmDynBnd::CopyToWallHalo(int domID, LocalMeshField3D& var) const
{
    CheckFields("CopyToWallHalo", domID, {&var});
    const BndData bc = VelBC(domID).DeviceData();
    if (bc.fnode_num == 0) return;

    const MeshData lmesh = mesh_->LocalMesh(domID).DeviceData();
    Real* const Var = Val1D(var);
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        const BndNode node = GetBndNode(bc, ib);
        Var[GetIndexP(lmesh, node)] = Var[GetIndexM(lmesh, node)];
    });
    utility::Fence();
}

// ---------------------------------------------------------------------------
// Turbulence
// ---------------------------------------------------------------------------

void AtmDynBnd::ApplyBCGradTbVars(int domID, const TbVarsFields& f) const
{
    CheckFields("ApplyBCGradTbVars", domID,
                {&f.DDENS, &f.MOMX, &f.MOMY, &f.MOMZ, &f.PT, &f.PRES, &f.DENS_hyd, &f.Rtot, &f.CPtot});
    ApplyBCPrgVars(domID, f.MOMX, f.MOMY, f.MOMZ);
    const BndData bc = ThermalBC(domID).DeviceData();
    if (bc.fnode_num == 0) return;

    const MeshData lmesh = mesh_->LocalMesh(domID).DeviceData();
    const size_t Np = mesh_->RefElem3D().Np(), Np_interior = Np * lmesh.Ne;
    const Real PRES00 = common::Const().PRE00;
    Real *const DDENS = Val1D(f.DDENS), *const PT = Val1D(f.PT);
    const Real *const PRES = Val1D(f.PRES), *const DENS_hyd = Val1D(f.DENS_hyd);
    const Real *const Rtot = Val1D(f.Rtot), *const CPtot = Val1D(f.CPtot);
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        if (bc.fnode_type(ib) != mesh::kBndTypeFixvalID) return;
        const BndNode node = GetBndNode(bc, ib);
        const size_t iM = GetIndexM(lmesh, node), iP = GetIndexP(lmesh, node);
        const Real TEMP_B = bc.val(iP - Np_interior);
        const Real TEMP_P = 2.0 * TEMP_B - PRES[iM] / ((DENS_hyd[iM] + DDENS[iM]) * Rtot[iM]);
        PT[iP] = TEMP_P * std::pow(PRES00 / PRES[iM], Rtot[iM] / CPtot[iM]);
        DDENS[iP] = PRES[iM] / (Rtot[iM] * TEMP_P) - DENS_hyd[iM];
    });
    utility::Fence();
}

namespace {

//! SLIP: reverses the tangential stress on the wall. T is in the order of ApplyBCGradTbStress.
void ReverseWallStress(const std::array<LocalMeshField3D*, 9>& T_, const BndData& bc, const MeshData& lmesh,
                       const ElemData& elem)
{
    struct TensorPtr {
        Real* ij[3][3];
    } T;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) T.ij[i][j] = Val1D(*T_[3 * i + j]);
    }
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        if (bc.fnode_type(ib) != mesh::kBndTypeSlipID) return;
        const BndNode node = GetBndNode(bc, ib);
        const size_t iM = GetIndexM(lmesh, node), iP = GetIndexP(lmesh, node);
        const WallMetric m = GetWallMetric(lmesh, elem, node);

        // The stress on the wall. As in Fortran, G13 and G23 are not included in that of T3j.
        Real stress[3];
        stress[0] = m.CalcNormalFlux(T.ij[0][0][iM], T.ij[0][1][iM], T.ij[0][2][iM]);
        stress[1] = m.CalcNormalFlux(T.ij[1][0][iM], T.ij[1][1][iM], T.ij[1][2][iM]);
        stress[2] = T.ij[2][0][iM] * m.nx + T.ij[2][1][iM] * m.ny + T.ij[2][2][iM] * m.RGsqrtV * m.nz;
        const Real stress_normal =
            stress[0] * m.normal_vec[0] + stress[1] * m.normal_vec[1] + stress[2] * m.normal_vec[2];

        for (int i = 0; i < 3; ++i) {
            const Real stress_t = stress[i] - stress_normal * m.normal_vec[i];  // tangential
            for (int j = 0; j < 3; ++j) T.ij[i][j][iP] = T.ij[i][j][iM] - 2.0 * stress_t * m.normal_vec[j];
        }
    });
}

//! ADIABATIC: reverses the heat flux normal to the wall.
void ReverseWallHeatFlux(const std::array<LocalMeshField3D*, 3>& DF, const BndData& bc, const MeshData& lmesh,
                         const ElemData& elem)
{
    Real *const DF1 = Val1D(*DF[0]), *const DF2 = Val1D(*DF[1]), *const DF3 = Val1D(*DF[2]);
    utility::ParallelFor(bc.fnode_num, [=](size_t ib) {
        if (bc.fnode_type(ib) != mesh::kBndTypeAdiabatID) return;
        const BndNode node = GetBndNode(bc, ib);
        const size_t iM = GetIndexM(lmesh, node), iP = GetIndexP(lmesh, node);
        const WallMetric m = GetWallMetric(lmesh, elem, node);
        const Real normal_flux = m.CalcNormalFlux(DF1[iM], DF2[iM], DF3[iM]);
        DF1[iP] = DF1[iM] - 2.0 * normal_flux * m.normal_vec[0];
        DF2[iP] = DF2[iM] - 2.0 * normal_flux * m.normal_vec[1];
        DF3[iP] = DF3[iM] - 2.0 * normal_flux * m.normal_vec[2];
    });
}

}  // namespace

void AtmDynBnd::ApplyBCGradTbStress(int domID, const std::array<LocalMeshField3D*, 9>& T,
                                    const std::array<LocalMeshField3D*, 3>& DF) const
{
    for (const LocalMeshField3D* f : T) CheckFields("ApplyBCGradTbStress", domID, {f});
    for (const LocalMeshField3D* f : DF) CheckFields("ApplyBCGradTbStress", domID, {f});
    const MeshData lmesh = mesh_->LocalMesh(domID).DeviceData();
    const ElemData elem = mesh_->RefElem3D().DeviceData();
    const BndData velBC = VelBC(domID).DeviceData(), thermalBC = ThermalBC(domID).DeviceData();
    if (velBC.fnode_num > 0) ReverseWallStress(T, velBC, lmesh, elem);
    if (thermalBC.fnode_num > 0) ReverseWallHeatFlux(DF, thermalBC, lmesh, elem);
    utility::Fence();
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
