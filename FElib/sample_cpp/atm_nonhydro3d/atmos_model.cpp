/*
 * @par Description
 * See atmos_model.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos_model.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>

#include "felib/meshfield_comm.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

namespace FElibSample {
namespace atm {

using namespace FElib;
using common::Const;
using std::size_t;

namespace {
size_t Sz(int n) { return static_cast<size_t>(n); }
}  // namespace

//------------------------------------------------------------------------------
// AtmosMesh

MeshParams ReadMeshParams(const std::string& conf)
{
    MeshParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_ATMOS_MESH",
                         {NML(dom_xmin), NML(dom_xmax), NML(dom_ymin), NML(dom_ymax), NML(dom_zmin), NML(dom_zmax),
                          NML(FZ), NML(isPeriodicX), NML(isPeriodicY), NML(isPeriodicZ), NML(NeX), NML(NeY), NML(NeZ),
                          NML(PolyOrder_h), NML(PolyOrder_v), NML(LumpedMassMatFlag), NML(Element_operation_type),
                          NML(SpMV_storage_format), NML(NprcX), NML(NprcY), NML(TOPO_IN_BASENAME),
                          NML(TOPO_IN_VARNAME), NML(VERTICAL_COORD_NAME), NML(COMM_USE_MPI_PC),
                          NML(COMM_USE_MPI_PC_FUJITSU_EXT)},
                         "AtmosMeshRM_mesh_setup");
#undef NML
    if (!p.FZ.empty()) throw std::invalid_argument("PARAM_ATMOS_MESH: FZ is not supported");
    if (!p.TOPO_IN_BASENAME.empty()) throw std::invalid_argument("PARAM_ATMOS_MESH: TOPO_IN_BASENAME is not supported");
    if (p.VERTICAL_COORD_NAME != "TERRAIN_FOLLOWING") {
        throw std::invalid_argument("PARAM_ATMOS_MESH: VERTICAL_COORD_NAME must be TERRAIN_FOLLOWING");
    }
    if (p.Element_operation_type != "TensorProd3D" && p.Element_operation_type != "General") {
        throw std::invalid_argument("PARAM_ATMOS_MESH: unknown Element_operation_type " + p.Element_operation_type);
    }
    return p;
}

AtmosMesh::AtmosMesh(const common::ProcContext& proc, const MeshParams& prm)
    : prm_(prm),
      elem_(prm.PolyOrder_h, prm.PolyOrder_v, prm.LumpedMassMatFlag),
      mesh_(prm.NprcX * prm.NeX, prm.NprcY * prm.NeY, prm.NeZ, prm.dom_xmin, prm.dom_xmax, prm.dom_ymin,
            prm.dom_ymax, prm.dom_zmin, prm.dom_zmax, prm.isPeriodicX, prm.isPeriodicY, prm.isPeriodicZ, elem_, 1,
            prm.NprcX, prm.NprcY, proc.nprocs, proc.myrank)
{
    if (prm.Element_operation_type == "TensorProd3D") {
        op_tp_ = std::make_unique<element::ElementOperationTensorProd3D>(elem_);
    } else {
        op_gen_ = std::make_unique<element::ElementOperationGeneral>(elem_);
    }

    // The vertical coordinate on a flat terrain (topography 0; Fortran Setup_vcoordinate).
    MeshField2D topo("topo", "m", mesh_.MeshRect2D());
    topo.UpdateDevice();
    data::MeshFieldCommRectDom2D comm(proc.comm, 1, 0, 0, mesh_.MeshRect2D());
    comm.Put({&topo}, 0);
    comm.Exchange();
    comm.Get({&topo}, 0);
    topo.UpdateHost();
    MeshField3D G13("G13", "1", mesh_), G23("G23", "1", mesh_), zlev("zlev", "m", mesh_), GsqrtV("GsqrtV", "1", mesh_);
    for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
        mesh::meshutil_vcoord::GetMetric(G13.Local(n).val(), G23.Local(n).val(), zlev.Local(n).val(),
                                         GsqrtV.Local(n).val(), topo.Local(n).val(), prm.dom_zmax,
                                         mesh::meshutil_vcoord::kTerrainFollowingID, mesh_.LocalMesh(n),
                                         mesh_.MeshRect2D().LocalMesh(n));
    }
    // the halos, as in Fortran (MeshTopography_SetVCoordinate)
    data::MeshFieldCommCubeDom3D comm3D(proc.comm, 4, 0, 0, mesh_);
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateDevice();
    comm3D.Put({&zlev, &GsqrtV, &G13, &G23}, 0);
    comm3D.Exchange();
    comm3D.Get({&zlev, &GsqrtV, &G13, &G23}, 0);
    for (auto* f : {&zlev, &GsqrtV, &G13, &G23}) f->UpdateHost();
    for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
        mesh_.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), G13.Local(n).val(),
                                     G23.Local(n).val());
    }
}

fd::ElemOpRef AtmosMesh::Op() const
{
    if (op_tp_) return fd::ElemOpRef{op_tp_.get()};
    return fd::ElemOpRef{op_gen_.get()};
}

//------------------------------------------------------------------------------
// AtmosVars

const VarInfo AtmosVars::kPrgInfo[kPrgNum] = {
    {"DDENS", "deviation of density", "kg/m3"}, {"THERM", "THERM", "-"},
    {"MOMZ", "momentum z", "kg/m2/s"},          {"MOMX", "momentum x", "kg/m2/s"},
    {"MOMY", "momentum y", "kg/m2/s"},
};
const VarInfo AtmosVars::kAuxInfo[kAuxNum] = {
    {"PRES_hyd", "hydrostatic part of pressure", "Pa"},
    {"DENS_hyd", "hydrostatic part of density", "kg/m3"},
    {"THERM_hyd", "hydrostatic part of THERM", "kg/m3"},
    {"PRES", "pressure", "Pa"},
    {"PT", "potential temperature", "K"},
    {"RTOT", "Total gas constant", "J/kg/K"},
    {"CVTOT", "Total heat capacity", "J/kg/K"},
    {"CPTOT", "Total heat capacity", "J/kg/K"},
    {"QDRY", "dry air", "kg/kg"},
    {"PRES_hyd_REF", "hydrostatic reference pressure", "Pa"},
};

AtmosVars::AtmosVars(const AtmosMesh& mesh) : mesh_(&mesh)
{
    const auto& m = mesh.Mesh();
    prg_.reserve(kPrgNum);
    aux_.reserve(kAuxNum);
    for (const auto& v : kPrgInfo) prg_.emplace_back(v.name, v.unit, m);
    for (const auto& v : kAuxInfo) aux_.emplace_back(v.name, v.unit, m);
    for (const char* n : {"DENS_tp", "MOMX_tp", "MOMY_tp", "MOMZ_tp", "RHOT_tp", "RHOH_p"}) tp_.emplace_back(n, "-", m);
}

fd::PrgVars AtmosVars::DynPrg() { return {prg_[DDENS], prg_[MOMX], prg_[MOMY], prg_[MOMZ], prg_[THERM]}; }
fd::AuxVars AtmosVars::DynAux()
{
    return {aux_[PRES_hyd], aux_[DENS_hyd], aux_[THERM_hyd], aux_[PRES_hyd_REF],
            aux_[PRES],     aux_[Rtot],     aux_[CVtot],     aux_[CPtot]};
}
fd::PhyTends AtmosVars::DynTends() const { return {tp_[0], tp_[1], tp_[2], tp_[3], tp_[4], tp_[5]}; }

void AtmosVars::SetDryAir()
{
    const Real rdry = Const().Rdry, cvdry = Const().CVdry, cpdry = Const().CPdry;
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const size_t ne = Sz(mesh_->Mesh().LocalMesh(n).Ne());
        const auto rt = aux_[Rtot].Local(n).DeviceData().val;
        const auto cv = aux_[CVtot].Local(n).DeviceData().val;
        const auto cp = aux_[CPtot].Local(n).DeviceData().val;
        const auto qd = aux_[Qdry].Local(n).DeviceData().val;
        utility::ParallelFor(rt.extent(0), ne, [=](size_t p, size_t ke) {
            rt(p, ke) = rdry;
            cv(p, ke) = cvdry;
            cp(p, ke) = cpdry;
            qd(p, ke) = 1.0;
        });
    }
    utility::Fence();
}

void AtmosVars::WriteRestart(file::FileRestartMeshFieldComponent& rst, MPI_Comm comm)
{
    CheckRange();
    rst.Create();
    MPI_Barrier(comm);
    constexpr int kDimXYZ = mesh::MeshBase3D::kDimTypeID_XYZ;
    int vid = 0;
    for (int i = 0; i < kPrgNum; ++i) rst.DefVar(prg_[Sz(i)], kPrgInfo[i].desc, vid++, kDimXYZ);
    for (int i = PRES_hyd; i <= DENS_hyd; ++i) rst.DefVar(aux_[Sz(i)], kAuxInfo[i].desc, vid++, kDimXYZ);
    rst.EndDef();
    vid = 0;
    for (int i = 0; i < kPrgNum; ++i) rst.WriteVar(vid++, prg_[Sz(i)]);
    for (int i = PRES_hyd; i <= DENS_hyd; ++i) rst.WriteVar(vid++, aux_[Sz(i)]);
    rst.Close();
}

void AtmosVars::ReadRestart(file::FileRestartMeshFieldComponent& rst)
{
    constexpr int kDimXYZ = mesh::MeshBase3D::kDimTypeID_XYZ;
    rst.Open();
    for (int i = 0; i < kPrgNum; ++i) rst.ReadVar(kDimXYZ, kPrgInfo[i].name, prg_[Sz(i)]);
    for (int i = PRES_hyd; i <= DENS_hyd; ++i) rst.ReadVar(kDimXYZ, kAuxInfo[i].name, aux_[Sz(i)]);
    rst.Close();

    SetDryAir();
    fd::nonhydro3d::CalcThermPhyd(aux_[THERM_hyd], aux_[PRES_hyd], aux_[DENS_hyd], false);
    MeshField3D dpres("DPRES", "Pa", mesh_->Mesh());
    fd::nonhydro3d::CalcPressure(aux_[PRES], dpres, prg_[DDENS], prg_[MOMX], prg_[MOMY], prg_[MOMZ], prg_[THERM],
                                 aux_[PRES_hyd], aux_[DENS_hyd], aux_[THERM_hyd], aux_[Rtot], aux_[CVtot],
                                 aux_[CPtot], false);
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const size_t ne = Sz(mesh_->Mesh().LocalMesh(n).Ne());
        const auto r = aux_[PRES_hyd_REF].Local(n).DeviceData().val;
        utility::ParallelFor(r.extent(0), ne, [=](size_t p, size_t ke) { r(p, ke) = 0.0; });
    }
    utility::Fence();
    CheckRange();
}

void AtmosVars::CalcDiagVar(const std::string& name, MeshField3D& out) const
{
    const auto& c = Const();
    const Real grav = c.GRAV, pre00 = c.PRE00, cvdry = c.CVdry;
    enum Kind { kDENS, kU, kV, kW, kT, kPT, kPRES_diff, kENGK, kENGP, kENGI, kENGT };
    Kind k;
    if (name == "DENS") k = kDENS;
    else if (name == "U") k = kU;
    else if (name == "V") k = kV;
    else if (name == "W") k = kW;
    else if (name == "T") k = kT;
    else if (name == "PT") k = kPT;
    else if (name == "PRES_diff") k = kPRES_diff;
    else if (name == "ENGK") k = kENGK;
    else if (name == "ENGP") k = kENGP;
    else if (name == "ENGI") k = kENGI;
    else if (name == "ENGT") k = kENGT;
    else throw std::invalid_argument("AtmosVars::CalcDiagVar: not supported: " + name);

    const auto edata = mesh_->Elem().DeviceData();
    const auto h2d = edata.IndexH2Dto3D;
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const auto& lc = mesh_->Mesh().LocalMesh(n);
        const auto m = lc.DeviceData();
        const auto ddens = prg_[DDENS].Local(n).DeviceData().val;
        const auto momx = prg_[MOMX].Local(n).DeviceData().val;
        const auto momy = prg_[MOMY].Local(n).DeviceData().val;
        const auto momz = prg_[MOMZ].Local(n).DeviceData().val;
        const auto pres = aux_[PRES].Local(n).DeviceData().val;
        const auto presh = aux_[PRES_hyd].Local(n).DeviceData().val;
        const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
        const auto rtot = aux_[Rtot].Local(n).DeviceData().val;
        const auto cptot = aux_[CPtot].Local(n).DeviceData().val;
        const auto qdry = aux_[Qdry].Local(n).DeviceData().val;
        const auto v = out.Local(n).DeviceData().val;
        utility::ParallelFor(v.extent(0), Sz(lc.Ne()), [=](size_t p, size_t ke) {
            const Real dens = ddens(p, ke) + densh(p, ke);
            Real engk = 0.0;
            if (k == kENGK || k == kENGT) {
                const size_t ke2D = static_cast<size_t>(m.EMap3Dto2D(ke));
                const size_t p2D = static_cast<size_t>(h2d(p));
                const Real G_11 = m.G_ij(p2D, ke2D, 0, 0);
                const Real G_12 = m.G_ij(p2D, ke2D, 0, 1);
                const Real G_22 = m.G_ij(p2D, ke2D, 1, 1);
                const Real mom_u1 = G_11 * momx(p, ke) + G_12 * momy(p, ke);
                const Real mom_u2 = G_12 * momx(p, ke) + G_22 * momy(p, ke);
                engk = 0.5 * (momx(p, ke) * mom_u1 + momy(p, ke) * mom_u2 + momz(p, ke) * momz(p, ke)) / dens;
            }
            switch (k) {
                case kDENS: v(p, ke) = dens; break;
                case kU: v(p, ke) = momx(p, ke) / dens; break;
                case kV: v(p, ke) = momy(p, ke) / dens; break;
                case kW: v(p, ke) = momz(p, ke) / dens; break;
                case kT: v(p, ke) = pres(p, ke) / (rtot(p, ke) * dens); break;
                case kPT:
                    v(p, ke) = pres(p, ke) / (rtot(p, ke) * dens) *
                               std::pow(pre00 / pres(p, ke), rtot(p, ke) / cptot(p, ke));
                    break;
                case kPRES_diff: v(p, ke) = pres(p, ke) - presh(p, ke); break;
                case kENGK: v(p, ke) = engk; break;
                case kENGP: v(p, ke) = dens * grav * m.zlev(p, ke); break;
                case kENGI: v(p, ke) = qdry(p, ke) * pres(p, ke) / rtot(p, ke) * cvdry; break;
                case kENGT: {
                    const Real engi = qdry(p, ke) * pres(p, ke) / rtot(p, ke) * cvdry;
                    v(p, ke) = engk + engi + dens * grav * m.pos_en(p, ke, 2);
                    break;
                }
            }
        });
    }
    utility::Fence();
}

void AtmosVars::CheckRange() const
{
    struct Range {
        int id;
        Real vmin, vmax;
    };
    const Range ranges[] = {{DDENS, -1.0, 1.0}, {MOMZ, -200.0, 200.0}, {MOMX, -200.0, 200.0}, {MOMY, -200.0, 200.0}};
    for (const auto& r : ranges) {
        auto& f = const_cast<MeshField3D&>(prg_[Sz(r.id)]);
        f.UpdateHost();
        for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
            const auto v = f.Local(n).val();
            const size_t ne = Sz(mesh_->Mesh().LocalMesh(n).Ne());
            for (size_t ke = 0; ke < ne; ++ke) {
                for (size_t p = 0; p < v.extent(0); ++p) {
                    const Real x = v(p, ke);
                    if (!(x >= r.vmin && x <= r.vmax)) {  // also NaN
                        std::ostringstream os;
                        os << "invalid value: " << kPrgInfo[r.id].name << " = " << x << " at (p, ke, lcdomID) = ("
                           << p << ", " << ke << ", " << n << ")";
                        throw std::runtime_error(os.str());
                    }
                }
            }
        }
    }
}

}  // namespace atm
}  // namespace FElibSample
