/*
 * @par Description
 * See atmos_vars.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_vars.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
namespace fd = FElib::fluid_dyn_solver;
using common::Const;
using data::MeshField3D;
using data::VariableInfo;
using file::FileHistoryMeshField;
using file::FileMonitorMeshField;
using std::size_t;

namespace {

size_t Sz(int n) { return static_cast<size_t>(n); }

// The variables (scale_atm_dyn_dgm_nonhydro3d_common.F90: PRGVAR_VARINFO, AUXVAR_VARINFO, PHYTEND_VARINFO)
using V = AtmosVars;
std::vector<VariableInfo> PrgInfo()
{
    return {{V::DDENS, "DDENS", "deviation of density", "kg/m3", 3, "XYZ", "air_density"},
            {V::THERM, "THERM", "THERM", "-", 3, "XYZ", ""},
            {V::MOMZ, "MOMZ", "momentum z", "kg/m2/s", 3, "XYZ", "northward_mass_flux_of_air"},
            {V::MOMX, "MOMX", "momentum x", "kg/m2/s", 3, "XYZ", "upward_mass_flux_of_air"},
            {V::MOMY, "MOMY", "momentum y", "kg/m2/s", 3, "XYZ", "eastward_mass_flux_of_air"}};
}
std::vector<VariableInfo> AuxInfo()
{
    return {{V::PRES_hyd, "PRES_hyd", "hydrostatic part of pressure", "Pa", 3, "XYZ", ""},
            {V::DENS_hyd, "DENS_hyd", "hydrostatic part of density", "kg/m3", 3, "XYZ", ""},
            {V::THERM_hyd, "THERM_hyd", "hydrostatic part of THERM", "kg/m3", 3, "XYZ", ""},
            {V::PRES, "PRES", "pressure", "Pa", 3, "XYZ", "air_pressure"},
            {V::PT, "PT", "potential temperature", "K", 3, "XYZ", "potential_temperature"},
            {V::Rtot, "RTOT", "Total gas constant", "J/kg/K", 3, "XYZ", ""},
            {V::CVtot, "CVTOT", "Total heat capacity", "J/kg/K", 3, "XYZ", ""},
            {V::CPtot, "CPTOT", "Total heat capacity", "J/kg/K", 3, "XYZ", ""},
            {V::Qdry, "QDRY", "dry air", "kg/kg", 3, "XYZ", ""},
            {V::PRES_hyd_REF, "PRES_hyd_REF", "hydrostatic reference pressure", "Pa", 3, "XYZ", ""}};
}
std::vector<VariableInfo> PhyTendInfo()
{
    return {{V::DENS_tp, "DENS_tp", "DENS_tp", "kg/m3/s", 3, "XYZ", "tendency of physical process for DENS"},
            {V::MOMX_tp, "MOMX_tp", "MOMX_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMX"},
            {V::MOMY_tp, "MOMY_tp", "MOMY_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMY"},
            {V::MOMZ_tp, "MOMZ_tp", "MOMZ_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMZ"},
            {V::RHOT_tp, "RHOT_tp", "RHOT_tp", "kg/m3.K/s", 3, "XYZ", "tendency of physical process for RHOT"},
            {V::RHOH_p, "RHOH_p", "RHOH_p", "kg/m3.J/s", 3, "XYZ", "heating of physical process for THERM"}};
}

//! The tracers registered to the SCALE library.
std::vector<VariableInfo> TracerVarInfo()
{
    std::vector<VariableInfo> l;
    for (int iq = 0; iq < common::TracerNum(); ++iq) {
        const auto t = common::TracerGet(iq);
        l.push_back({iq, t.name, t.desc, t.unit, 3, "XYZ", ""});
    }
    return l;
}
//! The precipitation (ATMOS_AUXVARS2D_VINFO, and ATMOS_DIAGVARS2D_VINFO of mod_atmos_vars.F90)
std::vector<VariableInfo> Aux2DInfo()
{
    return {{V::PREC, "PREC", "surface precipitaion flux", "kg/m2/s", 2, "XY", "precipitation_flux"},
            {V::PREC_ENGI, "PREC_ENGI", "internal energy of precipitation", "J/m2", 2, "XY", ""},
            {V::RAIN, "RAIN", "surface rain flux", "kg/m2/s", 2, "XY", "rainfall_flux"},
            {V::SNOW, "SNOW", "surface snow flux", "kg/m2/s", 2, "XY", "snowfall_flux"}};
}
//! Their tendencies by the physics (atm_dyn_dgm_nonhydro3d_common_setup_variables).
std::vector<VariableInfo> TracerTendInfo()
{
    auto l = TracerVarInfo();
    for (auto& v : l) {
        v.NAME += "_tp";
        v.DESC = "tendency of physical process for " + v.DESC;
        v.UNIT += "/s";
    }
    return l;
}

//! Fills the halos of the fields, which are all the slots of comm.
void ExchangeHalo(data::MeshFieldCommBase& comm, const std::vector<data::MeshFieldBase*>& fields)
{
    comm.Put({fields.begin(), fields.end()}, 0);
    comm.Exchange();
    comm.Get(fields, 0);
}

//! A diagnostic variable for the output: name, description and unit.
struct DiagInfo {
    const char* name;
    const char* desc;
    const char* unit;
};
// ATMOS_DIAGVARS3D_VINFO of mod_atmos_vars.F90, without QDRY (an auxiliary variable)
const DiagInfo kHistDiag[] = {
    {"DENS", "density", "kg/m3"},          {"U", "velocity u", "m/s"},
    {"V", "velocity v", "m/s"},            {"W", "velocity w", "m/s"},
    {"T", "temperature", "K"},             {"Umet", "eastward velocity", "m/s"},
    {"Vmet", "northward velocity", "m/s"}, {"RH", "relative humidity(liq)", "%"},
    {"ENGT", "total energy", "J/m3"},      {"ENGP", "potential energy", "J/m3"},
    {"ENGK", "kinetic energy", "J/m3"},    {"ENGI", "internal energy", "J/m3"},
};
const DiagInfo kMonitDiag[] = {
    {"ENGT", "total     energy", "J"},
    {"ENGP", "potential energy", "J"},
    {"ENGK", "kinetic   energy", "J"},
    {"ENGI", "internal  energy", "J"},
};

}  // namespace

std::vector<fd::TracerSpec> RegisteredTracers()
{
    std::vector<fd::TracerSpec> l;
    for (int iq = 0; iq < common::TracerNum(); ++iq) {
        const auto t = common::TracerGet(iq);
        l.push_back({t.name, t.attr.advc != 0, {t.attr.mass != 0, t.attr.R, t.attr.CV, t.attr.CP}});
    }
    return l;
}

atmosphere::SaturationParams ReadSaturationParams(const std::string& conf)
{
    atmosphere::SaturationParams p;
    common::Namelist::FromFile(conf).ReadGroup(
        "PARAM_ATMOS_SATURATION",
        {{"ATMOS_SATURATION_ULIMIT_TEMP", p.ULIMIT_TEMP}, {"ATMOS_SATURATION_LLIMIT_TEMP", p.LLIMIT_TEMP}});
    return p;
}

void AddTendency(MeshField3D& to, const MeshField3D& t)
{
    for (int n = 0; n < to.LocalMeshNum(); ++n) {
        const auto d = to.Local(n).DeviceData().val;
        const auto s = t.Local(n).DeviceData().val;
        utility::ParallelFor(d.extent(0), Sz(to.Local(n).Mesh().Ne()),
                             [=](size_t p, size_t ke) { d(p, ke) = d(p, ke) + s(p, ke); });
    }
}

AtmosVars::AtmosVars(const AtmosMesh& mesh, const std::string& conf, const atmosphere::HydrometeorTable& hydro,
                     file::FileRestartMeshField& restart)
    : mesh_(&mesh),
      prg_(mesh.Mesh(), PrgInfo()),
      aux_(mesh.Mesh(), AuxInfo()),
      tp_(mesh.Mesh(), PhyTendInfo()),
      trc_(mesh.Mesh(), TracerVarInfo()),
      trc_tp_(mesh.Mesh(), TracerTendInfo()),
      aux2d_(mesh.Mesh().Mesh2D(), Aux2DInfo()),
      iq_qv_(trc_.Find("QV")),
      saturation_(hydro.Type(), ReadSaturationParams(conf)),
      work_("tmp_field", "", mesh.Mesh()),
      restart_(restart, "ATMOS", kPrgNum + kAuxNum + trc_.Num(), mesh.Mesh())
{
    bool CHECK_RANGE = false, CHECK_TOTAL = false;
    std::string PHY_PREPROC_FILE_BASENAME = "phy_preoperation";  // used only by the physics
    common::ReadNamelist(conf, "PARAM_ATMOS_VARS",
                         {{"PHY_PREPROC_FILE_BASENAME", PHY_PREPROC_FILE_BASENAME},
                          {"CHECK_RANGE", CHECK_RANGE},
                          {"CHECK_TOTAL", CHECK_TOTAL},
                          {"PRES_CHECK_MIN", pres_check_min_},
                          {"PRES_CHECK_MAX", pres_check_max_},
                          {"TEMP_CHECK_MIN", temp_check_min_},
                          {"TEMP_CHECK_MAX", temp_check_max_}},
                         "AtmosVars_Init");
    if (CHECK_TOTAL) throw std::invalid_argument("PARAM_ATMOS_VARS: CHECK_TOTAL is not supported");
    if (pres_check_min_ > pres_check_max_ || temp_check_min_ > temp_check_max_) {
        throw std::invalid_argument("PARAM_ATMOS_VARS: the lower limit of PRES or TEMP is larger than the upper limit");
    }
    if (common::Namelist::FromFile(conf).HasGroup("PARAM_ATMOS_VARS_RESTART")) {
        throw std::invalid_argument("PARAM_ATMOS_VARS_RESTART is not supported (use PARAM_RESTART)");
    }
    check_range_ = CHECK_RANGE;
    for (const auto& t : RegisteredTracers()) {
        trc_thermo_.push_back(t.thermo);
        moist_ = moist_ || !t.thermo.IsPassive();
    }
    for (int iq = 0; iq < trc_.Num(); ++iq) trc_attr_.push_back(common::TracerGet(iq).attr);
}

fd::PrgVars AtmosVars::DynPrg() { return {prg_[DDENS], prg_[MOMX], prg_[MOMY], prg_[MOMZ], prg_[THERM]}; }
fd::AuxVars AtmosVars::DynAux()
{
    return {aux_[PRES_hyd], aux_[DENS_hyd], aux_[THERM_hyd], aux_[PRES_hyd_REF],
            aux_[PRES],     aux_[Rtot],     aux_[CVtot],     aux_[CPtot]};
}
fd::PhyTends AtmosVars::DynTends() const
{
    return {tp_[DENS_tp], tp_[MOMX_tp], tp_[MOMY_tp], tp_[MOMZ_tp], tp_[RHOT_tp], tp_[RHOH_p]};
}

void AtmosVars::SetPrecipitation(const data::MeshField2D& rain, const data::MeshField2D& snow,
                                 const data::MeshField2D& engi)
{
    for (int n = 0; n < rain.LocalMeshNum(); ++n) {
        const auto r = rain.Local(n).DeviceData().val, s = snow.Local(n).DeviceData().val;
        const auto e = engi.Local(n).DeviceData().val;
        const auto prec = aux2d_[PREC].Local(n).DeviceData().val;
        const auto prec_engi = aux2d_[PREC_ENGI].Local(n).DeviceData().val;
        const auto vr = aux2d_[RAIN].Local(n).DeviceData().val, vs = aux2d_[SNOW].Local(n).DeviceData().val;
        utility::ParallelFor(prec.extent(0), Sz(rain.Local(n).Mesh().Ne()), [=](size_t p, size_t ke) {
            prec(p, ke) = r(p, ke) + s(p, ke);
            prec_engi(p, ke) = e(p, ke);
            vr(p, ke) = r(p, ke);
            vs(p, ke) = s(p, ke);
        });
    }
    utility::Fence();
}

void AtmosVars::SetupPhysics()
{
    phy_comm_.emplace();
    phy_comm_->prg = mesh_->MakeComm(3, 1, 0);
    if (trc_.Num() > 0) phy_comm_->trc = mesh_->MakeComm(trc_.Num(), 0, 0);
    phy_comm_->aux = mesh_->MakeComm(2, 0, 0);
    phy_comm_->heat = mesh_->MakeComm(4, 0, 0);
}

void AtmosVars::UpdateDiagnostics()
{
    if (moist_) CalcSpecificHeat();
    if (!phy_comm_) return;
    CalcDiagVar("PT", aux_[PT]);
    ExchangeHalo(*phy_comm_->aux, {&aux_[PRES], &aux_[PT]});
    if (moist_) ExchangeHalo(*phy_comm_->heat, {&aux_[Rtot], &aux_[CVtot], &aux_[CPtot], &aux_[Qdry]});
}

void AtmosVars::ExchangeForPhysics()
{
    if (!phy_comm_) return;
    common::ProfScope prof("ATM_exchange_prgv", 2);
    ExchangeHalo(*phy_comm_->prg, {&prg_[DDENS], &prg_[THERM], &prg_[MOMZ], &prg_[MOMX], &prg_[MOMY]});
    if (!phy_comm_->trc) return;
    std::vector<data::MeshFieldBase*> trc;
    for (auto& q : trc_) trc.push_back(&q);
    ExchangeHalo(*phy_comm_->trc, trc);
}

void AtmosVars::RegisterOutput()
{
    for (int i = 0; i < kPrgNum; ++i) {
        prg_.RegisterHistory(i);
        prg_.RegisterMonitor(i, "ATM3D");
    }
    for (int iq = 0; iq < trc_.Num(); ++iq) {
        trc_.RegisterHistory(iq);
        trc_.RegisterMonitor(iq, "ATM3D");
    }
    for (int i = 0; i < kAuxNum; ++i) aux_.RegisterHistory(i);
    for (int i = 0; i < kAux2DNum; ++i) aux2d_.RegisterHistory(i);
    for (int i = 0; i < kPhyTendNum; ++i) tp_.RegisterHistory(i);
    for (int iq = 0; iq < trc_tp_.Num(); ++iq) trc_tp_.RegisterHistory(iq);
    // only the items requested in the configuration file have an ID > 0
    for (const auto& d : kHistDiag) {
        const int id = FileHistoryMeshField::Reg(d.name, d.desc, d.unit, "XYZ");
        if (id > 0) hist_diag_.push_back({d.name, id});
    }
    monit_qtot_ = FileMonitorMeshField::Reg("QTOT", "water mass", "kg", "ATM3D");
    for (const auto& d : kMonitDiag) {
        const int id = FileMonitorMeshField::Reg(d.name, d.desc, d.unit, "ATM3D");
        if (id > 0) monit_diag_.push_back({d.name, id});
    }
}

void AtmosVars::History(const FileHistoryMeshField& hist)
{
    // Without the physics, PT is computed only for the output (the other auxiliary variables are up to date).
    const int id_pt = aux_[PT].HistID();
    if (!phy_comm_ && id_pt > 0 && FileHistoryMeshField::Query(id_pt)) CalcDiagVar("PT", aux_[PT]);
    prg_.PutHistory(hist);
    trc_.PutHistory(hist);
    aux_.PutHistory(hist);
    aux2d_.PutHistory(hist);
    tp_.PutHistory(hist);
    trc_tp_.PutHistory(hist);
    for (const auto& d : hist_diag_) {
        if (!FileHistoryMeshField::Query(d.id)) continue;
        CalcDiagVar(d.name, work_);
        hist.Put(d.id, work_);
    }
}

void AtmosVars::Monitor()
{
    prg_.PutMonitor();
    for (const auto& q : trc_) {
        if (q.MonitorID() <= 0) continue;
        CalcTracerDens(q, work_);  // the monitor of a tracer is its mass
        FileMonitorMeshField::Put(q.MonitorID(), work_);
    }
    if (monit_qtot_ > 0) {
        CalcTotalWater(work_);
        FileMonitorMeshField::Put(monit_qtot_, work_);
    }
    for (const auto& d : monit_diag_) {
        CalcDiagVar(d.name, work_);
        FileMonitorMeshField::Put(d.id, work_);
    }
}

void AtmosVars::CalcTracerDens(const MeshField3D& q, MeshField3D& out) const
{
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const auto ddens = prg_[DDENS].Local(n).DeviceData().val;
        const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
        const auto qv = q.Local(n).DeviceData().val;
        const auto v = out.Local(n).DeviceData().val;
        utility::ParallelFor(v.extent(0), Sz(mesh_->Mesh().LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            v(p, ke) = (densh(p, ke) + ddens(p, ke)) * qv(p, ke);
        });
    }
    utility::Fence();
}

void AtmosVars::CalcTotalWater(MeshField3D& out) const
{
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const auto ddens = prg_[DDENS].Local(n).DeviceData().val;
        const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
        const auto qd = aux_[Qdry].Local(n).DeviceData().val;
        const auto v = out.Local(n).DeviceData().val;
        utility::ParallelFor(v.extent(0), Sz(mesh_->Mesh().LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            v(p, ke) = (densh(p, ke) + ddens(p, ke)) * (1.0 - qd(p, ke));
        });
    }
    utility::Fence();
}

void AtmosVars::AddTracerEnergy(MeshField3D& out) const
{
    for (int iq = 0; iq < trc_.Num(); ++iq) {
        const Real cv = trc_attr_[Sz(iq)].CV, engi0 = trc_attr_[Sz(iq)].ENGI0;
        if (cv == 0.0 && engi0 == 0.0) continue;
        for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
            const auto ddens = prg_[DDENS].Local(n).DeviceData().val;
            const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
            const auto pres = aux_[PRES].Local(n).DeviceData().val;
            const auto rtot = aux_[Rtot].Local(n).DeviceData().val;
            const auto q = trc_[iq].Local(n).DeviceData().val;
            const auto v = out.Local(n).DeviceData().val;
            utility::ParallelFor(v.extent(0), Sz(mesh_->Mesh().LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
                v(p, ke) += q(p, ke) * (pres(p, ke) / rtot(p, ke) * cv + (ddens(p, ke) + densh(p, ke)) * engi0);
            });
        }
    }
}

void AtmosVars::CalcRH(MeshField3D& out) const
{
    const Real rvap = Const().Rvap;
    const auto sat = saturation_;
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const size_t ne = Sz(mesh_->Mesh().LocalMesh(n).Ne());
        const auto v = out.Local(n).DeviceData().val;
        if (iq_qv_ < 0) {
            utility::ParallelFor(v.extent(0), ne, [=](size_t p, size_t ke) { v(p, ke) = 0.0; });
            continue;
        }
        const auto ddens = prg_[DDENS].Local(n).DeviceData().val;
        const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
        const auto pres = aux_[PRES].Local(n).DeviceData().val;
        const auto rtot = aux_[Rtot].Local(n).DeviceData().val;
        const auto qv = trc_[iq_qv_].Local(n).DeviceData().val;
        utility::ParallelFor(v.extent(0), ne, [=](size_t p, size_t ke) {
            const Real dens = ddens(p, ke) + densh(p, ke), temp = pres(p, ke) / (rtot(p, ke) * dens);
            v(p, ke) = dens * qv(p, ke) / sat.PsatLiq(temp) * rvap * temp * 100.0;
        });
    }
    utility::Fence();
}

void AtmosVars::CalcSpecificHeat()
{
    std::vector<const MeshField3D*> q;
    for (const auto& f : trc_) q.push_back(&f);
    atmosphere::CalcSpecificHeat(aux_[Qdry], aux_[Rtot], aux_[CVtot], aux_[CPtot], q, trc_thermo_);
}

void AtmosVars::ClearTendencies()
{
    for (auto* set : {&tp_, &trc_tp_}) {
        for (auto& f : *set) {
            for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
                const auto v = f.Local(n).DeviceData().val;
                utility::ParallelFor(v.extent(0), Sz(mesh_->Mesh().LocalMesh(n).Ne()),
                                     [=](size_t p, size_t ke) { v(p, ke) = 0.0; });
            }
        }
    }
    utility::Fence();
}

void AtmosVars::WriteRestartPrep(MPI_Comm comm)
{
    CheckRange();
    restart_.Create();
    MPI_Barrier(comm);
    constexpr int kDimXYZ = mesh::MeshBase3D::kDimTypeID_XYZ;
    int vid = 0;
    for (int i = 0; i < kPrgNum; ++i) restart_.DefVar(prg_[i], prg_.Info(i).DESC, vid++, kDimXYZ);
    for (int i = PRES_hyd; i <= DENS_hyd; ++i) restart_.DefVar(aux_[i], aux_.Info(i).DESC, vid++, kDimXYZ);
    for (int iq = 0; iq < trc_.Num(); ++iq) restart_.DefVar(trc_[iq], trc_.Info(iq).DESC, vid++, kDimXYZ);
}

void AtmosVars::WriteRestart()
{
    restart_.EndDef();
    int vid = 0;
    for (int i = 0; i < kPrgNum; ++i) restart_.WriteVar(vid++, prg_[i]);
    for (int i = PRES_hyd; i <= DENS_hyd; ++i) restart_.WriteVar(vid++, aux_[i]);
    for (const auto& q : trc_) restart_.WriteVar(vid++, q);
}

void AtmosVars::ReadRestart()
{
    constexpr int kDimXYZ = mesh::MeshBase3D::kDimTypeID_XYZ;
    restart_.Open();
    for (int i = 0; i < kPrgNum; ++i) restart_.ReadVar(kDimXYZ, prg_.Info(i).NAME, prg_[i]);
    for (int i = PRES_hyd; i <= DENS_hyd; ++i) restart_.ReadVar(kDimXYZ, aux_.Info(i).NAME, aux_[i]);
    for (int iq = 0; iq < trc_.Num(); ++iq) restart_.ReadVar(kDimXYZ, trc_.Info(iq).NAME, trc_[iq]);
    restart_.Close();

    // The auxiliary variables from the data of the restart file
    CalcSpecificHeat();
    CalcThermHyd();
    CalcPressure();
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const size_t ne = Sz(mesh_->Mesh().LocalMesh(n).Ne());
        const auto r = aux_[PRES_hyd_REF].Local(n).DeviceData().val;
        utility::ParallelFor(r.extent(0), ne, [=](size_t p, size_t ke) { r(p, ke) = 0.0; });
    }
    utility::Fence();
    CheckRange();

    UpdateDiagnostics();
    if (phy_comm_ && !moist_) {
        ExchangeHalo(*phy_comm_->heat, {&aux_[Rtot], &aux_[CVtot], &aux_[CPtot], &aux_[Qdry]});
    }
}

void AtmosVars::CalcThermHyd()
{
    fd::nonhydro3d::CalcThermPhyd(aux_[THERM_hyd], aux_[PRES_hyd], aux_[DENS_hyd], false);
}

void AtmosVars::CalcPressure()
{
    MeshField3D dpres("DPRES", "Pa", mesh_->Mesh());
    fd::nonhydro3d::CalcPressure(aux_[PRES], dpres, prg_[DDENS], prg_[MOMX], prg_[MOMY], prg_[MOMZ], prg_[THERM],
                                 aux_[PRES_hyd], aux_[DENS_hyd], aux_[THERM_hyd], aux_[Rtot], aux_[CVtot],
                                 aux_[CPtot], false);
}

void AtmosVars::CalcDiagVar(const std::string& name, MeshField3D& out) const
{
    if (name == "Umet" || name == "Vmet") {
        using Comp = AtmosMesh::MetComponent;
        mesh_->CalcUVmet(prg_[MOMX], prg_[MOMY], name == "Umet" ? Comp::kEastward : Comp::kNorthward, out);
        for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
            const auto ddens = prg_[DDENS].Local(n).DeviceData().val;
            const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
            const auto v = out.Local(n).DeviceData().val;
            utility::ParallelFor(v.extent(0), Sz(mesh_->Mesh().LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
                v(p, ke) = v(p, ke) / (ddens(p, ke) + densh(p, ke));
            });
        }
        utility::Fence();
        return;
    }
    if (name == "RH") {
        CalcRH(out);
        return;
    }
    const auto& c = Const();
    const Real grav = c.GRAV, pre00 = c.PRE00, cvdry = c.CVdry, cpdry = c.CPdry, rdry = c.Rdry;
    enum Kind { kDENS, kU, kV, kW, kT, kPT, kPT_diff, kPRES_diff, kENGK, kENGP, kENGI, kENGT };
    Kind k;
    if (name == "DENS") k = kDENS;
    else if (name == "U") k = kU;
    else if (name == "V") k = kV;
    else if (name == "W") k = kW;
    else if (name == "T") k = kT;
    else if (name == "PT") k = kPT;
    else if (name == "PT_diff") k = kPT_diff;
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
                case kPT_diff:
                    v(p, ke) = pres(p, ke) / (rtot(p, ke) * dens) *
                                   std::pow(pre00 / pres(p, ke), rtot(p, ke) / cptot(p, ke)) -
                               pre00 / rdry * std::pow(presh(p, ke) / pre00, cvdry / cpdry) / densh(p, ke);
                    break;
                case kPRES_diff: v(p, ke) = pres(p, ke) - presh(p, ke); break;
                case kENGK: v(p, ke) = engk; break;
                case kENGP: v(p, ke) = dens * grav * m.zlev(p, ke); break;
                case kENGI: v(p, ke) = qdry(p, ke) * pres(p, ke) / rtot(p, ke) * cvdry; break;
                case kENGT: {
                    const Real engi = qdry(p, ke) * pres(p, ke) / rtot(p, ke) * cvdry;
                    v(p, ke) = engk + engi + dens * grav * m.zlev(p, ke);
                    break;
                }
            }
        });
    }
    if (k == kENGI || k == kENGT) AddTracerEnergy(out);
    utility::Fence();
}

void AtmosVars::CheckRange() const
{
    struct Range {
        int id;
        Real vmin, vmax;
    };
    const Range ranges[] = {{DDENS, -1.0, 1.0}, {MOMZ, -200.0, 200.0}, {MOMX, -200.0, 200.0}, {MOMY, -200.0, 200.0}};
    const Real pres_min = pres_check_min_, pres_max = pres_check_max_;
    const Real temp_min = temp_check_min_, temp_max = temp_check_max_;

    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const size_t ne = Sz(mesh_->Mesh().LocalMesh(n).Ne());

        // First count the invalid nodes on the device, without copying the fields to the
        // host (as VALCHECK_3D of SCALE). The conditions are written with the negation, so
        // that NaN is also counted.
        const auto v0 = prg_[ranges[0].id].Local(n).DeviceData().val;
        const auto v1 = prg_[ranges[1].id].Local(n).DeviceData().val;
        const auto v2 = prg_[ranges[2].id].Local(n).DeviceData().val;
        const auto v3 = prg_[ranges[3].id].Local(n).DeviceData().val;
        const auto pres = aux_[PRES].Local(n).DeviceData().val;
        const auto rtot = aux_[Rtot].Local(n).DeviceData().val;
        const auto densh = aux_[DENS_hyd].Local(n).DeviceData().val;
        const Range r0 = ranges[0], r1 = ranges[1], r2 = ranges[2], r3 = ranges[3];
        const size_t np = v0.extent(0);
        const size_t invalid = utility::ParallelCount(np, ne, [=](size_t p, size_t ke) {
            const bool ok0 = v0(p, ke) >= r0.vmin && v0(p, ke) <= r0.vmax;
            const bool ok1 = v1(p, ke) >= r1.vmin && v1(p, ke) <= r1.vmax;
            const bool ok2 = v2(p, ke) >= r2.vmin && v2(p, ke) <= r2.vmax;
            const bool ok3 = v3(p, ke) >= r3.vmin && v3(p, ke) <= r3.vmax;
            const Real pr = pres(p, ke), temp = pr / (rtot(p, ke) * (v0(p, ke) + densh(p, ke)));
            const bool ok4 = pr >= pres_min && pr <= pres_max && temp >= temp_min && temp <= temp_max;
            return !(ok0 && ok1 && ok2 && ok3 && ok4);
        });
        if (invalid == 0) continue;

        // There is one: find the first on the host for the message.
        const auto find = [&](MeshField3D& f, const std::string& name, Real vmin, Real vmax) {
            f.UpdateHost();
            const auto v = f.Local(n).val();
            for (size_t ke = 0; ke < ne; ++ke) {
                for (size_t p = 0; p < np; ++p) {
                    const Real x = v(p, ke);
                    if (x >= vmin && x <= vmax) continue;
                    std::ostringstream os;
                    os << "invalid value: " << name << " = " << x << " at (p, ke, lcdomID) = (" << p
                       << ", " << ke << ", " << n << ")";
                    throw std::runtime_error(os.str());
                }
            }
        };
        for (const auto& r : ranges) find(const_cast<MeshField3D&>(prg_[r.id]), prg_.Info(r.id).NAME, r.vmin, r.vmax);
        find(const_cast<MeshField3D&>(aux_[PRES]), "PRES", pres_min, pres_max);
        MeshField3D temp("T", "K", mesh_->Mesh());
        CalcDiagVar("T", temp);
        find(temp, "T", temp_min, temp_max);
        throw std::logic_error("AtmosVars::CheckRange: invalid values on the device, but not on the host");
    }
}

}  // namespace ScaleDG
