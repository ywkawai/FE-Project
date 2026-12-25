/*
 * @par Description
 * See atmos_phy_tb.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "atmos/atmos_phy_tb.hpp"

#include <optional>
#include <stdexcept>

#include "atmos/atmos_mesh_rm.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
namespace tb = FElib::turbulence;
using common::Const;
using common::ProfScope;
using common::ReadNamelist;
using data::MeshField3D;
using std::size_t;

namespace {

//! PARAM_ATMOS_PHY_TB and the parameters of the scheme. Registers the process ATMOS_PHY_TB.
tb::DriverTbParams ReadTbParams(const std::string& conf, common::TimeManagerComponent& tm, int& process_id)
{
    tb::DriverTbParams p;
    double TIME_DT = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC", PostGLFilter_Type = "None";
    int PostGLFilter_Nnodeh1D_reconst = -1;     // only for the quasi-global filter
    double PostGLFilter_GaussinWidthFac = 1.5;  // the same
    ReadNamelist(conf, "PARAM_ATMOS_PHY_TB",
                 {{"TIME_DT", TIME_DT}, {"TIME_DT_UNIT", TIME_DT_UNIT}, {"TB_TYPE", p.tb_type},
                  {"PostGLFilter_Type", PostGLFilter_Type},
                  {"PostGLFilter_Nnodeh1D_reconst", PostGLFilter_Nnodeh1D_reconst},
                  {"PostGLFilter_GaussinWidthFac", PostGLFilter_GaussinWidthFac},
                  {"PostModalFilter_ALPHA_h", p.mf_h.alpha}, {"PostModalFilter_EtaC_h", p.mf_h.etac},
                  {"PostModalFilter_ORDER_h", p.mf_h.order}, {"PostModalFilter_ALPHA_v", p.mf_v.alpha},
                  {"PostModalFilter_ORDER_v", p.mf_v.order}},
                 "ATMOS_PHY_TB_setup");
    if (PostGLFilter_Type != "None" && PostGLFilter_Type != "ModalFilter") {
        throw std::invalid_argument("PARAM_ATMOS_PHY_TB: PostGLFilter_Type is not supported: " + PostGLFilter_Type);
    }
    p.modal_filter_flag = p.mf_h.alpha > 0.0 || p.mf_v.alpha > 0.0;

    std::optional<double> dt;
    if (TIME_DT != Const().UNDEF8) dt = common::CalendarUnitToSec(TIME_DT, TIME_DT_UNIT);
    process_id = tm.RegistProcess("ATMOS_PHY_TB", dt);

    if (p.tb_type == "DNS") {
        ReadNamelist(conf, "PARAM_ATMOS_PHY_TB_DGM_DNS", {{"DNS_NU", p.dns.nu}, {"DNS_MU", p.dns.mu}},
                     "ATMOS_PHY_TB_dgm_dns_setup");
    } else if (p.tb_type == "SMAGORINSKY") {
        ReadNamelist(conf, "PARAM_ATMOS_PHY_TB_DGM_SMG",
                     {{"Cs", p.smg.Cs}, {"NU_MAX", p.smg.nu_max}, {"filter_fac", p.smg.filter_fac},
                      {"consistent_tke", p.smg.consistent_tke}},
                     "ATMOS_PHY_TB_dgm_smg_setup");
    }
    return p;
}

std::vector<fluid_dyn_solver::TracerSpec> Tracers()
{
    std::vector<fluid_dyn_solver::TracerSpec> l;
    for (int iq = 0; iq < common::TracerNum(); ++iq) {
        const auto t = common::TracerGet(iq);
        l.push_back({t.name, t.attr.advc != 0, t.attr.mass != 0});
    }
    return l;
}

std::vector<data::VariableInfo> TendInfo()
{
    std::vector<data::VariableInfo> l;
    for (int iq = 0; iq < common::TracerNum(); ++iq) {
        const auto t = common::TracerGet(iq);
        l.push_back({iq, t.name, t.desc, t.unit, 3, "XYZ", ""});
    }
    return tb::TbTendInfo(l);
}

const mesh::MeshCubeDom3D& RegionalMesh(const AtmosMesh& mesh)
{
    if (const auto* rm = dynamic_cast<const AtmosMeshRM*>(&mesh)) return rm->Mesh();
    throw std::invalid_argument("ATMOS_PHY_TB_DO: the turbulence is not supported yet on the global mesh");
}

}  // namespace

AtmosPhyTb::AtmosPhyTb(const common::ProcContext& proc, const AtmosMesh& mesh, const std::string& conf,
                       const fluid_dyn_solver::AtmDynBnd& bnd, common::TimeManagerComponent& tm)
    : tm_process_id_(-1),
      tracers_(Tracers()),
      driver_(proc, RegionalMesh(mesh), mesh.Op(), bnd, ReadTbParams(conf, tm, tm_process_id_), tracers_),
      tends_(mesh.Mesh(), TendInfo()),
      aux_(mesh.Mesh(), tb::TbAuxInfo()),
      diag_(mesh.Mesh(), tb::TbDiagInfo())
{
    for (auto* set : {&tends_, &aux_, &diag_}) {
        for (int i = 0; i < set->Num(); ++i) set->RegisterHistory(i);
    }
}

void AtmosPhyTb::CalcTendency(AtmosVars& vars, bool is_update)
{
    ProfScope prof("ATM_Turbulence", 1);
    if (is_update) {
        std::vector<MeshField3D*> tends, qtrc;
        for (auto& f : tends_) tends.push_back(&f);
        for (auto& f : vars.Tracers()) qtrc.push_back(&f);
        tb::TbVars v;
        for (int i = 0; i < tb::kTbAuxNum; ++i) v.aux[static_cast<size_t>(i)] = &aux_[i];
        for (int i = 0; i < tb::kTbDiagNum; ++i) v.diag[static_cast<size_t>(i)] = &diag_[i];
        auto& a = vars.AuxVars();
        driver_.CalcTendency(tends, v,
                             {vars.DynPrg(), a[AtmosVars::PT], a[AtmosVars::PRES], a[AtmosVars::DENS_hyd],
                              a[AtmosVars::Rtot], a[AtmosVars::CPtot]},
                             qtrc);
    }

    ProfScope prof_add("ATM_PHY_TB_add_tend", 2);
    const auto add = [&](MeshField3D& to, const MeshField3D& t) {
        for (int n = 0; n < to.LocalMeshNum(); ++n) {
            const auto d = to.Local(n).DeviceData().val;
            const auto s = t.Local(n).DeviceData().val;
            utility::ParallelFor(d.extent(0), static_cast<size_t>(to.Local(n).Mesh().Ne()),
                                 [=](size_t p, size_t ke) { d(p, ke) = d(p, ke) + s(p, ke); });
        }
    };
    auto& tp = vars.PhyTends();
    add(tp[AtmosVars::MOMX_tp], tends_[tb::kMOMX_t]);
    add(tp[AtmosVars::MOMY_tp], tends_[tb::kMOMY_t]);
    add(tp[AtmosVars::MOMZ_tp], tends_[tb::kMOMZ_t]);
    add(tp[AtmosVars::RHOT_tp], tends_[tb::kRHOT_t]);
    for (size_t iq = 0; iq < tracers_.size(); ++iq) {
        const int i = static_cast<int>(iq);
        if (tracers_[iq].advc) add(vars.TracerTends()[i], tends_[tb::kTbTendNum1 + i]);
    }
    utility::Fence();
}

void AtmosPhyTb::History(const file::FileHistoryMeshField& hist) const
{
    tends_.PutHistory(hist);
    aux_.PutHistory(hist);
    diag_.PutHistory(hist);
}

}  // namespace ScaleDG
