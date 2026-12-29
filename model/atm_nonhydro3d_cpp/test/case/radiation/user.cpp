/*
 * @par Description
 * The user part of the test case radiation (mod_user.F90 of model/atm_nonhydro3d/test/case/radiation): the air at
 * rest, which approaches the radiative equilibrium over the surface of a constant temperature.
 *
 * The initial state:
 *   DENS_hyd, PRES_hyd: hydrostatic dry air of the temperature TEMP0,
 *   if ENV_RH > 0, moist air of the temperature TEMP0 and the relative humidity ENV_RH [%]:
 *     QV = ENV_RH / 100 psat(TEMP0) / (DENS Rvap TEMP0), and
 *     DDENS: the discrete hydrostatic balance (hydrostatic::BuildRhoXYZ), repeated NITER_RH times because QV
 *            depends on DENS,
 *   and no motion.
 *
 * With USER_do of PARAM_USER, the history item PRES_diff is added.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>
#include <stdexcept>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField2D;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double TEMP0 = 250.0;  //!< [K]
    double ENV_RH = 0.0;   //!< [%]
    int NITER_RH = 3;
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP", {NML(TEMP0), NML(ENV_RH), NML(NITER_RH)}, "RADIATION_setup");
#undef NML
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;

    void RegisterOutput(AtmosComponent& atmos) override
    {
        if (!UserDo()) return;
        pres_diff_.emplace("PRES_diff", "Pa", atmos.Mesh().Mesh());
        pres_diff_->SetHistID(FileHistoryMeshField::Reg("PRES_diff", "perturbation of PRES", "Pa", "XYZ"));
    }

    void CalcTendency(AtmosComponent& atmos) override
    {
        if (!pres_diff_ || pres_diff_->HistID() <= 0 || !FileHistoryMeshField::Query(pres_diff_->HistID())) return;
        atmos.Vars().CalcDiagVar("PRES_diff", *pres_diff_);
        atmos.Hist().Put(pres_diff_->HistID(), *pres_diff_);
    }

private:
    std::optional<MeshField3D> pres_diff_;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    const auto& c = common::Const();
    const double Rdry = c.Rdry, CPdry = c.CPdry, CVdry = c.CVdry, PRE00 = c.PRE00;
    const ExpParams e = ReadExpParams(conf);
    auto& vars = atmos.Vars();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(atmos.Mesh().Elem().Np());
    const size_t nh = static_cast<size_t>(atmos.Mesh().Elem().Nfp_v());
    auto& DDENS = vars.PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = vars.PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = vars.AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];

    fluid_dyn_solver::hydrostatic::CalcBasicStateConstT(DENS_hyd, PRES_hyd, e.TEMP0, 1.0e5);
    if (!(e.ENV_RH > 0.0)) return;
    if (vars.IndexQV() < 0) throw std::invalid_argument("radiation: ENV_RH needs the tracer QV (ATMOS_USE_QV)");
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    auto& QV = vars.Tracers()[vars.IndexQV()];
    const auto vapor = common::TracerGet(vars.IndexQV()).attr;
    MeshField3D PT("PT", "K", mesh), Rtot("Rtot", "J/kg/K", mesh), CPtot_ov_CVtot("CPtot_ov_CVtot", "1", mesh);
    MeshField2D SFC_PRES("SFC_PRES", "Pa", mesh.Mesh2D());

    //! f(n, p, ke) at the nodes of the interior elements
    const auto for_each_node = [&](auto&& f) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < np; ++p) f(n, p, ke);
            }
        }
    };
    const double psat = vars.Saturation().PsatAll(e.TEMP0);
    for (int itr = 0; itr < e.NITER_RH; ++itr) {
        for_each_node([&](int n, size_t p, size_t ke) {
            const double dens = DENS_hyd.Local(n).val()(p, ke) + DDENS.Local(n).val()(p, ke);
            const double qv = e.ENV_RH * 1.0e-2 * psat / (dens * c.Rvap * e.TEMP0);
            const double r = Rdry * (1.0 - qv) + c.Rvap * qv, cp = CPdry * (1.0 - qv) + vapor.CP * qv;
            const double pres = dens * r * e.TEMP0;
            QV.Local(n).val()(p, ke) = qv;
            Rtot.Local(n).val()(p, ke) = r;
            CPtot_ov_CVtot.Local(n).val()(p, ke) = cp / (CVdry * (1.0 - qv) + vapor.CV * qv);
            PT.Local(n).val()(p, ke) = e.TEMP0 * std::pow(PRE00 / pres, r / cp);
            if (p < nh && ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D())) SFC_PRES.Local(n).val()(p, ke) = pres;
        });
        fluid_dyn_solver::hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT, Rtot, CPtot_ov_CVtot, &SFC_PRES);
    }
    for_each_node([&](int n, size_t p, size_t ke) {
        const double dens_hyd = DENS_hyd.Local(n).val()(p, ke), pres_hyd = PRES_hyd.Local(n).val()(p, ke);
        DRHOT.Local(n).val()(p, ke) = (dens_hyd + DDENS.Local(n).val()(p, ke)) * PT.Local(n).val()(p, ke) -
                                      dens_hyd * e.TEMP0 * std::pow(PRE00 / pres_hyd, Rdry / CPdry);
    });
    for (auto* f : {&DDENS, &DRHOT, &QV}) f->UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
