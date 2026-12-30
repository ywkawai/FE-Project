/*
 * @par Description
 * The user part of the test case boundary_layer (mod_user.F90 of model/atm_nonhydro3d/test/case/boundary_layer): the
 * vertical mixing of the wind and the water vapor in a layer of a sheared wind.
 *
 * The initial state:
 *   DENS_hyd, PRES_hyd: hydrostatic dry air of the potential temperature PT = SFC_POTT + PTLAPS z,
 *   if ENV_RH > 0, moist air of the same PT (= TEMP (PRE00 / PRES)^(Rtot/CPtot)) and the relative humidity ENV_RH [%]:
 *     QV = ENV_RH / 100 psat(TEMP) / (DENS Rvap TEMP), and
 *     DDENS: the discrete hydrostatic balance (hydrostatic::BuildRhoXYZ), repeated NITER_RH times because QV
 *            and TEMP depend on DENS,
 *   and the wind U = U0 + 2 cos(pi z / the depth of the domain).
 *
 * As in Fortran, VSHEAR_HVEL has no effect.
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
    double PTLAPS = 0.0;        //!< [K/m]
    double SFC_POTT = 250.0;    //!< [K]
    double U0 = 0.0;            //!< [m/s]
    double VSHEAR_HVEL = 0.01;  //!< without effect
    double ENV_RH = 0.0;        //!< [%]
    int NITER_RH = 3;
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(PTLAPS), NML(SFC_POTT), NML(U0), NML(VSHEAR_HVEL), NML(ENV_RH), NML(NITER_RH)},
                         "BOUNDARY_LAYER_setup");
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
    auto& MOMX = vars.PrgVars()[AtmosVars::MOMX];
    auto& DENS_hyd = vars.AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];

    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPTLAPS(DENS_hyd, PRES_hyd, e.PTLAPS, e.SFC_POTT, 1.0e5);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    //! f(n, p, ke, z) at the nodes of the interior elements
    const auto for_each_node = [&](auto&& f) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto z = mesh.LocalMesh(n).zlev();
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < np; ++p) f(n, p, ke, z(p, ke));
            }
        }
    };
    const auto pott = [&e](double z) { return e.SFC_POTT + e.PTLAPS * z; };

    if (e.ENV_RH > 0.0) {
        if (vars.IndexQV() < 0) {
            throw std::invalid_argument("boundary_layer: ENV_RH needs the tracer QV (ATMOS_USE_QV)");
        }
        auto& QV = vars.Tracers()[vars.IndexQV()];
        const auto vapor = common::TracerGet(vars.IndexQV()).attr;
        MeshField3D PT("PT", "K", mesh), Rtot("Rtot", "J/kg/K", mesh), CPtot_ov_CVtot("CPtot_ov_CVtot", "1", mesh);
        MeshField2D SFC_PRES("SFC_PRES", "Pa", mesh.Mesh2D());
        for (int itr = 0; itr < e.NITER_RH; ++itr) {
            for_each_node([&](int n, size_t p, size_t ke, double z) {
                const double dens = DENS_hyd.Local(n).val()(p, ke) + DDENS.Local(n).val()(p, ke), pt = pott(z);
                double& qv = QV.Local(n).val()(p, ke);
                // the temperature with QV of the last iteration
                const double r0 = Rdry * (1.0 - qv) + c.Rvap * qv;
                const double cpcv0 =
                    (CPdry * (1.0 - qv) + vapor.CP * qv) / (CVdry * (1.0 - qv) + vapor.CV * qv);
                const double temp = PRE00 * std::pow(r0 / PRE00 * dens * pt, cpcv0) / (r0 * dens);

                qv = e.ENV_RH * 1.0e-2 * vars.Saturation().PsatAll(temp) / (dens * c.Rvap * temp);
                const double r = Rdry * (1.0 - qv) + c.Rvap * qv;
                const double cpcv = (CPdry * (1.0 - qv) + vapor.CP * qv) / (CVdry * (1.0 - qv) + vapor.CV * qv);
                PT.Local(n).val()(p, ke) = pt;
                Rtot.Local(n).val()(p, ke) = r;
                CPtot_ov_CVtot.Local(n).val()(p, ke) = cpcv;
                if (p < nh && ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D())) {
                    SFC_PRES.Local(n).val()(p, ke) = PRE00 * std::pow(r * dens * pt / PRE00, cpcv);
                }
            });
            fluid_dyn_solver::hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT, Rtot, CPtot_ov_CVtot,
                                                       &SFC_PRES);
        }
        QV.UpdateDevice();
    }

    const double pi = std::acos(-1.0), depth = mesh.zmax_gl() - mesh.zmin_gl();
    for_each_node([&](int n, size_t p, size_t ke, double z) {
        const double dens_hyd = DENS_hyd.Local(n).val()(p, ke), dens = dens_hyd + DDENS.Local(n).val()(p, ke);
        DRHOT.Local(n).val()(p, ke) = dens * pott(z) - dens_hyd * pott(z);
        MOMX.Local(n).val()(p, ke) = dens * (e.U0 + 2.0 * std::cos(pi * z / depth));
    });
    for (auto* f : {&DDENS, &DRHOT, &MOMX}) f->UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
