/*
 * @par Description
 * The user part of the test case coupling/atm_ocn (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/coupling/atm_ocn): the air at rest over a slab ocean, which exchange the heat by the
 * radiation and the surface fluxes.
 *
 * The initial state of the atmosphere:
 *   DENS_hyd, PRES_hyd: hydrostatic dry air of the temperature TEMP0,
 *   if ENV_RH > 0, moist air of the temperature TEMP0 and the relative humidity ENV_RH [%]:
 *     QV = ENV_RH / 100 psat(TEMP0) / (DENS Rvap TEMP0), and
 *     DDENS: the discrete hydrostatic balance (hydrostatic::BuildRhoXYZ), repeated NITER_RH times because QV
 *            depends on DENS,
 *   and no motion.
 * The initial state of the ocean: the temperature of 300 K, and the albedos of 0.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField2D;
using data::MeshField3D;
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
    common::ReadNamelist(conf, "PARAM_EXP", {NML(TEMP0), NML(ENV_RH), NML(NITER_RH)}, "COUPLING_setup");
#undef NML
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void MkInitOcean(const std::string& conf, OceanComponent& ocean) override;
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
    if (vars.IndexQV() < 0) throw std::invalid_argument("coupling/atm_ocn: ENV_RH needs the tracer QV (ATMOS_USE_QV)");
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

void User::MkInitOcean(const std::string&, OceanComponent& ocean)
{
    const auto fill = [](auto& f, double value) {
        for (int n = 0; n < f.LocalMeshNum(); ++n) {
            const auto v = f.Local(n).val();
            std::fill_n(v.data(), v.extent(0) * static_cast<size_t>(f.Local(n).Mesh().Ne()), value);
        }
        f.UpdateDevice();
    };
    fill(ocean.Vars().PrgVars()[OceanVars::THERM], 300.0);
    fill(ocean.Vars().Aux2DVars()[OceanVars::SFC_TEMP], 300.0);
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
