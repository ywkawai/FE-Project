/*
 * @par Description
 * The user part of the test case Kelvin_Helmholtz_wave (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/Kelvin_Helmholtz_wave): the Kelvin-Helmholtz instability
 * between two layers, with the sub-grid scale turbulence.
 *
 * The initial state, with fact = 0 below ENV_L1_ZTOP, 1 above ENV_L3_ZBOTTOM and linear between them:
 *   PT = ENV_L1_THETA (1 - fact) + ENV_L3_THETA fact,
 *   DENS_hyd, PRES_hyd: the discrete hydrostatic balance with PT (hydrostatic::BuildRhoXYZ),
 *   U = ENV_L1_U (1 - fact) + ENV_L3_U fact + RANDOM_U r, r: uniform random numbers in [-1, 1),
 *   and the other variables zero.
 *
 * Difference from the Fortran version: the random numbers (common::Random).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField3D;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double SFC_PRES = common::Const().Pstd;
    double ENV_L1_ZTOP = 1.9e3, ENV_L3_ZBOTTOM = 2.1e3;
    double ENV_L1_THETA = 300.0, ENV_L3_THETA = 301.0;
    double ENV_L1_U = 0.0, ENV_L3_U = 20.0;
    double RANDOM_U = 0.0;
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(SFC_PRES), NML(ENV_L1_ZTOP), NML(ENV_L3_ZBOTTOM), NML(ENV_L1_THETA), NML(ENV_L3_THETA),
                          NML(ENV_L1_U), NML(ENV_L3_U), NML(RANDOM_U)},
                         "Kelvin_Helmholtz_setup");
#undef NML
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}
    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    const auto& c = common::Const();
    const ExpParams e = ReadExpParams(conf);
    const auto& mesh = atmos.Mesh().Mesh();
    auto& MOMX = atmos.Vars().PrgVars()[AtmosVars::MOMX];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    MeshField3D PT("PT", "K", mesh), DDENS("DDENS", "kg/m3", mesh);

    const auto fact = [&](double z) {
        return std::clamp((z - e.ENV_L1_ZTOP) / (e.ENV_L3_ZBOTTOM - e.ENV_L1_ZTOP), 0.0, 1.0);
    };
    const auto for_each_node = [&](auto&& f) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto zlev = mesh.LocalMesh(n).zlev();
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < zlev.extent(0); ++p) f(n, p, ke, fact(zlev(p, ke)));
            }
        }
    };
    for_each_node([&](int n, size_t p, size_t ke, double f) {
        PT.Local(n).val()(p, ke) = e.ENV_L1_THETA * (1.0 - f) + e.ENV_L3_THETA * f;
    });

    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPT(DENS_hyd, PRES_hyd, e.ENV_L1_THETA, e.SFC_PRES);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();
    fluid_dyn_solver::hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT);

    common::Random random = mkinit_util::MakeRandom(conf, mesh.PrcMyrank());
    for_each_node([&](int n, size_t p, size_t ke, double f) {
        const double dens = DENS_hyd.Local(n).val()(p, ke) + DDENS.Local(n).val()(p, ke);
        DENS_hyd.Local(n).val()(p, ke) = dens;
        PRES_hyd.Local(n).val()(p, ke) =
            c.PRE00 * std::pow(c.Rdry / c.PRE00 * dens * PT.Local(n).val()(p, ke), c.CPdry / c.CVdry);
        const double disturbance = (random.Uniform() * 2.0 - 1.0) * e.RANDOM_U;
        MOMX.Local(n).val()(p, ke) = dens * (e.ENV_L1_U * (1.0 - f) + e.ENV_L3_U * f + disturbance);
    });
    DENS_hyd.UpdateDevice();
    PRES_hyd.UpdateDevice();
    MOMX.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
