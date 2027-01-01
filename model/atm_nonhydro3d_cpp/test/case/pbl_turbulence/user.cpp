/*
 * @par Description
 * The user part of the test case pbl_turbulence (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/pbl_turbulence): the turbulence of an idealized planetary
 * boundary layer, driven by the sensible heat flux from the surface.
 *
 * The initial state:
 *   DENS_hyd, PRES_hyd: hydrostatic with the potential temperature ENV_THETA_SFC + ENV_THETA_LAPS z,
 *   PT = ENV_THETA_SFC + ENV_THETA_LAPS z + RANDOM_THETA r, r: uniform random numbers in [-1, 1),
 *   DDENS: the discrete hydrostatic balance with PT (hydrostatic::BuildRhoXYZ), where the pressure at
 *          the surface is that of DENS_hyd PT,
 *   U = ENV_U + RANDOM_U r, V = ENV_V + RANDOM_V r (r: other random numbers), W = 0.
 *
 * Difference from the Fortran version: the random numbers (common::Random).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>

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
    double ENV_U = 5.0, ENV_V = 0.0;
    double ENV_THETA_SFC = 298.0, ENV_THETA_LAPS = 4.0e-3;
    double ENV_PRES_SFC = common::Const().Pstd;
    double RANDOM_THETA = 1.0, RANDOM_U = 0.0, RANDOM_V = 0.0;
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(
        conf, "PARAM_EXP",
        {NML(ENV_U), NML(ENV_V), NML(ENV_THETA_SFC), NML(ENV_THETA_LAPS), NML(ENV_PRES_SFC), NML(RANDOM_THETA),
         NML(RANDOM_U), NML(RANDOM_V)},
        "PBL_TURBULENCE_setup");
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
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& MOMX = atmos.Vars().PrgVars()[AtmosVars::MOMX];
    auto& MOMY = atmos.Vars().PrgVars()[AtmosVars::MOMY];
    auto& DRHOT = atmos.Vars().PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    MeshField3D PT("PT", "K", mesh);
    MeshField2D SFC_PRES("SFC_PRES", "Pa", mesh.Mesh2D());

    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPTLAPS(DENS_hyd, PRES_hyd, e.ENV_THETA_LAPS, e.ENV_THETA_SFC,
                                                             e.ENV_PRES_SFC);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    //! f(n, p, ke, PT without the disturbance) at the nodes of the interior elements
    const auto for_each_node = [&](auto&& f) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            for (size_t ke = 0; ke < pos.extent(1); ++ke) {
                for (size_t p = 0; p < pos.extent(0); ++p) {
                    f(n, p, ke, e.ENV_THETA_SFC + e.ENV_THETA_LAPS * pos(p, ke, 2));
                }
            }
        }
    };
    common::Random random = mkinit_util::MakeRandom(conf, mesh.PrcMyrank());
    for_each_node([&](int n, size_t p, size_t ke, double pt0) {
        PT.Local(n).val()(p, ke) = pt0 + (random.Uniform() * 2.0 - 1.0) * e.RANDOM_THETA;
    });

    const auto hslice = atmos.Mesh().Elem().Hslice();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D()); ++ke) {
            for (size_t h = 0; h < hslice.extent(0); ++h) {
                const size_t p = static_cast<size_t>(hslice(h, 0));
                const double rhot = DENS_hyd.Local(n).val()(p, ke) * PT.Local(n).val()(p, ke);
                SFC_PRES.Local(n).val()(h, ke) = c.PRE00 * std::pow(c.Rdry * rhot / c.PRE00, c.CPdry / c.CVdry);
            }
        }
    }
    fluid_dyn_solver::hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT, &SFC_PRES);

    for_each_node([&](int n, size_t p, size_t ke, double pt0) {
        const double dens_hyd = DENS_hyd.Local(n).val()(p, ke), dens = dens_hyd + DDENS.Local(n).val()(p, ke);
        DRHOT.Local(n).val()(p, ke) = dens * PT.Local(n).val()(p, ke) - dens_hyd * pt0;
        MOMX.Local(n).val()(p, ke) = dens * (e.ENV_U + (random.Uniform() * 2.0 - 1.0) * e.RANDOM_U);
        MOMY.Local(n).val()(p, ke) = dens * (e.ENV_V + (random.Uniform() * 2.0 - 1.0) * e.RANDOM_V);
    });
    for (auto* f : {&DDENS, &DRHOT, &MOMX, &MOMY}) f->UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
