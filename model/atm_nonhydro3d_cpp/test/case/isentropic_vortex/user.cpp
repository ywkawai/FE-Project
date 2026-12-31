/*
 * @par Description
 * The user part of the test case isentropic_vortex (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/isentropic_vortex): the advection of an isentropic vortex
 * by a uniform flow, without gravity (CONST_GRAV = 0 in the configuration files).
 * The exact solution is the initial state moved by (U0, V0) t.
 *
 * The initial state, with gamma = CPdry/CVdry and r^2 = (x - x_c)^2 + (y - y_c)^2:
 *   DENS = ( 1 - BETA^2 (gamma - 1) / (16 gamma pi^2) exp(2 (1 - r^2)) )^(CVdry/Rdry),  PRES = DENS^gamma,
 *   U = U0 - BETA (y - y_c) / (2 pi) exp(1 - r^2),  V = V0 + BETA (x - x_c) / (2 pi) exp(1 - r^2),
 * and DENS_hyd = 1, PRES_hyd = 1. The variables are nondimensional: the pressure is about 1 (Pa in the model).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>

#include "user/user_base.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"  // the vector variants of exp and pow, as gfortran

namespace ScaleDG {

using namespace FElib;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double BETA = 5.0;            //!< strength of the vortex
    double x_c = 0.0, y_c = 0.0;  //!< its center; half of the size of the domain by default
    double U0 = 5.0, V0 = 0.0;    //!< the uniform flow
};

ExpParams ReadExpParams(const std::string& conf, const MeshParamsRM& mprm)
{
    ExpParams p;
    p.x_c = 0.5 * (mprm.dom_xmax - mprm.dom_xmin);
    p.y_c = 0.5 * (mprm.dom_ymax - mprm.dom_ymin);
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP", {NML(BETA), NML(x_c), NML(y_c), NML(U0), NML(V0)},
                         "isentropic_vortex_setup");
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
    const ExpParams e = ReadExpParams(conf, atmos.MeshRM().Params());
    auto& prg = atmos.Vars().PrgVars();
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];

    constexpr double kDensHyd = 1.0, kPresHyd = 1.0;
    const double PRE00 = c.PRE00, gamm = c.CPdry / c.CVdry, rgamm = c.CVdry / c.CPdry, cv_ov_r = c.CVdry / c.Rdry;
    const double coef_dens = e.BETA * e.BETA * (gamm - 1.0) / (16.0 * gamm * c.PI * c.PI);
    const double coef_vel = e.BETA / (2.0 * c.PI);
    const double rhot_coef = c.PRE00 / c.Rdry, rhot_hyd = std::pow(kPresHyd / PRE00, rgamm);
    const double x_c = e.x_c, y_c = e.y_c, U0 = e.U0, V0 = e.V0;
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(atmos.Mesh().Elem().Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const auto pos = lcmesh.pos_en();
        const auto dens_hyd = DENS_hyd.Local(n).val(), pres_hyd = PRES_hyd.Local(n).val();
        const auto ddens = prg[AtmosVars::DDENS].Local(n).val(), drhot = prg[AtmosVars::THERM].Local(n).val();
        const auto momx = prg[AtmosVars::MOMX].Local(n).val(), momy = prg[AtmosVars::MOMY].Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            FELIB_OMP_SIMD(omp simd)
            for (size_t p = 0; p < np; ++p) {
                const double dx = pos(p, ke, 0) - x_c, dy = pos(p, ke, 1) - y_c;
                const double r2 = dx * dx + dy * dy;
                const double vel_r = coef_vel * std::exp(1.0 - r2);  // rotation speed / r
                const double dens = std::pow(1.0 - coef_dens * std::exp(2.0 * (1.0 - r2)), cv_ov_r);
                dens_hyd(p, ke) = kDensHyd;
                pres_hyd(p, ke) = kPresHyd;
                ddens(p, ke) = dens - kDensHyd;
                momx(p, ke) = dens * (U0 - vel_r * dy);
                momy(p, ke) = dens * (V0 + vel_r * dx);
                drhot(p, ke) = rhot_coef * (std::pow(std::pow(dens, gamm) / PRE00, rgamm) - rhot_hyd);
            }
        }
    }
    DENS_hyd.UpdateDevice();
    PRES_hyd.UpdateDevice();
    for (int iv : {AtmosVars::DDENS, AtmosVars::MOMX, AtmosVars::MOMY, AtmosVars::THERM}) prg[iv].UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
