/*
 * @par Description
 * The user part of the test case tracer_advection (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/tracer_advection): the advection of a passive tracer
 * PTracer by a prescribed uniform wind (ONLY_TRACERADV_FLAG).
 *
 * The initial state:
 *   the hydrostatic state of the constant potential temperature
 *     SFC_THETA (SFC_PRES / PRE00)^(Rdry/CPdry), with CONST_GRAV = 0 a uniform state,
 *   MOMX = DENS_hyd ENV_U, MOMY = DENS_hyd ENV_V,
 *   PTracer = a cosine bell of the amplitude BBL_PTracer (mkinit_util::CosineBell,
 *     projected from an element of order 8).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <stdexcept>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double SFC_THETA = 300.0;  //!< surface potential temperature [K]
    double SFC_PRES = 0.0;     //!< surface pressure [Pa] (default: Pstd)
    double ENV_THETA = 300.0;  //!< not used, as in Fortran
    double ENV_U = 0.0, ENV_V = 0.0;
    std::string SHAPE_PTracer = "BUBBLE";
    double BBL_PTracer = 1.0;  //!< extremum of the tracer [kg/kg]
    double x_c = 0.0, y_c = 0.0, z_c = 0.0, r_x = 0.0, r_y = 0.0, r_z = 0.0;  //!< the defaults: of the domain
};

ExpParams ReadExpParams(const std::string& conf, const MeshParamsRM& m)
{
    ExpParams p;
    p.SFC_PRES = common::Const().Pstd;
    p.x_c = 0.5 * (m.dom_xmax + m.dom_xmin);
    p.y_c = 0.5 * (m.dom_ymax + m.dom_ymin);
    p.z_c = 0.5 * (m.dom_zmax + m.dom_zmin);
    p.r_x = 0.1 * (m.dom_xmax - m.dom_xmin);
    p.r_y = 0.1 * (m.dom_ymax - m.dom_ymin);
    p.r_z = 0.1 * (m.dom_zmax - m.dom_zmin);
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(SFC_THETA), NML(SFC_PRES), NML(ENV_THETA), NML(ENV_U), NML(ENV_V), NML(SHAPE_PTracer),
                          NML(BBL_PTracer), NML(x_c), NML(y_c), NML(z_c), NML(r_x), NML(r_y), NML(r_z)},
                         "TRACER_ADVECTION_setup");
#undef NML
    // Fortran ignores SHAPE_PTracer and always makes the bubble.
    if (p.SHAPE_PTracer != "BUBBLE") throw std::invalid_argument("PARAM_EXP: SHAPE_PTracer must be BUBBLE");
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}
    void RegisterTracers() override { common::TracerRegist("PTracer", "Passive tracer", "1"); }
    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    constexpr int kIntrpPolyOrder = 8;
    const auto& c = common::Const();
    const ExpParams e = ReadExpParams(conf, atmos.MeshRM().Params());
    auto& vars = atmos.Vars();
    auto& MOMX = vars.PrgVars()[AtmosVars::MOMX];
    auto& MOMY = vars.PrgVars()[AtmosVars::MOMY];
    auto& DENS_hyd = vars.AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];
    auto& PTracer = vars.Tracers()[common::TracerInqId("PTracer")];

    const double temp0 = e.SFC_THETA * std::pow(e.SFC_PRES / c.PRE00, c.Rdry / c.CPdry);
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPT(DENS_hyd, PRES_hyd, temp0, e.SFC_PRES);
    DENS_hyd.UpdateHost();

    const auto& elem = atmos.Mesh().Elem();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(elem.Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const std::vector<double> bell =
            mkinit_util::CosineBell(elem, lcmesh, e.BBL_PTracer, e.r_x, e.r_y, e.r_z, e.x_c, e.y_c, e.z_c,
                                    kIntrpPolyOrder, kIntrpPolyOrder);
        const auto rh = DENS_hyd.Local(n).val();
        auto mx = MOMX.Local(n).val(), my = MOMY.Local(n).val(), q = PTracer.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            for (size_t p = 0; p < np; ++p) {
                mx(p, ke) = e.ENV_U * rh(p, ke);
                my(p, ke) = e.ENV_V * rh(p, ke);
                q(p, ke) = bell[p + ke * np];
            }
        }
    }
    MOMX.UpdateDevice();
    MOMY.UpdateDevice();
    PTracer.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
