/*
 * @par Description
 * The user part of the test case rising_thermal_bubble/dry (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/rising_thermal_bubble/dry): Case 3 (Robert smooth
 * bubble) of Giraldo and Restelli (2008, JCP).
 *
 * The initial state:
 *   the hydrostatic state of the constant potential temperature THETA0
 *     (PRES_hyd, DENS_hyd at the nodes),
 *   the potential temperature PT = THETA0 + a cosine bell of the amplitude DTHETA
 *     (mkinit_util::CosineBell, projected from an element of order
 *     IntrpPolyOrder_h, IntrpPolyOrder_v),
 *   DDENS = DENS - DENS_hyd, DENS = PRES_hyd / (Rdry PT (PRES_hyd / PRE00)^(Rdry/CPdry)),
 *   DRHOT = DENS PT - DENS_hyd THETA0,
 *   and the momentum zero.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"  // the vector variant of pow, as gfortran

namespace ScaleDG {

using namespace FElib;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double THETA0 = 300.0, DTHETA = 0.5;
    double x_c = 500.0, y_c = 500.0, z_c = 350.0;
    double r_x = 250.0, r_y = 250.0, r_z = 250.0;
    int IntrpPolyOrder_h = 0, IntrpPolyOrder_v = 0;  //!< PolyOrder_h, PolyOrder_v of the mesh by default
};

ExpParams ReadExpParams(const std::string& conf, const MeshParamsRM& mprm)
{
    ExpParams p;
    p.IntrpPolyOrder_h = mprm.PolyOrder_h;
    p.IntrpPolyOrder_v = mprm.PolyOrder_v;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(THETA0), NML(DTHETA), NML(x_c), NML(y_c), NML(z_c), NML(r_x), NML(r_y), NML(r_z),
                          NML(IntrpPolyOrder_h), NML(IntrpPolyOrder_v)},
                         "RISING_THERMAL_BUBBLE_setup");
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
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = atmos.Vars().PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPT(DENS_hyd, PRES_hyd, e.THETA0, c.PRE00);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    const double THETA0 = e.THETA0, Rdry = c.Rdry, PRE00 = c.PRE00, rovcp = c.Rdry / c.CPdry;
    const auto& elem = atmos.Mesh().Elem();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(elem.Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const std::vector<double> THETA_perturb =
            mkinit_util::CosineBell(elem, lcmesh, e.DTHETA, e.r_x, e.r_y, e.r_z, e.x_c, e.y_c, e.z_c,
                                    e.IntrpPolyOrder_h, e.IntrpPolyOrder_v);
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val();
        auto dd = DDENS.Local(n).val(), drt = DRHOT.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            const double* const dpt = &THETA_perturb[ke * np];
            FELIB_OMP_SIMD(omp simd)
            for (size_t p = 0; p < np; ++p) {
                const double pt = THETA0 + dpt[p];
                const double dens = ph(p, ke) / (Rdry * pt * std::pow(ph(p, ke) / PRE00, rovcp));
                dd(p, ke) = dens - rh(p, ke);
                drt(p, ke) = dens * pt - rh(p, ke) * THETA0;
            }
        }
    }
    DDENS.UpdateDevice();
    DRHOT.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
