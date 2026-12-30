/*
 * @par Description
 * The user part of the test case sound_wave (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/sound_wave): the propagation of a sound wave without gravity
 * (CONST_GRAV = 0 in the configuration files).
 *
 * The initial state: at rest, with the constant potential temperature TEMP0, and a perturbation of the pressure
 *   DPRES (1 + cos(pi r)) / 2 (r <= 1), r^2 = ((x - x_c)/r_x)^2 + ((y - y_c)/r_y)^2 + ((z - z_c)/r_z)^2
 * projected on the elements (mkinit_util::CosineBell). Only DRHOT has the perturbation:
 *   DRHOT = PRE00/Rdry ( ((PRES_hyd + PRES')/PRE00)^(CVdry/CPdry) - (PRES_hyd/PRE00)^(CVdry/CPdry) ),
 * and DDENS = 0 as in Fortran, so that the density perturbation is not that of a sound wave.
 *
 * With USER_do of PARAM_USER, the history item PRES_diff (perturbation of the pressure) is available.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"  // the vector variant of pow, as gfortran

namespace ScaleDG {

using namespace FElib;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double TEMP0 = 300.0, DPRES = 1.0;           //!< [K], [Pa]
    double x_c = 0.0, y_c = 0.0, z_c = 0.0;      //!< center of the perturbation [m]; that of the domain by default
    double r_x = 0.0, r_y = 0.0, r_z = 0.0;      //!< its radii [m]; 0.1 times the size of the domain by default
    int IntrpPolyOrder_h = 0, IntrpPolyOrder_v = 0;  //!< PolyOrder_h, PolyOrder_v of the mesh by default
};

ExpParams ReadExpParams(const std::string& conf, const MeshParamsRM& mprm)
{
    ExpParams p;
    p.x_c = 0.5 * (mprm.dom_xmax + mprm.dom_xmin);
    p.y_c = 0.5 * (mprm.dom_ymax + mprm.dom_ymin);
    p.z_c = 0.5 * (mprm.dom_zmax + mprm.dom_zmin);
    p.r_x = 0.1 * (mprm.dom_xmax - mprm.dom_xmin);
    p.r_y = 0.1 * (mprm.dom_ymax - mprm.dom_ymin);
    p.r_z = 0.1 * (mprm.dom_zmax - mprm.dom_zmin);
    p.IntrpPolyOrder_h = mprm.PolyOrder_h;
    p.IntrpPolyOrder_v = mprm.PolyOrder_v;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(TEMP0), NML(DPRES), NML(x_c), NML(y_c), NML(z_c), NML(r_x), NML(r_y), NML(r_z),
                          NML(IntrpPolyOrder_h), NML(IntrpPolyOrder_v)},
                         "SOUND_WAVE_setup");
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
    const ExpParams e = ReadExpParams(conf, atmos.MeshRM().Params());
    auto& DRHOT = atmos.Vars().PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPT(DENS_hyd, PRES_hyd, e.TEMP0, c.PRE00);
    PRES_hyd.UpdateHost();

    const double PRE00 = c.PRE00, coef = c.PRE00 / c.Rdry, rgamm = c.CVdry / c.CPdry;
    const auto& elem = atmos.Mesh().Elem();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(elem.Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const std::vector<double> PRES_perturb =
            mkinit_util::CosineBell(elem, lcmesh, e.DPRES, e.r_x, e.r_y, e.r_z, e.x_c, e.y_c, e.z_c,
                                    e.IntrpPolyOrder_h, e.IntrpPolyOrder_v);
        const auto ph = PRES_hyd.Local(n).val(), drt = DRHOT.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            const double* const dp = &PRES_perturb[ke * np];
            FELIB_OMP_SIMD(omp simd)
            for (size_t p = 0; p < np; ++p) {
                drt(p, ke) =
                    coef * (std::pow((ph(p, ke) + dp[p]) / PRE00, rgamm) - std::pow(ph(p, ke) / PRE00, rgamm));
            }
        }
    }
    DRHOT.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
