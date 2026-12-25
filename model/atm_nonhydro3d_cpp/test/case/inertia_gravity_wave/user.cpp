/*
 * @par Description
 * The user part of the test case inertia_gravity_wave (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/inertia_gravity_wave).
 *
 * The initial state:
 *   the hydrostatic state of a constant Brunt-Vaisala frequency N
 *     (PRES_hyd, DENS_hyd at the nodes),
 *   the potential temperature
 *     PT = THETA0 exp(N^2 z / g) + DTHETA sin(pi z / H) / (1 + ((x - x_c)/r_x)^2 + ((y - y_c)/r_y)^2)
 *   projected (Galerkin) from the nodes of an element of order IntrpPolyOrder_h,
 *   IntrpPolyOrder_v,
 *   DDENS = PRES_hyd / (Rdry PT (PRES_hyd / PRE00)^(Rdry/CPdry)) - DENS_hyd,
 *   and the momentum and DRHOT zero.
 *
 * With USER_do of PARAM_USER, the history item PRES_diff is added.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"  // the vector variants of exp, sin and pow, as gfortran

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_EXP of inertia_gravity_wave (the defaults are those of Fortran).
struct ExpParams {
    double THETA0 = 300.0, DTHETA = 0.01;
    double x_c = 0.0, y_c = 0.0, r_x = 5.0e3, r_y = 5.0e3;
    double BruntVaisalaFreq = 1.0e-2;
    int IntrpPolyOrder_h = 0, IntrpPolyOrder_v = 0;  //!< PolyOrder_h, PolyOrder_v of the mesh by default
};

ExpParams ReadExpParams(const std::string& conf, const MeshParamsRM& mprm)
{
    ExpParams p;
    p.IntrpPolyOrder_h = mprm.PolyOrder_h;
    p.IntrpPolyOrder_v = mprm.PolyOrder_v;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP",
                 {NML(BruntVaisalaFreq), NML(IntrpPolyOrder_h), NML(IntrpPolyOrder_v), NML(THETA0), NML(DTHETA),
                  NML(x_c), NML(y_c), NML(r_x), NML(r_y)},
                 "exp_SetInitCond_inertia_gravity_wave");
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
    const auto& prm = atmos.MeshRM().Params();
    const ExpParams e = ReadExpParams(conf, prm);
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstBVFreq(DENS_hyd, PRES_hyd, e.BruntVaisalaFreq, e.THETA0,
                                                             c.PRE00);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    const double N2_g = e.BruntVaisalaFreq * e.BruntVaisalaFreq / c.GRAV;
    const double height = prm.dom_zmax - prm.dom_zmin, pi = c.PI;
    const auto calc_PT = [=](double x, double y, double z) {
        const double xr = (x - e.x_c) / e.r_x, yr = (y - e.y_c) / e.r_y;
        return e.THETA0 * std::exp(N2_g * z) + e.DTHETA * std::sin(pi * z / height) / (1.0 + xr * xr + yr * yr);
    };

    const double Rdry = c.Rdry, PRE00 = c.PRE00, rovcp = c.Rdry / c.CPdry;
    const auto& elem = atmos.Mesh().Elem();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(elem.Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const std::vector<double> PT =
            mkinit_util::GalerkinProjection(elem, lcmesh, e.IntrpPolyOrder_h, e.IntrpPolyOrder_v, calc_PT);
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val();
        auto dd = DDENS.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            const double* const pt = &PT[ke * np];
            FELIB_OMP_SIMD(omp simd)
            for (size_t p = 0; p < np; ++p) {
                const double dens = ph(p, ke) / (Rdry * pt[p] * std::pow(ph(p, ke) / PRE00, rovcp));
                dd(p, ke) = dens - rh(p, ke);
            }
        }
    }
    DDENS.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
