/*
 * @par Description
 * The user part of the test case sound_wave_global (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/sound_wave_global): the sound wave on the sphere of
 * Tomita and Satoh (2004, Fluid Dyn. Res., 34, 357-400).
 *
 * The initial state: an isothermal atmosphere at rest, with a perturbation of the pressure
 *   DPRES (1 + cos(pi r)) / 2 sin(nv pi z / height) (r <= 1), r = (distance from (lonc, latc)) / rh,
 * projected on the elements (order 8). DRHOT and DDENS are those of the perturbation at the
 * constant temperature.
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

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_EXP of sound_wave_global (the defaults are those of Fortran).
struct ExpParams {
    double TEMP0 = 300.0, DPRES = 100.0;  //!< [K], [Pa]
    double lonc = 0.0, latc = 0.0;        //!< the center of the perturbation [rad]
    double rh = 0.0;                      //!< its radius [m]; RPlanet / 3 by default
    int nv = 1;                           //!< its vertical mode
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
    p.rh = common::Const().RADIUS / 3.0;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP", {NML(TEMP0), NML(DPRES), NML(lonc), NML(latc), NML(rh), NML(nv)},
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
    constexpr int kIntrpPolyOrder = 8;
    const auto& c = common::Const();
    const auto& prm = atmos.MeshGM().Params();
    const ExpParams e = ReadExpParams(conf);
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = atmos.Vars().PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstT(DENS_hyd, PRES_hyd, e.TEMP0, c.PRE00);
    PRES_hyd.UpdateHost();

    const double Rdry = c.Rdry, PRE00 = c.PRE00, rgamm = c.CVdry / c.CPdry;
    const auto& elem = atmos.Mesh().Elem();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(elem.Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const std::vector<double> dpres =
            mkinit_util::CosineBellGlobal(elem, lcmesh, e.DPRES, e.rh, e.lonc, e.latc, c.RADIUS, e.nv,
                                          prm.dom_zmax - prm.dom_zmin, kIntrpPolyOrder, kIntrpPolyOrder);
        const auto ph = PRES_hyd.Local(n).val(), dd = DDENS.Local(n).val(), drt = DRHOT.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            const double* const dp = &dpres[ke * np];
            FELIB_OMP_SIMD(omp simd)
            for (size_t p = 0; p < np; ++p) {
                drt(p, ke) = PRE00 / Rdry * (std::pow((ph(p, ke) + dp[p]) / PRE00, rgamm) -
                                             std::pow(ph(p, ke) / PRE00, rgamm));
                dd(p, ke) = dp[p] / (Rdry * e.TEMP0);
            }
        }
    }
    DDENS.UpdateDevice();
    DRHOT.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
