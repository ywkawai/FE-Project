/*
 * @par Description
 * The user part of the test case inertia_gravity_wave_global (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/inertia_gravity_wave_global): the gravity wave on the sphere of
 * Tomita and Satoh (2004, Fluid Dyn. Res., 34, 357-400).
 *
 * The initial state: an atmosphere at rest with a constant Brunt-Vaisala frequency, with a
 * perturbation of the potential temperature
 *   DTHETA (1 + cos(pi r)) / 2 sin(nv pi z / height) (r <= 1), r = (distance from (lonc, latc)) / rh,
 * projected on the elements (order 8). DDENS is that at the pressure of the basic state.
 *
 * With USER_do of PARAM_USER, the history item PT_diff (perturbation of the potential
 * temperature) is available.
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

//! PARAM_EXP of inertia_gravity_wave_global (the defaults are those of Fortran).
struct ExpParams {
    double THETA0 = 300.0, DTHETA = 0.01;  //!< [K]
    double BruntVaisalaFreq = 1.0e-2;      //!< [s-1]
    double lonc = 0.0, latc = 0.0;         //!< the center of the perturbation [rad]; lonc = pi by default
    double rh = 0.0;                       //!< its radius [m]; RPlanet / 3 by default
    int nv = 1;                            //!< its vertical mode
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
    p.rh = common::Const().RADIUS / 3.0;
    p.lonc = common::Const().PI;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP",
                 {NML(THETA0), NML(DTHETA), NML(lonc), NML(latc), NML(rh), NML(nv), NML(BruntVaisalaFreq)},
                 "INERTIA_GRAVITY_WAVE_setup");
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
        pt_diff_.emplace("PT_diff", "K", atmos.Mesh().Mesh());
        pt_diff_->SetHistID(FileHistoryMeshField::Reg("PT_diff", "perturbation of potential temperature", "K", "XYZ"));
    }

    void CalcTendency(AtmosComponent& atmos) override
    {
        if (!pt_diff_ || pt_diff_->HistID() <= 0 || !FileHistoryMeshField::Query(pt_diff_->HistID())) return;
        atmos.Vars().CalcDiagVar("PT_diff", *pt_diff_);
        atmos.Hist().Put(pt_diff_->HistID(), *pt_diff_);
    }

private:
    std::optional<MeshField3D> pt_diff_;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    constexpr int kIntrpPolyOrder = 8;
    const auto& c = common::Const();
    const auto& prm = atmos.MeshGM().Params();
    const ExpParams e = ReadExpParams(conf);
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstBVFreq(DENS_hyd, PRES_hyd, e.BruntVaisalaFreq, e.THETA0,
                                                             c.PRE00);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    const double Rdry = c.Rdry, PRE00 = c.PRE00, rovcp = c.Rdry / c.CPdry;
    const auto& elem = atmos.Mesh().Elem();
    const auto& mesh = atmos.Mesh().Mesh();
    const size_t np = static_cast<size_t>(elem.Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const std::vector<double> dpt =
            mkinit_util::CosineBellGlobal(elem, lcmesh, e.DTHETA, e.rh, e.lonc, e.latc, c.RADIUS, e.nv,
                                          prm.dom_zmax - prm.dom_zmin, kIntrpPolyOrder, kIntrpPolyOrder);
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val(), dd = DDENS.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            const double* const dtheta = &dpt[ke * np];
            FELIB_OMP_SIMD(omp simd)
            for (size_t p = 0; p < np; ++p) {
                const double exner = std::pow(ph(p, ke) / PRE00, rovcp);
                const double temp = ph(p, ke) / (Rdry * rh(p, ke)) + dtheta[p] * exner;
                dd(p, ke) = ph(p, ke) / (Rdry * temp) - rh(p, ke);
            }
        }
    }
    DDENS.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
