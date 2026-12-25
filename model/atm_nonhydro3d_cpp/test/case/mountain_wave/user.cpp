/*
 * @par Description
 * The user part of the test cases mountain_wave (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/mountain_wave): the linear hydrostatic and the linear
 * nonhydrostatic mountain waves (Cases 6 and 7 of Giraldo and Restelli, 2008, JCP) and
 * the case of Schaer et al. (2002, MWR).
 *
 * The initial state: the hydrostatic state of the constant Brunt-Vaisala frequency over
 * the topography (PARAM_MKTOPO), and the uniform flow, MOMX = DENS_hyd U0.
 *
 * The time integration (USER_do = .true.): the implicit Rayleigh damping toward the
 * initial flow at each step, in the lateral layer x > xmax - SPONGE_LATERAL_WIDTH and in
 * the upper layer zeta > SPONGE_HEIGHT, and the history item PT_diff.
 *
 * Differences from the Fortran version:
 *  - The damping coefficients are computed once, at the setup.
 *  - Nothing is damped if USER_do = .false. (Fortran damps also in that case).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "user/user_base.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_USER (the defaults are those of Fortran).
struct UserParams {
    bool USER_do = false;
    double U0 = 10.0;
    double zTop = 30.0e3;  //!< the damping of the upper layer is the largest at this height
    double SPONGE_HEIGHT = 15.0e3, SPONGE_LATERAL_WIDTH = 0.0, SPONGE_EFOLD_SEC = 900.0;
};

UserParams ReadUserParams(const std::string& conf)
{
    UserParams p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_USER",
                 {NML(USER_do), NML(U0), NML(zTop), NML(SPONGE_HEIGHT), NML(SPONGE_LATERAL_WIDTH),
                  NML(SPONGE_EFOLD_SEC)},
                 "USER_setup");
#undef NML
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : User(ReadUserParams(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void RegisterOutput(AtmosComponent& atmos) override;
    void Update(AtmosComponent& atmos) override;
    void CalcTendency(AtmosComponent& atmos) override;

private:
    explicit User(const UserParams& prm) : UserBase(prm.USER_do), prm_(prm) {}
    //! Sets sfac_, the damping coefficient times the time step.
    void SetSponge(AtmosComponent& atmos);

    UserParams prm_;
    std::optional<MeshField3D> PT_diff_, sfac_;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    double U0 = prm_.U0, BruntVaisalaFreq = 0.01, THETA0 = 280.0;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_EXP", {NML(U0), NML(BruntVaisalaFreq), NML(THETA0)}, "MOUNTAIN_WAVE_setup");
#undef NML
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    auto& MOMX = atmos.Vars().PrgVars()[AtmosVars::MOMX];
    namespace hs = fluid_dyn_solver::hydrostatic;
    hs::CalcBasicStateConstBVFreq(DENS_hyd, PRES_hyd, BruntVaisalaFreq, THETA0, common::Const().PRE00,
                                  hs::ZCoord::kHeight);
    const auto& mesh = atmos.Mesh().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto rh = DENS_hyd.Local(n).DeviceData().val;
        const auto momx = MOMX.Local(n).DeviceData().val;
        utility::ParallelFor(rh.extent(0), static_cast<size_t>(mesh.LocalMesh(n).Ne()),
                             [=](size_t p, size_t ke) { momx(p, ke) = rh(p, ke) * U0; });
    }
    utility::Fence();
}

void User::RegisterOutput(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    PT_diff_.emplace("PT_diff", "K", atmos.Mesh().Mesh());
    PT_diff_->SetHistID(FileHistoryMeshField::Reg("PT_diff", "perturbation of potential temperature", "K", "XYZ"));
    SetSponge(atmos);
}

void User::SetSponge(AtmosComponent& atmos)
{
    const auto& mesh = atmos.MeshRM().Mesh();
    const double pi = common::Const().PI, width = prm_.SPONGE_LATERAL_WIDTH, height = prm_.SPONGE_HEIGHT;
    const double x00 = mesh.xmax_gl() - width, dt_tau = atmos.TimeManager().DtSec() * (1.0 / prm_.SPONGE_EFOLD_SEC);
    sfac_.emplace("sfac", "1", mesh);
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto pos = mesh.LocalMesh(n).pos_en();
        const auto s = sfac_->Local(n).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                const double x = pos(p, ke, 0), z = pos(p, ke, 2);
                double f = 0.0;
                if (x > x00) f += dt_tau * 0.5 * (1.0 - std::cos(2.0 * pi * ((x - x00) / width)));
                if (z > height) f += dt_tau * 0.5 * (1.0 - std::cos(pi * (z - height) / (prm_.zTop - height)));
                s(p, ke) = f;
            }
        }
    }
    sfac_->UpdateDevice();
}

void User::Update(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    const double U0 = prm_.U0;
    auto& prg = atmos.Vars().PrgVars();
    const auto& mesh = atmos.Mesh().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto s = sfac_->Local(n).DeviceData().val;
        const auto densh = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd].Local(n).DeviceData().val;
        const auto ddens = prg[AtmosVars::DDENS].Local(n).DeviceData().val;
        const auto momx = prg[AtmosVars::MOMX].Local(n).DeviceData().val;
        const auto momy = prg[AtmosVars::MOMY].Local(n).DeviceData().val;
        const auto momz = prg[AtmosVars::MOMZ].Local(n).DeviceData().val;
        const auto drhot = prg[AtmosVars::THERM].Local(n).DeviceData().val;
        utility::ParallelFor(s.extent(0), static_cast<size_t>(mesh.LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            const double sfac = s(p, ke), rsfac = 1.0 / (1.0 + sfac);
            momx(p, ke) = (momx(p, ke) + sfac * (densh(p, ke) + ddens(p, ke)) * U0) * rsfac;
            momy(p, ke) *= rsfac;
            momz(p, ke) *= rsfac;
            drhot(p, ke) *= rsfac;
        });
    }
    utility::Fence();
}

void User::CalcTendency(AtmosComponent& atmos)
{
    if (!PT_diff_ || PT_diff_->HistID() <= 0 || !FileHistoryMeshField::Query(PT_diff_->HistID())) return;
    atmos.Vars().CalcDiagVar("PT_diff", *PT_diff_);
    atmos.Hist().Put(PT_diff_->HistID(), *PT_diff_);
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
