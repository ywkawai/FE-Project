/*
 * @par Description
 * The user part of the test case Menou_Rauscher_2009 (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/Earth_like_atm/dyncore_test/Menou_Rauscher_2009): the benchmark
 * of the dynamical cores for an Earth-like atmosphere of Menou and Rauscher (2009, ApJ, 700,
 * 887-897). It is a simplified variant of the test of Held and Suarez (1994): the relaxation time
 * of the temperature is constant, and the height of the tropopause is given.
 *
 * The initial state: an isothermal atmosphere of TEMP0 at rest.
 *
 * The time integration (USER_do = .true.): after the dynamics of each step, the implicit
 * Rayleigh damping of the horizontal momentum near the surface and the Newtonian relaxation
 * of the temperature toward
 *   Teq = Tvert(z) + beta_trop DelTy (1/3 - sin(lat)^2),
 *   beta_trop = max(0, sin(pi/2 (sig - sig_strat) / (1 - sig_strat))),  sig = p / p_sfc,
 * where sig_strat is sig at the tropopause. The heating is Q = rho CPdry (Teq - T) / tauT, i.e.
 * dT/dt = R/Cp T/p dp/dt + (Teq - T) / tauT.
 *
 * Differences from the Fortran version:
 *  - The pressure at the tropopause is interpolated between the two adjacent nodes. In Fortran one of
 *    the two nodes is always the second node of the element, which is the same only if the tropopause
 *    is below the third node of the element, as in the configuration files of this case.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "user/user_base.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using std::size_t;

namespace {

constexpr double kKf = 1.0 / (86400.0 * 1.0);     // the damping rate of the wind at the surface [s-1]
constexpr double kKrad = 1.0 / (86400.0 * 15.0);  // the relaxation rate of the temperature [s-1]
constexpr double kLapseRate = 6.5e-3;             // the lapse rate of the troposphere [K/m]
constexpr double kZstrato = 1.2e4;                // the height of the tropopause [m]
constexpr double kTempStrato = 212.0;             // the temperature of the stratosphere [K]
constexpr double kDelTempStrato = 2.0;            // the increment of the temperature at the tropopause [K]
constexpr double kDelTy = 60.0;                   // the difference of Teq between the equator and the poles [K]
constexpr double kSigb = 0.7;                     // the top of the layer of the damping of the wind (p / p_sfc)

//! The two adjacent nodes of a column between which the tropopause is.
struct TropopauseNodes {
    size_t ke_z = 0;            //!< layer of the elements
    size_t p_z = 0;             //!< the lower node in the element; the upper one is p_z + 1
    double weight_lower = 0.0;  //!< weight of the lower node in the linear interpolation
};

//! The heights are those of the first column: they must be the same in all the columns (no topography).
//! @throws std::runtime_error if the tropopause is outside the domain.
TropopauseNodes FindTropopause(const mesh::LocalMesh3D& lcmesh, size_t np)
{
    const auto zlev = lcmesh.zlev();
    const size_t nh = lcmesh.lat2D().extent(0), ne2D = lcmesh.lat2D().extent(1);
    const size_t nv = np / nh, ne_z = static_cast<size_t>(lcmesh.Ne()) / ne2D;
    for (size_t ke_z = 0; ke_z < ne_z; ++ke_z) {
        for (size_t p_z = 0; p_z + 1 < nv; ++p_z) {
            const double z_lower = zlev(p_z * nh, ke_z * ne2D), z_upper = zlev((p_z + 1) * nh, ke_z * ne2D);
            if (z_lower <= kZstrato && kZstrato <= z_upper) {
                return {ke_z, p_z, (z_upper - kZstrato) / (z_upper - z_lower)};
            }
        }
    }
    throw std::runtime_error("Menou_Rauscher_2009: the tropopause (12 km) is outside the vertical domain");
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void Update(AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    double TEMP0 = 264.0;  // the temperature of the initial state [K]: Table 1 of Heng et al. (2011)
    ReadNamelist(conf, "PARAM_EXP", {{"TEMP0", TEMP0}}, "Held_Suarez_setup");
    auto& aux = atmos.Vars().AuxVars();
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstT(aux[AtmosVars::DENS_hyd], aux[AtmosVars::PRES_hyd], TEMP0,
                                                        common::Const().PRE00);
}

void User::Update(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    common::ProfScope prof("USER_update", 1);
    auto& prg = atmos.Vars().PrgVars();
    auto& aux = atmos.Vars().AuxVars();
    auto& PT = aux[AtmosVars::PT];
    atmos.Vars().CalcDiagVar("PT", PT);

    const auto& c = common::Const();
    const double dt = atmos.TimeManager().DtSec(), Rdry = c.Rdry, PI = c.PI, gamm = c.CPdry / c.CVdry;
    constexpr double kSfcTemp = kTempStrato + kZstrato * kLapseRate - kDelTempStrato;
    const auto& mesh = atmos.MeshGM().Mesh();
    const auto h2d = mesh.RefElem3D().DeviceData().IndexH2Dto3D;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto m = mesh.LocalMesh(n).DeviceData();
        const auto densh = aux[AtmosVars::DENS_hyd].Local(n).DeviceData().val;
        const auto pres = aux[AtmosVars::PRES].Local(n).DeviceData().val;
        const auto pt = PT.Local(n).DeviceData().val;
        const auto ddens = prg[AtmosVars::DDENS].Local(n).DeviceData().val;
        const auto momx = prg[AtmosVars::MOMX].Local(n).DeviceData().val;
        const auto momy = prg[AtmosVars::MOMY].Local(n).DeviceData().val;
        const auto drhot = prg[AtmosVars::THERM].Local(n).DeviceData().val;
        const TropopauseNodes tropo = FindTropopause(mesh.LocalMesh(n), pres.extent(0));
        const size_t nh = m.lat2D.extent(0), ne2D = m.lat2D.extent(1);
        utility::ParallelFor(pres.extent(0), static_cast<size_t>(mesh.LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            // the lowest nodes of a column are the nodes p2D of the element ke2D
            const size_t p2D = static_cast<size_t>(h2d(p)), ke2D = static_cast<size_t>(m.EMap3Dto2D(ke));
            const double P = pres(p, ke), pres_sfc = pres(p2D, ke2D), sig = P / pres_sfc;
            const double rtauV = kKf * std::max(0.0, (sig - kSigb) / (1.0 - kSigb));

            const size_t p_tropo = p2D + tropo.p_z * nh, ke_tropo = ke2D + tropo.ke_z * ne2D;
            const double sig_strat = (tropo.weight_lower * pres(p_tropo, ke_tropo) +
                                      (1.0 - tropo.weight_lower) * pres(p_tropo + nh, ke_tropo)) /
                                     pres_sfc;
            const double dz = m.zlev(p, ke) - kZstrato, half_dtemp = 0.5 * kLapseRate * dz;
            const double t_vert = dz <= 0.0 ? kSfcTemp - kLapseRate * (kZstrato + 0.5 * dz) +
                                                  std::sqrt(half_dtemp * half_dtemp + kDelTempStrato * kDelTempStrato)
                                            : kTempStrato;
            const double beta_trop = std::max(0.0, std::sin(0.5 * PI * (sig - sig_strat) / (1.0 - sig_strat)));
            const double s = std::sin(m.lat2D(p2D, ke2D));
            const double teq = t_vert + beta_trop * kDelTy * (1.0 / 3.0 - s * s);

            const double dens = densh(p, ke) + ddens(p, ke), T = P / (Rdry * dens);
            momx(p, ke) /= 1.0 + dt * rtauV;
            momy(p, ke) /= 1.0 + dt * rtauV;
            drhot(p, ke) -= dt * kKrad * (1.0 - teq / T) * dens * pt(p, ke) /
                            (1.0 + dt * kKrad * (1.0 + (gamm - 1.0) * teq / T));
        });
    }
    utility::Fence();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
