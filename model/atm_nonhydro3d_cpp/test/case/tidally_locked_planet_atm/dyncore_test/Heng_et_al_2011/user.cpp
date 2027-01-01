/*
 * @par Description
 * The user part of the test case Heng_et_al_2011 (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/tidally_locked_planet_atm/dyncore_test/Heng_et_al_2011): the
 * benchmark of the dynamical cores for a tidally locked Earth of Heng, Menou and Phillipps (2011,
 * MNRAS, 413, 2380-2402). The rotation is that of a period of 365 days (CONST_OHM in the
 * configuration files), and the substellar point is at the longitude of 180 degrees.
 *
 * The initial state: an isothermal atmosphere of TEMP0 at rest.
 *
 * The time integration (USER_do = .true.): after the dynamics of each step, the implicit
 * Rayleigh damping of the horizontal momentum near the surface and the Newtonian relaxation
 * of the temperature toward Teq, as Held_Suarez_1994 except for Teq. The heating is
 * Q = rho CPdry (Teq - T) / tauT, i.e. dT/dt = R/Cp T/p dp/dt + (Teq - T) / tauT.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "user/user_base.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using std::size_t;

namespace {

constexpr double kKf = 1.0 / (86400.0 * 1.0);   // the damping rate of the wind at the surface [s-1]
constexpr double kKa = 1.0 / (86400.0 * 40.0);  // the relaxation rate of the temperature [s-1]
constexpr double kKs = 1.0 / (86400.0 * 4.0);   // that at the surface of the equator [s-1]
constexpr double kTempStrato = 200.0;           // the temperature of the stratosphere [K]
constexpr double kSfcTemp = 315.0;              // the surface temperature at the terminator [K]
constexpr double kDelT = 60.0;                  // its difference between the substellar point and the terminator [K]
constexpr double kDelPTz = 10.0;                // the vertical difference of the potential temperature [K]
constexpr double kSigb = 0.7;                   // the top of the layer of the damping of the wind (p / p_sfc)

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void Update(AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    double TEMP0 = 264.0;  // the temperature of the initial state [K]: Table 1 of Heng et al. (2011)
    ReadNamelist(conf, "PARAM_EXP", {{"TEMP0", TEMP0}}, "Heng2011_setup");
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
    const double dt = atmos.TimeManager().DtSec(), Rdry = c.Rdry, PRE00 = c.PRE00, PI = c.PI;
    const double kappa = c.Rdry / c.CPdry, gamm = c.CPdry / c.CVdry;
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
        utility::ParallelFor(pres.extent(0), static_cast<size_t>(mesh.LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            // the lowest nodes of a column are the nodes p2D of the element ke2D
            const size_t p2D = static_cast<size_t>(h2d(p)), ke2D = static_cast<size_t>(m.EMap3Dto2D(ke));
            const double P = pres(p, ke), lon = m.lon2D(p2D, ke2D);
            const double cs = std::cos(m.lat2D(p2D, ke2D)), cs2 = cs * cs;
            const double sigfac = std::max(0.0, (P / pres(p2D, ke2D) - kSigb) / (1.0 - kSigb));
            const double rtauT = kKa + (kKs - kKa) * sigfac * (cs2 * cs2), rtauV = kKf * sigfac;
            const double teq_trop =
                (kSfcTemp + kDelT * std::cos(PI - lon) * cs - kDelPTz * std::log(P / PRE00) * cs2) *
                std::pow(P / PRE00, kappa);
            // not std::max: the device code of nvc++ cannot take the reference of the namespace-scope constant
            const double teq = teq_trop > kTempStrato ? teq_trop : kTempStrato;
            const double dens = densh(p, ke) + ddens(p, ke), T = P / (Rdry * dens);
            momx(p, ke) /= 1.0 + dt * rtauV;
            momy(p, ke) /= 1.0 + dt * rtauV;
            drhot(p, ke) -= dt * rtauT * (1.0 - teq / T) * dens * pt(p, ke) /
                            (1.0 + dt * rtauT * (1.0 + (gamm - 1.0) * teq / T));
        });
    }
    utility::Fence();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
