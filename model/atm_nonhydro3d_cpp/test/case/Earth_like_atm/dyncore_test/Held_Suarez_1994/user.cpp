/*
 * @par Description
 * The user part of the test case Held_Suarez_1994 (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/Earth_like_atm/dyncore_test/Held_Suarez_1994): the benchmark
 * of the dynamical cores of Held and Suarez (1994, BAMS, 75, 1825-1830).
 *
 * The initial state: at rest, in the hydrostatic balance with the equilibrium temperature Teq;
 * the pressure at the height is obtained with Newton's method.
 *
 * The time integration (USER_do = .true.): after the dynamics of each step, the implicit
 * Rayleigh damping of the horizontal momentum near the surface and the Newtonian relaxation
 * of the temperature toward Teq. The heating is Q = rho CPdry (Teq - T) / tauT, i.e. the
 * temperature equation is dT/dt = R/Cp T/p dp/dt + (Teq - T) / tauT.
 *
 * Differences from the Fortran version:
 *  - Nothing is forced if USER_do = .false. (Fortran forces also in that case).
 *  - A NaN in Newton's method is also an error (Fortran takes it as converged).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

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
constexpr double kSfcTempEq = 315.0;            // the surface temperature at the equator [K]
constexpr double kDelTy = 60.0;                 // its difference between the equator and the poles [K]
constexpr double kDelPTz = 10.0;                // the vertical difference of the potential temperature [K]
constexpr double kSigb = 0.7;                   // the top of the layer of the damping of the wind (p / p_sfc)

constexpr int kItrMax = 1000;
constexpr double kConvEps = 1e-15;

//! @throws std::runtime_error as Newton's method for var does not converge.
[[noreturn]] void ThrowNoConvergence(const char* var, double lat, double z, double value, double del)
{
    std::ostringstream msg;
    msg << "Held_Suarez_1994: Newton's method for " << var << " does not converge at (lat, z) = (" << lat << ", " << z
        << "): " << var << " = " << value << ", the last change = " << del;
    throw std::runtime_error(msg.str());
}

//! Teq as a function of exner in the troposphere: (c1 + c2 log(exner)) exner.
struct TeqCoef {
    double c1, c2;
    double Geopot(double exner, double ln_exner) const
    {
        return -common::Const().CPdry * (c2 * exner * ln_exner + (exner - 1.0) * (c1 - c2));
    }
};

//! exner where Teq is kTempStrato (Fortran calc_exner_at_strato).
double CalcExnerAtStrato(const TeqCoef& t, double lat)
{
    double exner = 0.1, del = 1.0;
    for (int itr = 0; !(std::abs(del) <= kConvEps); ++itr) {
        if (itr > kItrMax) ThrowNoConvergence("exner", lat, 0.0, exner, del);
        const double ln_exner = std::log(exner);
        del = -(exner * (t.c1 + t.c2 * ln_exner) - kTempStrato) / (t.c2 * ln_exner + t.c1 + t.c2);
        exner += del;
    }
    return exner;
}

//! The part of the initial state that depends only on the latitude.
struct Column {
    explicit Column(double lat_) : lat(lat_)
    {
        const auto& c = common::Const();
        const double s = std::sin(lat), cs = std::cos(lat);
        teq = {kSfcTempEq - kDelTy * (s * s), -c.CPdry / c.Rdry * kDelPTz * (cs * cs)};
        const double exner = CalcExnerAtStrato(teq, lat);
        ln_exner_strato = std::log(exner);
        geopot_strato = teq.Geopot(exner, ln_exner_strato);
    }
    double lat;
    TeqCoef teq{};
    double ln_exner_strato = 0.0, geopot_strato = 0.0;
};

struct State {
    double dens, pres;
};

//! The hydrostatic state at the height z (Fortran calc_hydrostatic_state_1pt).
State CalcHydrostaticState(const Column& col, double z)
{
    const auto& c = common::Const();
    double eta = 1.0e-8, del = 1.0, temp = 0.0;
    for (int itr = 0; !(std::abs(del) <= kConvEps); ++itr) {
        if (itr > kItrMax) ThrowNoConvergence("eta", col.lat, z, eta, del);
        const double exner = std::pow(eta, c.Rdry / c.CPdry), ln_exner = std::log(exner);
        temp = (col.teq.c1 + col.teq.c2 * ln_exner) * exner;
        double geopot;
        if (temp <= kTempStrato) {
            geopot = col.geopot_strato + c.CPdry * kTempStrato * (col.ln_exner_strato - ln_exner);
            temp = kTempStrato;
        } else {
            geopot = col.teq.Geopot(exner, ln_exner);
        }
        del = -(-c.GRAV * z + geopot) * (-eta / (c.Rdry * temp));
        eta += del;
    }
    const double pres = eta * c.PRE00;
    return {pres / (c.Rdry * temp), pres};
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void Update(AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    double TEMP0 = 280.0;  // the temperature of the basic state [K]
    ReadNamelist(conf, "PARAM_EXP", {{"TEMP0", TEMP0}}, "Held_Suarez_setup");
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = atmos.Vars().PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    const auto& c = common::Const();
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstT(DENS_hyd, PRES_hyd, TEMP0, c.PRE00);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    const double PRE00 = c.PRE00, rgamm = c.CVdry / c.CPdry, coef = c.PRE00 / c.Rdry;
    const auto& mesh = atmos.MeshGM().Mesh();
    const size_t np = static_cast<size_t>(mesh.RefElem3D().Np());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const auto zlev = lcmesh.zlev();
        const auto lat2D = lcmesh.lat2D();
        const size_t nh = lat2D.extent(0), ne2D = lat2D.extent(1), ne = static_cast<size_t>(lcmesh.Ne());
        const auto rh = DENS_hyd.Local(n).val(), ph = PRES_hyd.Local(n).val();
        const auto dd = DDENS.Local(n).val(), drt = DRHOT.Local(n).val();
        for (size_t ke2D = 0; ke2D < ne2D; ++ke2D) {
            for (size_t h = 0; h < nh; ++h) {
                const Column col(lat2D(h, ke2D));
                for (size_t ke = ke2D; ke < ne; ke += ne2D) {
                    for (size_t p = h; p < np; p += nh) {
                        const State s = CalcHydrostaticState(col, zlev(p, ke));
                        dd(p, ke) = s.dens - rh(p, ke);
                        drt(p, ke) = coef * (std::pow(s.pres / PRE00, rgamm) - std::pow(ph(p, ke) / PRE00, rgamm));
                    }
                }
            }
        }
    }
    DDENS.UpdateDevice();
    DRHOT.UpdateDevice();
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
    const double dt = atmos.TimeManager().DtSec(), Rdry = c.Rdry, PRE00 = c.PRE00;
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
            const double P = pres(p, ke), lat = m.lat2D(p2D, ke2D);
            const double s = std::sin(lat), cs = std::cos(lat), s2 = s * s, cs2 = cs * cs;
            const double sigfac = std::max(0.0, (P / pres(p2D, ke2D) - kSigb) / (1.0 - kSigb));
            const double rtauT = kKa + (kKs - kKa) * sigfac * (cs2 * cs2), rtauV = kKf * sigfac;
            const double teq_trop =
                (kSfcTempEq - kDelTy * s2 - kDelPTz * std::log(P / PRE00) * cs2) * std::pow(P / PRE00, kappa);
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
