/*
 * @par Description
 * The user part of the test case moist_Held_Suarez_TJ2016 (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/Earth_like_atm/dyncore_test/moist_Held_Suarez_TJ2016): the moist variant of the
 * Held-Suarez test of Thatcher and Jablonowski (2016, GMD, 9, 1263-1292), with the large-scale condensation
 * (MP_TYPE = 'LSCOND') and the surface fluxes from the sea.
 *
 * The initial state: the zonal jets in balance of Ullrich et al. (2014, QJRMS, 140, 1590-1602) for the shallow
 * atmosphere, whose virtual temperature is that of the balance, with the vapor and a perturbation of the wind.
 *
 * The time integration: the sea surface temperature is a function of the latitude. With USER_do = .true., the
 * boundary layer mixing (bl_mixing.hpp) and, after the dynamics of each step, the implicit Rayleigh damping of the
 * horizontal momentum near the surface and the Newtonian relaxation of the temperature, as in Held_Suarez_1994
 * but with other parameters.
 *
 * As in Fortran, the perturbation differs from that of the reference code of DCMIP2016 (baroclinic_wave_test.f90): it
 * is not cut off at the distance d0 from its center, and the meridional wind has cos(lonc) in place of cos(latc).
 *
 * Differences from the Fortran version:
 *  - Nothing is forced if USER_do = .false. (Fortran forces also in that case).
 *  - The filter (APPLY_NewFilter) and other variables for the mixing (BL_VARS_CONTAINER_ID) are not supported
 *    (std::invalid_argument).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

#include "bl_mixing.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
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
constexpr double kTempStrato = 200.0;           // the equilibrium temperature of the stratosphere [K]
constexpr double kSfcTempEq = 294.0;            // that of the surface at the equator [K]
constexpr double kDelTy = 65.0;                 // its difference between the equator and the poles [K]
constexpr double kDelPTz = 10.0;                // the vertical difference of the potential temperature [K]
constexpr double kSigb = 0.7;                   // the top of the layer of the damping of the wind (p / p_sfc)

constexpr double kTemp0E = 310.0, kTemp0P = 240.0;  // the initial surface temperature at the equator and the poles [K]
constexpr double kTemp0 = 0.5 * (kTemp0E + kTemp0P);

//! PARAM_USER, with which only USER_do may differ from the default.
bool ReadUserParams(const std::string& conf)
{
    bool USER_do = false, APPLY_NewFilter = false;
    int BL_VARS_CONTAINER_ID = 1;  // ATM_VARS_CONTAINER_PRIMARY_ID
    std::string FilterShape = "GAUSSIAN";
    double FilterWidthFac = 1.0;
    ReadNamelist(conf, "PARAM_USER",
                 {{"USER_do", USER_do}, {"BL_VARS_CONTAINER_ID", BL_VARS_CONTAINER_ID},
                  {"APPLY_NewFilter", APPLY_NewFilter}, {"FilterShape", FilterShape},
                  {"FilterWidthFac", FilterWidthFac}},
                 "USER_setup");
    if (APPLY_NewFilter) throw std::invalid_argument("PARAM_USER: APPLY_NewFilter is not supported");
    if (BL_VARS_CONTAINER_ID != 1) throw std::invalid_argument("PARAM_USER: BL_VARS_CONTAINER_ID must be 1");
    return USER_do;
}

struct State {
    double dens, pres, umet, vmet, qv;
};

//! The initial state at a point (Fortran calc_initial_state_1pt).
State CalcInitialState(double lon, double lat, double z, double Vp, double Qv_max)
{
    constexpr double kGamma = 5.0e-3;  // lapse rate [K/m]
    constexpr double kK = 3.0;         // power of the temperature field
    constexpr double kZt = 1.5e4;      // top of the perturbation [m]
    constexpr double kD0 = 1.0 / 6.0;  // its horizontal scale / RPlanet
    constexpr double kPresHW = 3.0e4;  // the width of the vapor in the pressure [Pa]
    const auto& c = common::Const();
    const double lat_hw = 2.0 * c.PI / 9.0, lonc = c.PI / 9.0, latc = 2.0 * c.PI / 9.0;
    const double cs = std::cos(lat), sn = std::sin(lat);

    const double B = (kTemp0E - kTemp0P) / ((kTemp0E + kTemp0P) * kTemp0P);
    const double C = 0.5 * (kK + 2.0) * (kTemp0E - kTemp0P) / (kTemp0E * kTemp0P);
    const double zs = z / (2.0 * c.Rdry * kTemp0 / c.GRAV);
    const double ez = std::exp(kGamma / kTemp0 * z), gz = std::exp(-(zs * zs)), hz = 1.0 - 2.0 * (zs * zs);
    const double tau1 = 1.0 / kTemp0 * ez + B * hz * gz, tau2 = C * hz * gz;
    const double int_tau1 = 1.0 / kGamma * (ez - 1.0) + B * z * gz, int_tau2 = C * z * gz;

    State s{};
    const double cs3 = cs * cs * cs, cs5 = cs3 * cs * cs, fac = cs3 - kK / (kK + 2.0) * cs5;
    const double temp_v = 1.0 / (tau1 - tau2 * fac);
    s.pres = c.PRE00 * std::exp(c.GRAV / c.Rdry * (-int_tau1 + int_tau2 * fac));
    s.dens = s.pres / (c.Rdry * temp_v);

    const double U = c.GRAV / c.RADIUS * kK * int_tau2 * (cs * cs - cs3 * cs) * temp_v;
    const double omg_r = c.OHM * c.RADIUS * cs;
    s.umet = -omg_r + std::sqrt(omg_r * omg_r + c.RADIUS * cs * U);

    const double zt = z / kZt, dlon = lon - lonc;
    const double taper =
        zt < 1.0 ? 16.0 * Vp / (3.0 * std::sqrt(3.0)) * (1.0 - 3.0 * zt * zt + 2.0 * zt * zt * zt) : 0.0;
    const double dist = std::acos(std::sin(latc) * sn + std::cos(latc) * cs * std::cos(dlon));
    const double a = 0.5 * c.PI * dist / kD0, ca = std::cos(a);
    const double amp = taper * (ca * ca * ca * std::sin(a)) / std::sin(dist);
    s.umet -= amp * (-std::sin(latc) * cs + std::cos(latc) * sn * std::cos(dlon));
    s.vmet = amp * std::cos(lonc) * std::sin(dlon);

    if (s.pres > 1.0e4) {
        const double y2 = (lat / lat_hw) * (lat / lat_hw), x = (s.pres - c.PRE00) / kPresHW;
        s.qv = Qv_max * std::exp(-(y2 * y2)) * std::exp(-(x * x));
    }
    return s;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserParams(conf)), conf_(conf) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void SetupVars(AtmosComponent& atmos) override;
    void CalcTendency(AtmosComponent& atmos) override;
    void Update(AtmosComponent& atmos) override;

private:
    std::string conf_;
    std::optional<BLMixing> bl_mixing_;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    double Vp = 1.0;         // the amplitude of the perturbation of the wind [m/s]
    double Qv_max = 18.0e-3;  // the maximum of the specific humidity [kg/kg]
    ReadNamelist(conf, "PARAM_EXP", {{"Vp", Vp}, {"Qv_max", Qv_max}}, "moist_Held_Suarez_setup");
    auto& vars = atmos.Vars();
    if (vars.IndexQV() < 0) throw std::invalid_argument("moist_Held_Suarez_TJ2016: ATMOS_PHY_MP_DO must be .true.");
    auto& DDENS = vars.PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = vars.PrgVars()[AtmosVars::THERM];
    auto& MOMX = vars.PrgVars()[AtmosVars::MOMX];
    auto& MOMY = vars.PrgVars()[AtmosVars::MOMY];
    auto& DENS_hyd = vars.AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];
    auto& QV = vars.Tracers()[vars.IndexQV()];
    const auto vapor = common::TracerGet(vars.IndexQV()).attr;
    const auto& c = common::Const();
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstT(DENS_hyd, PRES_hyd, kTemp0, c.PRE00);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    const auto& mesh = atmos.MeshGM().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const common::CubedSphereCoordCnv cnv(lcmesh.PanelID());
        const auto pos = lcmesh.pos_en();
        const auto zlev = lcmesh.zlev();
        const auto lon2D = lcmesh.lon2D(), lat2D = lcmesh.lat2D();
        const auto gam = lcmesh.gam();
        const auto rh = DENS_hyd.Local(n).val(), ph = PRES_hyd.Local(n).val(), dd = DDENS.Local(n).val();
        const auto drt = DRHOT.Local(n).val(), mx = MOMX.Local(n).val(), my = MOMY.Local(n).val();
        const auto qv = QV.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                const size_t h = p % lat2D.extent(0), ke2D = ke % lat2D.extent(1);
                const State s = CalcInitialState(lon2D(h, ke2D), lat2D(h, ke2D), zlev(p, ke), Vp, Qv_max);
                const double cv = c.CVdry + (vapor.CV - c.CVdry) * s.qv, cp = c.CPdry + (vapor.CP - c.CPdry) * s.qv;
                qv(p, ke) = s.qv;
                dd(p, ke) = s.dens - rh(p, ke);
                drt(p, ke) = c.PRE00 * (std::pow(s.pres / c.PRE00, cv / cp) / (cp - cv) -
                                        std::pow(ph(p, ke) / c.PRE00, c.CVdry / c.CPdry) / c.Rdry);
                const common::Vec2 mom = cnv.LonLat2CSVec(pos(p, ke, 0), pos(p, ke, 1), gam(p, ke),
                                                          {s.dens * s.umet, s.dens * s.vmet});
                mx(p, ke) = mom.v1;
                my(p, ke) = mom.v2;
            }
        }
    }
    for (auto* f : {&DDENS, &DRHOT, &MOMX, &MOMY, &QV}) f->UpdateDevice();
}

void User::SetupVars(AtmosComponent& atmos)
{
    const auto& mesh = atmos.MeshGM().Mesh();
    if (UserDo()) bl_mixing_.emplace(conf_, mesh);
    AtmosPhySfc* const sfc = atmos.PhySfc();
    if (sfc == nullptr) return;
    const double width = 26.0 * common::Const().PI / 180.0;
    auto& temp = sfc->SfcTemp();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto lat2D = mesh.LocalMesh(n).lat2D();
        const auto t = temp.Local(n).val();
        for (size_t ke = 0; ke < lat2D.extent(1); ++ke) {
            for (size_t p = 0; p < lat2D.extent(0); ++p) {
                const double y = lat2D(p, ke) / width;
                t(p, ke) = 29.0 * std::exp(-0.5 * (y * y)) + 271.0;
            }
        }
    }
    temp.UpdateDevice();
}

void User::CalcTendency(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    common::ProfScope prof("USER_calc_tendency", 1);
    auto& PT = atmos.Vars().AuxVars()[AtmosVars::PT];
    atmos.Vars().CalcDiagVar("PT", PT);
    bl_mixing_->AddTendency(atmos.Vars(), PT);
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
    const double dt = atmos.TimeManager().DtSec(), PRE00 = c.PRE00;
    const double kappa = c.Rdry / c.CPdry, gamm = c.CPdry / c.CVdry;
    const auto& mesh = atmos.MeshGM().Mesh();
    const auto h2d = mesh.RefElem3D().DeviceData().IndexH2Dto3D;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto m = mesh.LocalMesh(n).DeviceData();
        const auto densh = aux[AtmosVars::DENS_hyd].Local(n).DeviceData().val;
        const auto pres = aux[AtmosVars::PRES].Local(n).DeviceData().val;
        const auto rtot = aux[AtmosVars::Rtot].Local(n).DeviceData().val;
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
            const double dens = densh(p, ke) + ddens(p, ke), T = P / (rtot(p, ke) * dens);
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
