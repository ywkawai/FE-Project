/*
 * @par Description
 * The user part of the test case baroclinic_wave_global (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/baroclinic_wave_global): the baroclinic wave on the sphere of
 * Jablonowski and Williamson (2006, QJRMS, 132, 2943-2975).
 *
 * The initial state: the zonal jets in the hydrostatic and gradient wind balance,
 *   u = U0 cos(eta_v)^(3/2) sin(2 lat)^2,  eta_v = pi (eta - ETA0) / 2,  eta = p / REF_PRES,
 * with a Gaussian perturbation of u. At the nodes of an element of a higher order, eta of the
 * height is obtained with Newton's method from the geopotential, which gives the pressure and
 * the temperature; PRES_hyd, DENS_hyd, MOMX and MOMY are the L2 projections of the values at
 * these nodes. DDENS, DRHOT and MOMZ are zero. The height is that over the topography of the
 * test case, or over the flat surface with skip_topo.
 *
 * Differences from the Fortran version:
 *  - A NaN in Newton's method is also an error (Fortran takes it as converged).
 *  - Fortran sets u at the poles to zero; here it is that of the formula, zero except for rounding errors.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "preprocess/mkinit_util.hpp"
#include "preprocess/mktopo_util.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using std::size_t;

namespace {

constexpr double kETA0 = 0.252;     // eta of the jet
constexpr double kETAt = 0.2;       // eta of the tropopause
constexpr double kDELTAT = 4.8e5;   // the empirical temperature difference [K]

//! PARAM_EXP of baroclinic_wave_global (the defaults are those of Fortran).
struct ExpParams {
    double REF_TEMP = 288.0, REF_PRES = 1.0e5;  //!< [K], [Pa]
    double LAPSE_RATE = 5.0e-3;                 //!< [K/m]
    double U0 = 35.0;                           //!< the parameter of the maximum of the jet [m/s]
    double Up = 1.0;                            //!< the amplitude of the perturbation [m/s]
    double Lp = 0.0;                            //!< its width [m]; RPlanet / 10 by default
    double Lon_c = 0.0, Lat_c = 0.0;            //!< its center [rad]; pi / 9 and 2 pi / 9 by default
    int IniIntrpPolyOrder_h = 8, IniIntrpPolyOrder_v = 8;
    bool skip_topo = false;
};

ExpParams ReadExpParams(const std::string& conf)
{
    const auto& c = common::Const();
    ExpParams p;
    p.Lp = c.RADIUS / 10.0;
    p.Lon_c = c.PI / 9.0;
    p.Lat_c = 2.0 / 9.0 * c.PI;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP",
                 {NML(REF_TEMP), NML(REF_PRES), NML(LAPSE_RATE), NML(U0), NML(Up), NML(Lp), NML(Lon_c), NML(Lat_c),
                  NML(IniIntrpPolyOrder_h), NML(IniIntrpPolyOrder_v), NML(skip_topo)},
                 "BAROCLINIC_WAVE_setup");
#undef NML
    return p;
}

//! The horizontal variation of the geopotential (Fortran get_thermal_wind_balance_1point_geopot_hvari).
struct GeopotHvari {
    double v1, v2;
};
GeopotHvari CalcGeopotHvari(double lat, double U0)
{
    const auto& c = common::Const();
    const double s = std::sin(lat), cs = std::cos(lat), s2 = s * s, c2 = cs * cs;
    return {U0 * (-2.0 * (s2 * s2 * s2) * (c2 + 1.0 / 3.0) + 10.0 / 63.0),
            c.RADIUS * c.OHM * (8.0 / 5.0 * (c2 * cs) * (s2 + 2.0 / 3.0) - 0.25 * c.PI)};
}

struct State {
    double pres, temp, vel_lon;
};

//! The pressure, the temperature and the zonal wind at the height z, with Newton's method for eta
//! (Fortran get_thermal_wind_balance_1point_itr).
//! @throws std::runtime_error if it does not converge.
State SolveThermalWindBalance(const GeopotHvari& hvari, double lat, double z, const ExpParams& e)
{
    constexpr int kItrMax = 1000;
    constexpr double kConvEps = 5e-15;
    const auto& c = common::Const();
    constexpr double t = kETAt, t2 = t * t, t3 = t2 * t, t4 = t3 * t, t5 = t4 * t;

    double eta = 1.0e-8, eta_save = eta, del_eta = 1.0, temp = 0.0, cos_3ov2 = 0.0;
    for (int itr = 0; !(std::abs(del_eta) <= kConvEps); ++itr) {
        if (itr > kItrMax) {
            std::ostringstream msg;
            msg << "baroclinic_wave_global: Newton's method for eta does not converge at (lat, z) = (" << lat << ", "
                << z << "): del_eta = " << del_eta << ", eta = " << eta << ", temp = " << temp;
            throw std::runtime_error(msg.str());
        }
        const double etav = 0.5 * c.PI * (eta - kETA0);
        const double cos_1ov2 = std::sqrt(std::cos(etav));
        cos_3ov2 = cos_1ov2 * cos_1ov2 * cos_1ov2;

        temp = e.REF_TEMP * std::pow(eta, c.Rdry * e.LAPSE_RATE / c.GRAV);
        double geopot = c.GRAV / e.LAPSE_RATE * (e.REF_TEMP - temp);
        if (kETAt > eta) {
            const double d = kETAt - eta, d2 = d * d;
            const double h2 = eta * eta, h3 = h2 * eta, h4 = h2 * h2, h5 = h4 * eta;
            temp += kDELTAT * (d2 * d2 * d);
            geopot -= c.Rdry * kDELTAT *
                      ((std::log(eta / kETAt) + 137.0 / 60.0) * t5 - 5.0 * t4 * eta + 5.0 * t3 * h2 -
                       10.0 / 3.0 * t2 * h3 + 1.25 * t * h4 - 0.2 * h5);
        }
        temp += 0.75 * eta * c.PI * e.U0 / c.Rdry * std::sin(etav) * cos_1ov2 *
                (hvari.v1 * 2.0 * cos_3ov2 + hvari.v2);
        geopot += e.U0 * cos_3ov2 * (hvari.v1 * cos_3ov2 + hvari.v2);

        del_eta = -(-c.GRAV * z + geopot) * (-eta / (c.Rdry * temp));
        eta_save = eta;
        eta = eta + del_eta;
    }
    const double s = std::sin(2.0 * lat);
    return {eta_save * e.REF_PRES, temp, e.U0 * cos_3ov2 * (s * s)};
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    const auto& c = common::Const();
    const double Rdry = c.Rdry, RPlanet = c.RADIUS, dom_zmax = atmos.MeshGM().Params().dom_zmax;
    const ExpParams e = ReadExpParams(conf);
    auto& MOMX = atmos.Vars().PrgVars()[AtmosVars::MOMX];
    auto& MOMY = atmos.Vars().PrgVars()[AtmosVars::MOMY];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];

    const auto& elem = atmos.Mesh().Elem();
    const element::HexahedralElement elem_intrp(e.IniIntrpPolyOrder_h, e.IniIntrpPolyOrder_v, elem.IsLumpedMatrix());
    const size_t np = static_cast<size_t>(elem.Np()), npi = static_cast<size_t>(elem_intrp.Np());
    const size_t nhi = static_cast<size_t>(elem_intrp.Nnode_h1D() * elem_intrp.Nnode_h1D());
    std::vector<double> proj_buf(np * npi);
    const utility::HostView<double, 2> proj(proj_buf.data(), np, npi);
    elem.GenL2ProjMat(elem_intrp, proj);
    const auto x1 = elem_intrp.x1(), x2 = elem_intrp.x2(), x3 = elem_intrp.x3();

    const auto& mesh = atmos.Mesh().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const common::CubedSphereCoordCnv cnv(lcmesh.PanelID());
        const auto pos_ev = lcmesh.pos_ev();
        const auto EToV = lcmesh.EToV();
        // the coordinate d at the position xi (-1..1) between the vertices v0 and v1 (0-based) of an element
        const auto coord = [&](size_t ke, size_t v0, size_t v1, size_t d, double xi) {
            const double a = pos_ev(static_cast<size_t>(EToV(ke, v0)), d);
            const double b = pos_ev(static_cast<size_t>(EToV(ke, v1)), d);
            return a + 0.5 * (xi + 1.0) * (b - a);
        };
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val();
        const auto mx = MOMX.Local(n).val(), my = MOMY.Local(n).val();

        // the quantities on the horizontal nodes of an element
        struct Horizontal {
            double alpha, beta, lat, topo, u_dash;
            GeopotHvari hvari;
        };
        std::vector<Horizontal> hor(nhi);
        std::vector<double> pres(npi), dens(npi), momx(npi), momy(npi);
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            for (size_t h = 0; h < nhi; ++h) {
                const double alpha = coord(ke, 0, 1, 0, x1(h)), beta = coord(ke, 0, 3, 1, x2(h));
                const common::Vec2 pos = cnv.CS2LonLatPos(alpha, beta, 1.0);
                const double r = RPlanet / e.Lp * mkinit_util::CentralAngle(pos.v1, pos.v2, e.Lon_c, e.Lat_c);
                hor[h] = {alpha, beta, pos.v2,
                          e.skip_topo ? 0.0 : mktopo_util::BarocWaveGlobalJW2006(e.U0, kETA0, pos.v2),
                          e.Up * std::exp(-(r * r)), CalcGeopotHvari(pos.v2, e.U0)};
            }
            for (size_t q = 0; q < npi; ++q) {
                const Horizontal& h = hor[q % nhi];
                const double zeta = coord(ke, 0, 4, 2, x3(q));
                const double z = zeta + (1.0 - zeta / dom_zmax) * h.topo;
                const State s = SolveThermalWindBalance(h.hvari, h.lat, z, e);
                const common::Vec2 vel = cnv.LonLat2CSVec(h.alpha, h.beta, 1.0, {s.vel_lon + h.u_dash, 0.0});
                pres[q] = s.pres;
                dens[q] = s.pres / (Rdry * s.temp);
                momx[q] = dens[q] * vel.v1;
                momy[q] = dens[q] * vel.v2;
            }
            for (size_t p = 0; p < np; ++p) {
                double sum_pres = 0.0, sum_dens = 0.0, sum_momx = 0.0, sum_momy = 0.0;
                for (size_t q = 0; q < npi; ++q) {
                    sum_pres += proj(p, q) * pres[q];
                    sum_dens += proj(p, q) * dens[q];
                    sum_momx += proj(p, q) * momx[q];
                    sum_momy += proj(p, q) * momy[q];
                }
                ph(p, ke) = sum_pres;
                rh(p, ke) = sum_dens;
                mx(p, ke) = sum_momx;
                my(p, ke) = sum_momy;
            }
        }
    }
    for (auto* f : {&PRES_hyd, &DENS_hyd, &MOMX, &MOMY}) f->UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
