/*
 * @par Description
 * The user part of the test case baroclinic_wave (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/baroclinic_wave): the baroclinic wave in a channel on a
 * beta-plane of Ullrich et al. (2015, QJRMS, 141, 2972-2988).
 *
 * The initial state: the zonal jet in the hydrostatic and geostrophic balance,
 *   U = -U0 sin(pi y / Ly)^2 ln(eta) exp(-(ln(eta) / b)^2),   eta = p / REF_PRES,
 * with a Gaussian perturbation of U.
 *   1. At the nodes in the (y, z) section of an element of a higher order, eta of the
 *      height is obtained with Newton's method from the geopotential, which gives the
 *      pressure and the temperature.
 *   2. PRES_hyd, DENS_hyd and MOMX are the L2 projections of the values at these nodes.
 *   3. The highest vertical mode of DENS_hyd is removed.
 * DDENS, DRHOT, MOMY and MOMZ are zero.
 *
 * Differences from the Fortran version:
 *  - exp_geostrophic_balance_correction, which returns at its beginning, is not ported.
 *  - The initial state is computed on the host.
 *  - The momentum at the nodes of the interpolation is computed once per element, not for
 *    each node of the projection (the same up to rounding errors).
 *  - A NaN in Newton's method is also an error (Fortran takes it as converged).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "element/scale_element_hexahedral.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using std::size_t;

namespace {

//! PARAM_EXP of baroclinic_wave (the defaults are those of Fortran).
struct ExpParams {
    double REF_TEMP = 288.0, REF_PRES = 1.0e5;  //!< [K], [Pa]
    double LAPSE_RATE = 5.0e-3;                 //!< [K/m]
    double phi0Deg = 45.0;                      //!< the latitude of the center of the beta-plane
    double U0 = 35.0, b = 2.0;                  //!< the amplitude [m/s] and the vertical half-width of the jet
    double Up = 1.0, Lp = 600.0e3;              //!< the amplitude [m/s] and the width [m] of the perturbation
    double Xc = 2000.0e3, Yc = 2500.0e3;        //!< the center of the perturbation
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP",
                 {NML(REF_TEMP), NML(REF_PRES), NML(LAPSE_RATE), NML(phi0Deg), NML(U0), NML(b), NML(Up), NML(Lp),
                  NML(Xc), NML(Yc)},
                 "BAROCLINIC_WAVE_setup");
#undef NML
    return p;
}

//! The horizontal variation of the geopotential (Fortran get_thermal_wind_balance_1point_geopot_hvari).
double GeopotHvari(double y, double y0, double Ly, double f0, double beta0, double U0)
{
    const double pi = common::Const().PI;
    const double yphase = 2.0 * pi * y / Ly;
    const double Ly_pi = Ly / pi;
    return 0.5 * U0 *
           ((f0 - beta0 * y0) * (y - 0.5 * Ly * (1.0 + std::sin(yphase) / pi)) +
            0.5 * beta0 *
                (y * y - Ly * y / pi * std::sin(yphase) - 0.5 * (Ly_pi * Ly_pi) * (std::cos(yphase) + 1.0) -
                 Ly * Ly / 3.0));
}

struct PresTemp {
    double pres, temp;
};

//! The pressure and the temperature at the height z, with Newton's method for eta
//! (Fortran get_thermal_wind_balance_1point_itr).
//! @throws std::runtime_error if it does not converge.
PresTemp SolveThermalWindBalance(double geopot_hvari, double y, double z, const ExpParams& e)
{
    constexpr int kItrMax = 1000;
    constexpr double kConvEps = 1e-15;
    const auto& c = common::Const();

    double eta = 1.0e-8, del_eta = 1.0, temp = 0.0;
    for (int itr = 0; !(std::abs(del_eta) <= kConvEps); ++itr) {
        if (itr > kItrMax) {
            std::ostringstream msg;
            msg << "baroclinic_wave: Newton's method for eta does not converge at (y, z) = (" << y << ", " << z
                << "): del_eta = " << del_eta << ", eta = " << eta << ", temp = " << temp;
            throw std::runtime_error(msg.str());
        }
        const double ln_eta = std::log(eta);
        const double ln_eta_b = ln_eta / e.b;
        const double gauss = std::exp(-(ln_eta_b * ln_eta_b));
        const double temp_vfunc = std::pow(eta, c.Rdry * e.LAPSE_RATE / c.GRAV);
        temp = e.REF_TEMP * temp_vfunc + geopot_hvari / c.Rdry * (2.0 * (ln_eta_b * ln_eta_b) - 1.0) * gauss;
        const double geopot =
            e.REF_TEMP * c.GRAV / e.LAPSE_RATE * (1.0 - temp_vfunc) + geopot_hvari * ln_eta * gauss;
        del_eta = -(-c.GRAV * z + geopot) * (-eta / (c.Rdry * temp));
        eta = eta + del_eta;
    }
    return {eta * e.REF_PRES, temp};
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    // The order must be higher than that of the element for the quadrature of the L2 projection.
    constexpr int kIntrpPolyOrderMin = 8;

    const auto& c = common::Const();
    const auto& prm = atmos.MeshRM().Params();
    const ExpParams e = ReadExpParams(conf);
    auto& MOMX = atmos.Vars().PrgVars()[AtmosVars::MOMX];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];

    const auto& elem = atmos.Mesh().Elem();
    const element::HexahedralElement elem_intrp(std::max(kIntrpPolyOrderMin, elem.PolyOrder_h() + 1),
                                                std::max(kIntrpPolyOrderMin, elem.PolyOrder_v() + 1),
                                                elem.IsLumpedMatrix());
    const size_t np = static_cast<size_t>(elem.Np()), npi = static_cast<size_t>(elem_intrp.Np());
    const size_t nhi = static_cast<size_t>(elem_intrp.Nnode_h1D()), nvi = static_cast<size_t>(elem_intrp.Nnode_v());
    std::vector<double> proj_buf(np * npi), trunc_buf(np * np);
    const utility::HostView<double, 2> proj(proj_buf.data(), np, npi), trunc(trunc_buf.data(), np, np);
    elem.GenL2ProjMat(elem_intrp, proj);
    elem.GenModalTruncationMat(elem.PolyOrder_h(), elem.PolyOrder_v() - 1, trunc);
    const auto x1 = elem_intrp.x1(), x2 = elem_intrp.x2(), x3 = elem_intrp.x3();

    const double pi = c.PI;
    const double Ly = prm.dom_ymax - prm.dom_ymin, y0 = 0.5 * (prm.dom_ymax + prm.dom_ymin);
    const double phi0 = e.phi0Deg * pi / 180.0;
    const double f0 = 2.0 * c.OHM * std::sin(phi0), beta0 = (2.0 * c.OHM / c.RADIUS) * std::cos(phi0);

    const auto& mesh = atmos.Mesh().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const auto pos_ev = lcmesh.pos_ev();
        const auto EToV = lcmesh.EToV();
        // the coordinate d at the position xi (-1..1) between the vertices v0 and v1 (0-based) of an element
        const auto coord = [&](size_t ke, size_t v0, size_t v1, size_t d, double xi) {
            const double a = pos_ev(static_cast<size_t>(EToV(ke, v0)), d);
            const double b = pos_ev(static_cast<size_t>(EToV(ke, v1)), d);
            return a + 0.5 * (xi + 1.0) * (b - a);
        };
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val(), mx = MOMX.Local(n).val();
        const size_t nex = static_cast<size_t>(lcmesh.NeX()), ney = static_cast<size_t>(lcmesh.NeY());
        const size_t nez = static_cast<size_t>(lcmesh.NeZ());

        std::vector<PresTemp> pt(nhi * nvi);  // at the nodes (p2, p3) in the (y, z) section of the elements
        std::vector<double> pres(npi), dens(npi), momx(npi), dens_dg(np);
        for (size_t k = 0; k < nez; ++k) {
            for (size_t j = 0; j < ney; ++j) {
                const size_t ke_yz = (j + k * ney) * nex;
                for (size_t p3 = 0; p3 < nvi; ++p3) {
                    for (size_t p2 = 0; p2 < nhi; ++p2) {
                        const size_t p = (p2 + p3 * nhi) * nhi;
                        const double y = coord(ke_yz, 0, 3, 1, x2(p)), z = coord(ke_yz, 0, 4, 2, x3(p));
                        pt[p2 + p3 * nhi] =
                            SolveThermalWindBalance(GeopotHvari(y, y0, Ly, f0, beta0, e.U0), y, z, e);
                    }
                }
                for (size_t i = 0; i < nex; ++i) {
                    const size_t ke = i + ke_yz;
                    for (size_t q = 0; q < npi; ++q) {
                        const double x = coord(ke, 0, 1, 0, x1(q)), y = coord(ke, 0, 3, 1, x2(q));
                        const PresTemp& s = pt[q / nhi];
                        const double ln_eta = std::log(s.pres / e.REF_PRES), ln_eta_b = ln_eta / e.b;
                        const double sin_y = std::sin(pi * y / Ly), xr = x - e.Xc, yr = y - e.Yc;
                        const double u = -e.U0 * (sin_y * sin_y) * ln_eta * std::exp(-(ln_eta_b * ln_eta_b)) +
                                         e.Up * std::exp(-(xr * xr + yr * yr) / (e.Lp * e.Lp));
                        pres[q] = s.pres;
                        dens[q] = s.pres / (c.Rdry * s.temp);
                        momx[q] = dens[q] * u;
                    }
                    for (size_t p = 0; p < np; ++p) {
                        double sum_pres = 0.0, sum_dens = 0.0, sum_momx = 0.0;
                        for (size_t q = 0; q < npi; ++q) {
                            sum_pres += proj(p, q) * pres[q];
                            sum_dens += proj(p, q) * dens[q];
                            sum_momx += proj(p, q) * momx[q];
                        }
                        ph(p, ke) = sum_pres;
                        dens_dg[p] = sum_dens;
                        mx(p, ke) = sum_momx;
                    }
                    for (size_t p = 0; p < np; ++p) {
                        double s = 0.0;
                        for (size_t q = 0; q < np; ++q) s += trunc(p, q) * dens_dg[q];
                        rh(p, ke) = s;
                    }
                }
            }
        }
    }
    PRES_hyd.UpdateDevice();
    DENS_hyd.UpdateDevice();
    MOMX.UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
