/*
 * @par Description
 * The user part of the test case mountain_wave_global (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/mountain_wave_global): the mountain wave on the sphere of
 * Tomita and Satoh (2004, Fluid Dyn. Res., 34, 357-400; Test Case 3).
 *
 * The initial state: the zonal flow u = U0 cos(lat) in the hydrostatic and gradient wind
 * balance, with a constant Brunt-Vaisala frequency, evaluated at the nodes at the height over
 * the topography.
 *
 * With USER_do of PARAM_USER, the history item PT_diff (perturbation of the potential
 * temperature) is available. The sponge layer of the Fortran version is not executed there
 * (after a return statement), and is not ported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>

#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_EXP of mountain_wave_global (the defaults are those of Fortran).
struct ExpParams {
    double U0 = 40.0;                    //!< the zonal wind at the equator [m/s]
    double THETA0 = 300.0;               //!< [K]; has no effect on the initial state (as in Fortran)
    double BruntVaisalaFreq = 1.87e-2;   //!< [s-1]
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP", {NML(U0), NML(BruntVaisalaFreq), NML(THETA0)}, "MOUNTAIN_WAVE_setup");
#undef NML
    return p;
}

//! The function of the latitude in the pressure at the surface (Fortran calc_G).
double CalcG(double U, double lat)
{
    const auto& c = common::Const();
    const double a = c.RADIUS, OMG = c.OHM, Grav = c.GRAV;
    const double cos_2lat = std::cos(2.0 * lat), cos_4lat = std::cos(4.0 * lat);
    const double g2 = (U * U) * (U * U + 4.0 * a * OMG * (U + a * OMG));
    const double g1 = (3.0 + 4.0 * cos_2lat + cos_4lat) * 2.0 * g2 -
                      (1.0 + cos_2lat) * 16.0 * U * Grav * a * (U + 2.0 * a * OMG) + 16.0 * ((a * Grav) * (a * Grav));
    return g1 / g2;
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
    const auto& c = common::Const();
    const ExpParams e = ReadExpParams(conf);
    const double Rdry = c.Rdry, Grav = c.GRAV, OHM = c.OHM, RPlanet = c.RADIUS, U0 = e.U0;
    const double h0_pres = Grav * Rdry / c.CPdry / (e.BruntVaisalaFreq * e.BruntVaisalaFreq);
    const double g_eq = CalcG(U0, 0.0), power = RPlanet * 0.25 / h0_pres;
    auto& MOMX = atmos.Vars().PrgVars()[AtmosVars::MOMX];
    auto& MOMY = atmos.Vars().PrgVars()[AtmosVars::MOMY];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];

    const auto h2d = atmos.Mesh().Elem().IndexH2Dto3D();
    const auto& mesh = atmos.MeshGM().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const common::CubedSphereCoordCnv cnv(lcmesh.PanelID());
        const auto pos = lcmesh.pos_en();
        const auto lat2D = lcmesh.lat2D();
        const auto zlev = lcmesh.zlev(), gam = lcmesh.gam();
        const auto emap = lcmesh.EMap3Dto2D();
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val();
        const auto mx = MOMX.Local(n).val(), my = MOMY.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            for (size_t p = 0; p < ph.extent(0); ++p) {
                const double lat = lat2D(static_cast<size_t>(h2d(p)), static_cast<size_t>(emap(ke)));
                const double cos_lat = std::cos(lat), u = U0 * cos_lat;
                const double pres_sfc = c.PRE00 * std::pow(g_eq / CalcG(U0, lat), power);
                const double temp = h0_pres / Rdry * (Grav - u * (u / RPlanet + 2.0 * OHM * cos_lat));
                const double fz = std::exp(-zlev(p, ke) / h0_pres);
                ph(p, ke) = pres_sfc * fz;
                rh(p, ke) = pres_sfc / (Rdry * temp) * fz;
                const common::Vec2 mom =
                    cnv.LonLat2CSVec(pos(p, ke, 0), pos(p, ke, 1), gam(p, ke), {rh(p, ke) * u, 0.0});
                mx(p, ke) = mom.v1;
                my(p, ke) = mom.v2;
            }
        }
    }
    for (auto* f : {&PRES_hyd, &DENS_hyd, &MOMX, &MOMY}) f->UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
