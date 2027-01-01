/*
 * @par Description
 * The user part of the test case rising_thermal_bubble/moist_mp_kessler (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/rising_thermal_bubble/moist_mp_kessler): a warm bubble in the moist air, with the
 * cloud microphysics. The case moist_mp_tomita08 uses this file, too.
 *
 * The initial state:
 *   the environment has the potential temperature PT_env(z) of three layers (SFC_THETA below ENV_L1_ZTOP, and the
 *     lapse rates ENV_L2_TLAPS and ENV_L3_TLAPS below and above ENV_L2_ZTOP), and the vapor of the relative
 *     humidity ENV_RH below ENV_L2_ZTOP,
 *   DENS_hyd, PRES_hyd: the discrete hydrostatic balance of the dry air with PT_env,
 *   DDENS: that of the moist air with PT_env (hydrostatic::BuildRhoXYZ),
 *   PT = PT_env + a cosine bell of the amplitude DTHETA,
 *   and the momentum zero.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <stdexcept>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField2D;
using data::MeshField3D;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double ENV_RH = 80.0;                                 //!< [%]
    double ENV_L1_ZTOP = 1.0e3, ENV_L2_ZTOP = 14.0e3;     //!< [m]
    double ENV_L2_TLAPS = 4.0e-3, ENV_L3_TLAPS = 3.0e-2;  //!< [K/m]
    double SFC_THETA = 300.0, DTHETA = 0.5;
    double x_c = 500.0, y_c = 500.0, z_c = 350.0;
    double r_x = 250.0, r_y = 250.0, r_z = 250.0;
    int IntrpPolyOrder_h = 0, IntrpPolyOrder_v = 0;  //!< PolyOrder_h, PolyOrder_v of the mesh by default

    double Theta(double z) const
    {
        if (z <= ENV_L1_ZTOP) return SFC_THETA;
        if (z < ENV_L2_ZTOP) return SFC_THETA + (z - ENV_L1_ZTOP) * ENV_L2_TLAPS;
        return SFC_THETA + (ENV_L2_ZTOP - ENV_L1_ZTOP) * ENV_L2_TLAPS + (z - ENV_L2_ZTOP) * ENV_L3_TLAPS;
    }
};

ExpParams ReadExpParams(const std::string& conf, const MeshParamsRM& mprm)
{
    ExpParams p;
    p.IntrpPolyOrder_h = mprm.PolyOrder_h;
    p.IntrpPolyOrder_v = mprm.PolyOrder_v;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(ENV_RH), NML(ENV_L1_ZTOP), NML(ENV_L2_ZTOP), NML(ENV_L2_TLAPS), NML(ENV_L3_TLAPS),
                          NML(SFC_THETA), NML(x_c), NML(y_c), NML(z_c), NML(r_x), NML(r_y), NML(r_z), NML(DTHETA),
                          NML(IntrpPolyOrder_h), NML(IntrpPolyOrder_v)},
                         "RISING_THERMAL_BUBBLE_setup");
#undef NML
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}
    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    const auto& c = common::Const();
    const double Rdry = c.Rdry, CPdry = c.CPdry, CVdry = c.CVdry, PRE00 = c.PRE00;
    const ExpParams e = ReadExpParams(conf, atmos.MeshRM().Params());
    const auto& mesh = atmos.Mesh().Mesh();
    const auto& elem = atmos.Mesh().Elem();
    auto& vars = atmos.Vars();
    auto& DDENS = vars.PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = vars.PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = vars.AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];
    if (vars.IndexQV() < 0) throw std::invalid_argument("rising_thermal_bubble: ATMOS_PHY_MP_DO must be .true.");
    auto& QV = vars.Tracers()[vars.IndexQV()];
    const auto vapor = common::TracerGet(vars.IndexQV()).attr;
    MeshField3D PT_env("PT_env", "K", mesh), Rtot("Rtot", "J/kg/K", mesh), CPtot_ov_CVtot("CPtot_ov_CVtot", "1", mesh);
    MeshField2D SFC_PRES("SFC_PRES", "Pa", mesh.Mesh2D());

    //! f(n, p, ke) at the nodes of the interior elements
    const auto for_each_node = [&](auto&& f) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) f(n, p, ke);
            }
        }
    };

    // the dry hydrostatic state, from that of the constant potential temperature
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstPT(DENS_hyd, PRES_hyd, e.SFC_THETA, c.Pstd);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();
    for_each_node([&](int n, size_t p, size_t ke) {
        PT_env.Local(n).val()(p, ke) = e.Theta(mesh.LocalMesh(n).zlev()(p, ke));
    });
    const auto hslice = elem.Hslice();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D()); ++ke) {
            for (size_t h = 0; h < hslice.extent(0); ++h) {
                const size_t p = static_cast<size_t>(hslice(h, 0));
                const double rhot = DENS_hyd.Local(n).val()(p, ke) * PT_env.Local(n).val()(p, ke);
                SFC_PRES.Local(n).val()(h, ke) = PRE00 * std::pow(Rdry * rhot / PRE00, CPdry / CVdry);
            }
        }
    }
    fluid_dyn_solver::hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT_env, &SFC_PRES);
    for_each_node([&](int n, size_t p, size_t ke) {
        const double dens = DENS_hyd.Local(n).val()(p, ke) + DDENS.Local(n).val()(p, ke);
        PRES_hyd.Local(n).val()(p, ke) =
            PRE00 * std::pow(Rdry / PRE00 * dens * PT_env.Local(n).val()(p, ke), CPdry / CVdry);
        DENS_hyd.Local(n).val()(p, ke) = dens;
    });

    // the vapor: a function of the height, from the first column of the local mesh
    const auto sat = vars.Saturation();
    const size_t nh = static_cast<size_t>(elem.Nfp_v());
    for_each_node([&](int n, size_t p, size_t ke) {
        const auto& lcmesh = mesh.LocalMesh(n);
        const size_t p0 = p - p % nh, ke0 = ke - ke % static_cast<size_t>(lcmesh.Ne2D());
        const double pres = PRES_hyd.Local(n).val()(p0, ke0);
        const double temp = pres / (Rdry * DENS_hyd.Local(n).val()(p0, ke0));
        const double qv = lcmesh.zlev()(p, ke) > e.ENV_L2_ZTOP
                              ? 0.0
                              : e.ENV_RH * 1.0e-2 * sat.Pres2QsatAll(temp, pres, 1.0);
        QV.Local(n).val()(p, ke) = qv;
        Rtot.Local(n).val()(p, ke) = Rdry * (1.0 - qv) + c.Rvap * qv;
        CPtot_ov_CVtot.Local(n).val()(p, ke) =
            (CPdry * (1.0 - qv) + vapor.CP * qv) / (CVdry * (1.0 - qv) + vapor.CV * qv);
    });

    // the moist hydrostatic state and the bubble
    fluid_dyn_solver::hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT_env, Rtot, CPtot_ov_CVtot);
    std::vector<std::vector<double>> bell;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        bell.push_back(mkinit_util::CosineBell(elem, mesh.LocalMesh(n), e.DTHETA, e.r_x, e.r_y, e.r_z, e.x_c, e.y_c,
                                               e.z_c, e.IntrpPolyOrder_h, e.IntrpPolyOrder_v));
    }
    for_each_node([&](int n, size_t p, size_t ke) {
        const double dens = DENS_hyd.Local(n).val()(p, ke) + DDENS.Local(n).val()(p, ke);
        const double pt =
            PT_env.Local(n).val()(p, ke) + bell[static_cast<size_t>(n)][p + ke * static_cast<size_t>(elem.Np())];
        DDENS.Local(n).val()(p, ke) = dens - DENS_hyd.Local(n).val()(p, ke);
        DRHOT.Local(n).val()(p, ke) =
            dens * pt - PRE00 / Rdry * std::pow(PRES_hyd.Local(n).val()(p, ke) / PRE00, CVdry / CPdry);
    });
    for (auto* f : {&DDENS, &DRHOT, &DENS_hyd, &PRES_hyd, &QV}) f->UpdateDevice();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
