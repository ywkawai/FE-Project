/*
 * @par Description
 * The initial data of the regional atmospheric model (a thin C++ version of
 * scale-dg_init of model/atm_nonhydro3d, mod_dg_prep), for the test case
 * inertia_gravity_wave (test/case/inertia_gravity_wave/mod_user.F90).
 *
 * Usage: mpiexec -n NprcX*NprcY ./dg_init init.conf
 *
 * The configuration file is the same as that of scale-dg_init. The groups read:
 *   PARAM_IO, PARAM_PROF, PARAM_CONST, PARAM_CALENDAR, PARAM_TIME  (Fortran, SCALE / FElib)
 *   PARAM_RESTART       (file::FileRestartMeshField)
 *   PARAM_ATMOS         (ACTIVATE_FLAG and ATMOS_DYN_DO must be true; the rest is not used)
 *   PARAM_ATMOS_MESH    (AtmosMesh)
 *   PARAM_MKINIT        (initname must be 'inertia_gravity_wave')
 *   PARAM_EXP           (the parameters of the experiment)
 * The other groups (e.g. PARAM_ATMOS_DYN) are not read.
 *
 * The initial state (Fortran exp_SetInitCond_inertia_gravity_wave):
 *   the hydrostatic state of a constant Brunt-Vaisala frequency N
 *     (PRES_hyd, DENS_hyd at the nodes),
 *   the potential temperature
 *     PT = THETA0 exp(N^2 z / g) + DTHETA sin(pi z / H) / (1 + ((x - x_c)/r_x)^2 + ((y - y_c)/r_y)^2)
 *   projected (Galerkin) from the nodes of an element of order IntrpPolyOrder_h,
 *   IntrpPolyOrder_v (mkinitutil_GalerkinProjection),
 *   DDENS = PRES_hyd / (Rdry PT (PRES_hyd / PRE00)^(Rdry/CPdry)) - DENS_hyd,
 *   and the momentum and DRHOT zero.
 * It is written to the restart file OUT_BASENAME_<time label> (component ATMOS).
 *
 * @author Yuta Kawai, Team SCALE
 */

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "atmos_model.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"  // the vector variants of exp, sin and pow, as gfortran

namespace {

using namespace FElib;
using namespace FElib::common;
using namespace FElibSample::atm;
using std::size_t;

#ifndef SCALE_DG_VERSION
#define SCALE_DG_VERSION ""
#endif
//! H_SOURCE of the output files, as in Fortran (MODELNAME)
constexpr const char* kAppName = "SCALE-DG ver. " SCALE_DG_VERSION;

size_t Sz(int n) { return static_cast<size_t>(n); }

//! PARAM_ATMOS: only the flags used here are checked.
void ReadAtmosParams(const std::string& conf)
{
    bool ACTIVATE_FLAG = true, ATMOS_DYN_DO = true;
    double TIME_DT = Const().UNDEF8, TIME_DT_RESTART = Const().UNDEF8;
    std::string TIME_DT_UNIT = "SEC", TIME_DT_RESTART_UNIT = "SEC", ATMOS_MESH_TYPE = "REGIONAL";
    bool ATMOS_PHY_SF_DO = false, ATMOS_PHY_TB_DO = false, ATMOS_PHY_MP_DO = false, ATMOS_PHY_MAC_DO = false,
         ATMOS_PHY_RD_DO = false, ATMOS_PHY_CP_DO = false, ATMOS_PHY_BL_DO = false, ATMOS_USE_QV = false;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_ATMOS",
                 {NML(ACTIVATE_FLAG), NML(TIME_DT), NML(TIME_DT_UNIT), NML(TIME_DT_RESTART), NML(TIME_DT_RESTART_UNIT),
                  NML(ATMOS_MESH_TYPE), NML(ATMOS_DYN_DO), NML(ATMOS_PHY_SF_DO), NML(ATMOS_PHY_TB_DO),
                  NML(ATMOS_PHY_MP_DO), NML(ATMOS_PHY_MAC_DO), NML(ATMOS_PHY_RD_DO), NML(ATMOS_PHY_CP_DO),
                  NML(ATMOS_PHY_BL_DO), NML(ATMOS_USE_QV)},
                 "AtmosComponent_setup");
#undef NML
    if (!ACTIVATE_FLAG || !ATMOS_DYN_DO || ATMOS_MESH_TYPE != "REGIONAL" || ATMOS_PHY_SF_DO || ATMOS_PHY_TB_DO ||
        ATMOS_PHY_MP_DO || ATMOS_PHY_MAC_DO || ATMOS_PHY_RD_DO || ATMOS_PHY_CP_DO || ATMOS_PHY_BL_DO || ATMOS_USE_QV) {
        throw std::invalid_argument("PARAM_ATMOS: only the dynamics of the dry atmosphere on the regional mesh");
    }
}

//! PARAM_EXP of inertia_gravity_wave (the defaults are those of Fortran).
struct ExpParams {
    double THETA0 = 300.0, DTHETA = 0.01;
    double x_c = 0.0, y_c = 0.0, r_x = 5.0e3, r_y = 5.0e3;
    double BruntVaisalaFreq = 1.0e-2;
    int IntrpPolyOrder_h = 0, IntrpPolyOrder_v = 0;  //!< PolyOrder_h, PolyOrder_v of the mesh by default
};

ExpParams ReadExpParams(const std::string& conf, const MeshParams& mprm)
{
    ExpParams p;
    p.IntrpPolyOrder_h = mprm.PolyOrder_h;
    p.IntrpPolyOrder_v = mprm.PolyOrder_v;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP",
                 {NML(BruntVaisalaFreq), NML(IntrpPolyOrder_h), NML(IntrpPolyOrder_v), NML(THETA0), NML(DTHETA),
                  NML(x_c), NML(y_c), NML(r_x), NML(r_y)},
                 "exp_SetInitCond_inertia_gravity_wave");
#undef NML
    return p;
}

//! The initial state of inertia_gravity_wave.
void SetInitCond(const AtmosMesh& am, AtmosVars& vars, const ExpParams& e)
{
    const auto& c = Const();
    auto& DENS_hyd = vars.AuxVar(AtmosVars::DENS_hyd);
    auto& PRES_hyd = vars.AuxVar(AtmosVars::PRES_hyd);
    FElib::fluid_dyn_solver::hydrostatic::CalcBasicStateConstBVFreq(DENS_hyd, PRES_hyd, e.BruntVaisalaFreq, e.THETA0,
                                                                     c.PRE00);
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    // The Galerkin projection (mkinitutil_GalerkinProjection)
    const auto& elem = am.Elem();
    const element::HexahedralElement elem_intrp(e.IntrpPolyOrder_h, e.IntrpPolyOrder_v, false);
    const size_t np = Sz(elem.Np()), npi = Sz(elem_intrp.Np());
    std::vector<double> L2ProjMat_buf(np * npi);
    utility::HostView<double, 2> L2ProjMat(L2ProjMat_buf.data(), np, npi);
    elem.GenL2ProjMat(elem_intrp, L2ProjMat);
    const auto x1 = elem_intrp.x1(), x2 = elem_intrp.x2(), x3 = elem_intrp.x3();

    const double N2_g = e.BruntVaisalaFreq * e.BruntVaisalaFreq / c.GRAV;
    const double zmin = am.Params().dom_zmin, zmax = am.Params().dom_zmax;
    const double rovcp = c.Rdry / c.CPdry;
    const auto& mesh = am.Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lc = mesh.LocalMesh(n);
        const size_t ne = Sz(lc.Ne());
        const auto pos_ev = lc.pos_ev();
        const auto EToV = lc.EToV();
        std::vector<double> q_intrp(npi * ne);
        for (size_t ke = 0; ke < ne; ++ke) {
            // the vertices 1, 2, 4 and 5 of Fortran (EToV(ke,:))
            const double vx1 = pos_ev(Sz(EToV(ke, 0)), 0), vx2 = pos_ev(Sz(EToV(ke, 1)), 0);
            const double vy1 = pos_ev(Sz(EToV(ke, 0)), 1), vy4 = pos_ev(Sz(EToV(ke, 3)), 1);
            const double vz1 = pos_ev(Sz(EToV(ke, 0)), 2), vz5 = pos_ev(Sz(EToV(ke, 4)), 2);
            FELIB_OMP_SIMD(omp simd)
            for (size_t j = 0; j < npi; ++j) {
                const double x = vx1 + 0.5 * (x1(j) + 1.0) * (vx2 - vx1);
                const double y = vy1 + 0.5 * (x2(j) + 1.0) * (vy4 - vy1);
                const double z = vz1 + 0.5 * (x3(j) + 1.0) * (vz5 - vz1);
                const double xr = (x - e.x_c) / e.r_x, yr = (y - e.y_c) / e.r_y;
                q_intrp[j + ke * npi] = e.THETA0 * std::exp(N2_g * z) +
                                        e.DTHETA * std::sin(c.PI * z / (zmax - zmin)) / (1.0 + xr * xr + yr * yr);
            }
        }
        const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val();
        auto dd = vars.PrgVar(AtmosVars::DDENS).Local(n).val();
        std::vector<double> pt(np);
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t i = 0; i < np; ++i) {
                double s = 0.0;
                for (size_t j = 0; j < npi; ++j) s = s + L2ProjMat(i, j) * q_intrp[j + ke * npi];
                pt[i] = s;
            }
            FELIB_OMP_SIMD(omp simd)
            for (size_t i = 0; i < np; ++i) {
                const double dens = ph(i, ke) / (c.Rdry * pt[i] * std::pow(ph(i, ke) / c.PRE00, rovcp));
                dd(i, ke) = dens - rh(i, ke);
            }
        }
    }
    vars.PrgVar(AtmosVars::DDENS).UpdateDevice();
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string conf = (argc > 1) ? argv[1] : "";
    const ProcContext proc = ScaleSetup(kAppName, conf);
    ConstSyncFromFortran();

    const int ret = RunScaleMain("dg_init", [&] {
        ProfScope prof_total("total", 0);
        CalendarSetup();
        TimeManagerInit(false);
        file::FileRestartMeshField restart(conf, proc.myrank);

        ReadAtmosParams(conf);
        const MeshParams mprm = ReadMeshParams(conf);
        if (mprm.NprcX * mprm.NprcY != proc.nprocs) {
            throw std::invalid_argument("PARAM_ATMOS_MESH: NprcX * NprcY must be the number of processes");
        }
        AtmosMesh am(proc, mprm);
        AtmosVars vars(am);
        file::FileRestartMeshFieldComponent rst(restart, "ATMOS", AtmosVars::kRestartVarNum, am.Mesh());

        std::string initname = "NONE";
        ReadNamelist(conf, "PARAM_MKINIT", {{"initname", initname}}, "MKINIT_setup");
        if (initname != "inertia_gravity_wave") {
            throw std::invalid_argument("PARAM_MKINIT: initname must be inertia_gravity_wave");
        }
        {
            ProfScope prof("MkInit", 1);
            vars.SetDryAir();
            SetInitCond(am, vars, ReadExpParams(conf, mprm));
        }
        if (restart.FlagOutput()) {
            ProfScope prof("restart_write", 1);
            vars.WriteRestart(rst, proc.comm);
        }
        TimeManagerFinal();
        return 0;
    });
    ProfReport();
    ScaleFinalize();
    return ret;
}
