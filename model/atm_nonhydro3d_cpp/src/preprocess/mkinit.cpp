/*
 * @par Description
 * See mkinit.hpp.
 *
 * This file is compiled with $(CXXFLAGS_NOMATHERRNO), for utility/simd_math.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "preprocess/mkinit.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"  // the vector variants of exp, sin and pow, as gfortran

namespace ScaleDG {

using namespace FElib;
using common::Const;
using common::ReadNamelist;
using std::size_t;

namespace {

size_t Sz(int n) { return static_cast<size_t>(n); }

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
void SetInitCond(const AtmosMeshRM& am, AtmosVars& vars, const ExpParams& e)
{
    const auto& c = Const();
    auto& DENS_hyd = vars.AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];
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
        auto dd = vars.PrgVars()[AtmosVars::DDENS].Local(n).val();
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
    vars.PrgVars()[AtmosVars::DDENS].UpdateDevice();
}

}  // namespace

void MkInit(const std::string& conf, AtmosComponent& atmos)
{
    std::string initname = "NONE";
    ReadNamelist(conf, "PARAM_MKINIT", {{"initname", initname}}, "MKINIT_setup");
    if (initname != "inertia_gravity_wave") {
        throw std::invalid_argument("PARAM_MKINIT: initname must be inertia_gravity_wave");
    }
    atmos.Vars().SetDryAir();
    SetInitCond(atmos.Mesh(), atmos.Vars(), ReadExpParams(conf, atmos.Mesh().Params()));
}

}  // namespace ScaleDG
