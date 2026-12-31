/*
 * @par Description
 * The user part of the test case RB_convection (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/RB_convection): the Rayleigh-Benard convection of the air between two walls.
 *
 * The initial state:
 *   DENS_hyd, PRES_hyd: hydrostatic with a constant Brunt-Vaisala frequency N (BruntVaisalaFreq; 0: a constant
 *   potential temperature THETA0), and no motion,
 *   PERTURB_TYPE = BUBBLE: PT = THETA0 exp(N^2 z / g) + DTHETA / (1 + r^2) by the Galerkin projection, where
 *     r^2 = ((x-x_c)/r_x)^2 + ((y-y_c)/r_y)^2 + ((z-z_c)/r_z)^2, and the pressure of PRES_hyd,
 *   PERTURB_TYPE = RANDOM: PT = the hydrostatic one + DTHETA r, r: uniform random numbers in [-1, 1), and
 *     DDENS: the discrete hydrostatic balance with PT (hydrostatic::BuildRhoXYZ), where the pressure at the surface is
 *     that of DENS_hyd PT.
 *
 * The time integration, with USER_do = .true.:
 *  - PRES_hyd_REF = PRES_hyd, so that the horizontal gradient of the hydrostatic pressure is exactly zero.
 *  - With FixedFlux at the bottom or the top (BoundaryHeating), the heat fluxes there, and a diffusion of PT near them.
 *
 * Differences from the Fortran version:
 *  - The random numbers (common::Random).
 *  - USER_do = .false. also turns off PRES_hyd_REF and the heat fluxes. Fortran does not check it.
 *  - BTM_BC_TYPE_MOM and TOP_BC_TYPE_MOM: CONST_BULKCOEF, which Fortran accepts and ignores, is an error, as is an
 *    unknown PERTURB_TYPE.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using data::MeshField2D;
using data::MeshField3D;
using std::size_t;

namespace {

//! PARAM_EXP (the defaults are those of Fortran).
struct ExpParams {
    double BruntVaisalaFreq = 0.0;  //!< [s-1]
    double THETA0 = 300.0, DTHETA = 0.01;
    std::string PERTURB_TYPE = "BUBBLE";
    double x_c = 0.0, y_c = 0.0, z_c = 5.0e3;
    double r_x = 5.0e3, r_y = 5.0e3, r_z = 1.0e2;
    int IntrpPolyOrder_h = 8, IntrpPolyOrder_v = 8;
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
#define NML(v) {#v, p.v}
    common::ReadNamelist(conf, "PARAM_EXP",
                         {NML(BruntVaisalaFreq), NML(THETA0), NML(DTHETA), NML(PERTURB_TYPE), NML(x_c), NML(y_c),
                          NML(z_c), NML(r_x), NML(r_y), NML(r_z), NML(IntrpPolyOrder_h), NML(IntrpPolyOrder_v)},
                         "RB_convection_setup");
#undef NML
    if (p.PERTURB_TYPE != "BUBBLE" && p.PERTURB_TYPE != "RANDOM") {
        throw std::invalid_argument("PARAM_EXP: PERTURB_TYPE must be BUBBLE or RANDOM: " + p.PERTURB_TYPE);
    }
    return p;
}

//! PARAM_USER.
struct UserParams {
    bool USER_do = false;
    std::optional<double> flux_btm, flux_top;  //!< the upward heat fluxes [W/m2]; empty without FixedFlux
    double StabCoef_bnd = 0.0;                 //!< the diffusion coefficient at the boundaries [m2/s]
};

UserParams ReadUserParams(const std::string& conf)
{
    UserParams p;
    std::string BTM_BC_TYPE_MOM = "NoSpec", TOP_BC_TYPE_MOM = "NoSpec";
    std::string BTM_BC_TYPE_HEAT = "NoSpec", TOP_BC_TYPE_HEAT = "NoSpec";
    double BTM_FIXED_HEAT_FLUX = 15.88, TOP_FIXED_HEAT_FLUX = 15.88, MOM_CONST_BULKCOEF = 0.0;
#define NML(v) {#v, v}
    common::ReadNamelist(conf, "PARAM_USER",
                         {{"USER_do", p.USER_do}, NML(BTM_BC_TYPE_MOM), NML(TOP_BC_TYPE_MOM), NML(BTM_BC_TYPE_HEAT),
                          NML(TOP_BC_TYPE_HEAT), NML(BTM_FIXED_HEAT_FLUX), NML(TOP_FIXED_HEAT_FLUX),
                          NML(MOM_CONST_BULKCOEF), {"StabCoef_bnd", p.StabCoef_bnd}},
                         "USER_setup");
#undef NML
    if (BTM_BC_TYPE_MOM != "NoSpec" || TOP_BC_TYPE_MOM != "NoSpec") {
        throw std::invalid_argument("PARAM_USER: BTM_BC_TYPE_MOM and TOP_BC_TYPE_MOM must be NoSpec");
    }
    const auto flux = [](const std::string& type, double value) -> std::optional<double> {
        if (type == "FixedFlux") return value;
        if (type == "NoSpec") return std::nullopt;
        throw std::invalid_argument("PARAM_USER: BTM_BC_TYPE_HEAT and TOP_BC_TYPE_HEAT must be FixedFlux or NoSpec: " +
                                    type);
    };
    p.flux_btm = flux(BTM_BC_TYPE_HEAT, BTM_FIXED_HEAT_FLUX);
    p.flux_top = flux(TOP_BC_TYPE_HEAT, TOP_FIXED_HEAT_FLUX);
    return p;
}

//! The heating of the lowest and the highest elements of the columns (Fortran cal_tend_from_sfcflx):
//!   d(rho PT)/dt = d/dz (rho K dPT/dz - SH / CPtot),  K = StabCoef_bnd exp(-(d / lz)^2),
//! where SH is the heat flux, only at the bottom and the top of the domain, d is the distance from there, and lz is 1.5
//! times the mean interval of the nodes. The diffusive flux is zero at the faces of the elements: at the boundary
//! because the heat flux is given, and at the other face because K is small.
class BoundaryHeating {
public:
    //! @param flux_btm, flux_top the upward heat fluxes [W/m2].
    //! @param mesh mesh; must outlive this object.
    BoundaryHeating(const mesh::MeshBase3D& mesh, double flux_btm, double flux_top, double coef);

    //! Adds the tendency to RHOT_tp of vars. PT is that of its auxiliary variables.
    void AddTendency(AtmosVars& vars);

private:
    enum Side { kBottom, kTop };  // also the index of the horizontal faces of an element
    void AddTendency(Side side, int n, AtmosVars& vars);

    using Array = utility::DualArray<double>;
    const mesh::MeshBase3D* mesh_;
    double heat_flux_[2], coef_;
    Array dmat_, smat_;        // (Nnode_v, Nnode_v) vertical derivative of the strong and weak forms
    Array lift_;               // (Nnode_v, 2) lifting of the bottom and top faces
    std::vector<Array> flux_;  // (Np, Ne2D) of each local mesh: rho K dPT/dz
};

BoundaryHeating::BoundaryHeating(const mesh::MeshBase3D& mesh, double flux_btm, double flux_top, double coef)
    : mesh_(&mesh), heat_flux_{flux_btm, flux_top}, coef_(coef)
{
    const auto& elem = mesh.RefElem3D();
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v());
    const size_t fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    dmat_ = Array(nv * nv);
    smat_ = Array(nv * nv);
    lift_ = Array(nv * 2);
    for (size_t v = 0; v < nv; ++v) {
        for (size_t k = 0; k < nv; ++k) {
            dmat_.HostData()[v + nv * k] = elem.Dx3()(nh * v, nh * k);
            smat_.HostData()[v + nv * k] = elem.Sx3()(nh * v, nh * k);
        }
        for (size_t f = 0; f < 2; ++f) lift_.HostData()[v + nv * f] = elem.Lift()(nh * v, fp_btm + nh * f);
    }
    for (auto* a : {&dmat_, &smat_, &lift_}) a->UpdateDevice();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        flux_.emplace_back(nh * nv * static_cast<size_t>(mesh.LocalMesh(n).Ne2D()));
    }
}

void BoundaryHeating::AddTendency(AtmosVars& vars)
{
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        AddTendency(kBottom, n, vars);
        AddTendency(kTop, n, vars);
    }
    utility::Fence();
}

void BoundaryHeating::AddTendency(Side side, int n, AtmosVars& vars)
{
    const auto& elem = mesh_->RefElem3D();
    const size_t nh = static_cast<size_t>(elem.Nfp_v()), nv = static_cast<size_t>(elem.Nnode_v()), np = nh * nv;
    const size_t fp_btm = static_cast<size_t>(elem.Nfp_h()) * static_cast<size_t>(elem.Nfaces_h());
    const auto& lcmesh = mesh_->LocalMesh(n);
    const auto m = lcmesh.DeviceData();
    const auto escale = m.Escale;
    const auto fscale = m.Fscale;
    const auto zlev = m.zlev;
    const size_t ne = m.Ne, ne2d = m.Ne2D;
    const auto val = [n](const auto& f) { return f.Local(n).DeviceData().val; };
    const auto pt = val(vars.AuxVars()[AtmosVars::PT]), densh = val(vars.AuxVars()[AtmosVars::DENS_hyd]);
    const auto ddens = val(vars.PrgVars()[AtmosVars::DDENS]), cptot = val(vars.AuxVars()[AtmosVars::CPtot]);
    const auto rhot_tp = val(vars.PhyTends()[AtmosVars::RHOT_tp]);
    const double *const dmat = dmat_.DeviceData(), *const smat = smat_.DeviceData(), *const lift = lift_.DeviceData();
    double* const flux = flux_[static_cast<size_t>(n)].DeviceData();

    const bool bottom = side == kBottom, has_next = ne > ne2d;
    const size_t ke0 = bottom ? 0 : ne - ne2d;                                 // the first element of the layer
    const size_t face_bnd = bottom ? 0 : 1, face_in = 1 - face_bnd;            // the faces of the elements
    const double lz = 1.5 * (lcmesh.zmax() - lcmesh.zmin()) / static_cast<double>(ne / ne2d * nv);
    const double coef = coef_, zmax = lcmesh.zmax(), heat_flux = heat_flux_[side];

    utility::ParallelFor(np, ne2d, [=](size_t p, size_t ke2d) {
        const size_t h = p % nh, v = p / nh, ke = ke0 + ke2d;
        double dptdz = 0.0;
        for (size_t k = 0; k < nv; ++k) dptdz += dmat[v + nv * k] * pt(h + nh * k, ke);
        dptdz *= escale(p, ke, 2, 2);
        if (has_next) {  // the mean of the two values at the face to the next element
            const size_t lowest = h, highest = h + nh * (nv - 1);
            const double jump =
                bottom ? pt(lowest, ke + ne2d) - pt(highest, ke) : pt(lowest, ke) - pt(highest, ke - ne2d);
            dptdz += lift[v + nv * face_in] * fscale(fp_btm + h + nh * face_in, ke) * (0.5 * jump);
        }
        const double d = (bottom ? zlev(p, ke) : zmax - zlev(p, ke)) / lz;
        flux[p + np * ke2d] = (densh(p, ke) + ddens(p, ke)) * (coef * std::exp(-(d * d))) * dptdz;
    });
    utility::ParallelFor(np, ne2d, [=](size_t p, size_t ke2d) {
        const size_t h = p % nh, v = p / nh, ke = ke0 + ke2d;
        double div = 0.0;
        for (size_t k = 0; k < nv; ++k) div += smat[v + nv * k] * flux[h + nh * k + np * ke2d];
        const double normal = bottom ? -1.0 : 1.0;
        rhot_tp(p, ke) += -(escale(p, ke, 2, 2) * div) -
                          lift[v + nv * face_bnd] * fscale(fp_btm + h + nh * face_bnd, ke) * (normal * heat_flux) /
                              cptot(p, ke);
    });
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : User(ReadUserParams(conf)) {}

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;
    void SetupVars(AtmosComponent& atmos) override;
    void CalcTendency(AtmosComponent& atmos) override;

private:
    explicit User(const UserParams& p) : UserBase(p.USER_do), params_(p) {}

    UserParams params_;
    std::optional<BoundaryHeating> heating_;  // empty without FixedFlux
    bool pres_hyd_ref_set_ = false;
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    namespace hydrostatic = fluid_dyn_solver::hydrostatic;
    const auto& c = common::Const();
    const double PRE00 = c.PRE00, Rdry = c.Rdry, CPdry = c.CPdry, CVdry = c.CVdry;
    const ExpParams e = ReadExpParams(conf);
    const auto& mesh = atmos.Mesh().Mesh();
    const auto& elem = atmos.Mesh().Elem();
    const size_t np = static_cast<size_t>(elem.Np());
    auto& DDENS = atmos.Vars().PrgVars()[AtmosVars::DDENS];
    auto& DRHOT = atmos.Vars().PrgVars()[AtmosVars::THERM];
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    if (std::abs(e.BruntVaisalaFreq) < 1.0e-16) {
        hydrostatic::CalcBasicStateConstPT(DENS_hyd, PRES_hyd, e.THETA0, PRE00);
    } else {
        hydrostatic::CalcBasicStateConstBVFreq(DENS_hyd, PRES_hyd, e.BruntVaisalaFreq, e.THETA0, PRE00);
    }
    DENS_hyd.UpdateHost();
    PRES_hyd.UpdateHost();

    if (e.PERTURB_TYPE == "BUBBLE") {
        const double n2_g = e.BruntVaisalaFreq * e.BruntVaisalaFreq / c.GRAV;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const std::vector<double> pt = mkinit_util::GalerkinProjection(
                elem, mesh.LocalMesh(n), e.IntrpPolyOrder_h, e.IntrpPolyOrder_v, [=](double x, double y, double z) {
                    const double xr = (x - e.x_c) / e.r_x, yr = (y - e.y_c) / e.r_y, zr = (z - e.z_c) / e.r_z;
                    return e.THETA0 * std::exp(n2_g * z) + e.DTHETA / (1.0 + xr * xr + yr * yr + zr * zr);
                });
            const auto ph = PRES_hyd.Local(n).val(), rh = DENS_hyd.Local(n).val(), dd = DDENS.Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t p = 0; p < np; ++p) {
                    dd(p, ke) =
                        ph(p, ke) / (Rdry * pt[p + ke * np] * std::pow(ph(p, ke) / PRE00, Rdry / CPdry)) - rh(p, ke);
                }
            }
        }
        DDENS.UpdateDevice();
        return;
    }

    MeshField3D PT("PT", "K", mesh);
    MeshField2D SFC_PRES("SFC_PRES", "Pa", mesh.Mesh2D());
    const auto hslice = elem.Hslice();
    const auto pt_hyd = [&](int n, size_t p, size_t ke) {
        const double exner = std::pow(PRES_hyd.Local(n).val()(p, ke) / PRE00, Rdry / CPdry);
        return PRE00 / (DENS_hyd.Local(n).val()(p, ke) * Rdry) * std::pow(exner, CVdry / Rdry);
    };
    common::Random random = mkinit_util::MakeRandom(conf, mesh.PrcMyrank());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto pt = PT.Local(n).val(), sfc_pres = SFC_PRES.Local(n).val(), rh = DENS_hyd.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
            for (size_t p = 0; p < np; ++p) pt(p, ke) = pt_hyd(n, p, ke) + (random.Uniform() * 2.0 - 1.0) * e.DTHETA;
        }
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne2D()); ++ke) {
            for (size_t h = 0; h < hslice.extent(0); ++h) {
                const size_t p = static_cast<size_t>(hslice(h, 0));
                sfc_pres(h, ke) = PRE00 * std::pow(Rdry * (rh(p, ke) * pt(p, ke)) / PRE00, CPdry / CVdry);
            }
        }
    }
    hydrostatic::BuildRhoXYZ(DDENS, DENS_hyd, PRES_hyd, PT, &SFC_PRES);
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto pt = PT.Local(n).val(), rh = DENS_hyd.Local(n).val(), dd = DDENS.Local(n).val();
        const auto drt = DRHOT.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
            for (size_t p = 0; p < np; ++p) {
                drt(p, ke) = (rh(p, ke) + dd(p, ke)) * pt(p, ke) - rh(p, ke) * pt_hyd(n, p, ke);
            }
        }
    }
    DDENS.UpdateDevice();
    DRHOT.UpdateDevice();
}

void User::SetupVars(AtmosComponent& atmos)
{
    if (!UserDo() || (!params_.flux_btm && !params_.flux_top)) return;
    heating_.emplace(atmos.MeshRM().Mesh(), params_.flux_btm.value_or(0.0), params_.flux_top.value_or(0.0),
                     params_.StabCoef_bnd);
}

void User::CalcTendency(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    auto& vars = atmos.Vars();
    if (!pres_hyd_ref_set_) {
        const auto& PRES_hyd = vars.AuxVars()[AtmosVars::PRES_hyd];
        auto& ref = vars.AuxVars()[AtmosVars::PRES_hyd_REF];
        for (int n = 0; n < ref.LocalMeshNum(); ++n) {
            const auto to = ref.Local(n).DeviceData().val;
            const auto from = PRES_hyd.Local(n).DeviceData().val;
            utility::ParallelFor(to.extent(0), static_cast<size_t>(ref.Local(n).Mesh().Ne()),
                                 [=](size_t p, size_t ke) { to(p, ke) = from(p, ke); });
        }
        utility::Fence();
        atmos.UpdateHydrostaticState();
        pres_hyd_ref_set_ = true;
    }
    if (!heating_) return;
    common::ProfScope prof("USER_calc_tendency", 1);
    vars.CalcDiagVar("PT", vars.AuxVars()[AtmosVars::PT]);
    heating_->AddTendency(vars);
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
