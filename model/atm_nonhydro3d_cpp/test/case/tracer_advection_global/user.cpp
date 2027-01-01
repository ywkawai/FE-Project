/*
 * @par Description
 * The user part of the test case tracer_advection_global (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/tracer_advection_global): the advection of a passive tracer
 * PTracer on the sphere by a prescribed three-dimensional deformational flow
 * (ONLY_TRACERADV_FLAG), the test 1-1 of DCMIP2012 (Ullrich et al. 2012; Kent et al. 2014,
 * Q. J. R. Meteorol. Soc., 140, 1279-1293).
 *
 * The initial state: the isothermal atmosphere (300 K) with the surface pressure SFC_PRES, and
 * the tracer q1, two cosine bells at the height of 5 km on the equator. The flow has the period of
 * 12 days, at the end of which the tracer comes back to its initial position. The momentum is set
 * at each step (CalcTendency), and is that at the beginning of the step.
 *
 * As in Fortran, the time of the flow is counted from the start of the run. It is therefore not
 * continued when the model is restarted in the middle of the period.
 *
 * Differences from the Fortran version:
 *  - ENV_TEMP of PARAM_EXP must be 300 K. Fortran reads it but always uses 300 K (the flow
 *    also assumes this temperature).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <stdexcept>

#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "user/user_base.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using std::size_t;

namespace {

constexpr double kTemp0 = 300.0;  //!< isothermal atmospheric temperature [K]

//! PARAM_EXP: returns SFC_PRES, the surface pressure [Pa] (default: Pstd).
double ReadSfcPres(const std::string& conf)
{
    double SFC_PRES = common::Const().Pstd, ENV_TEMP = kTemp0;
    common::ReadNamelist(conf, "PARAM_EXP", {{"SFC_PRES", SFC_PRES}, {"ENV_TEMP", ENV_TEMP}},
                         "TRACER_ADVECTION_global_setup");
    if (ENV_TEMP != kTemp0) throw std::invalid_argument("PARAM_EXP: ENV_TEMP must be 300 K");
    return SFC_PRES;
}

//! The tracer q1 at (lon, lat) [rad] and z [m] (Fortran DCMIP2012_tracer).
class TracerQ1 {
public:
    TracerQ1() : PI_(common::Const().PI), RPlanet_(common::Const().RADIUS) {}
    double operator()(double lon, double lat, double z) const
    {
        const double Rt = 0.5 * RPlanet_;                           // horizontal half-width [m]
        constexpr double Zt = 1000.0, lat_c = 0.0, z_c = 5000.0;    // vertical half-width, and the centers
        const double d1 = Distance(lon, lat, z, 5.0 * PI_ / 6.0, lat_c, z_c, Rt, Zt);
        const double d2 = Distance(lon, lat, z, 7.0 * PI_ / 6.0, lat_c, z_c, Rt, Zt);
        return 1.0 + 0.5 * (std::cos(PI_ * d1) + std::cos(PI_ * d2));
    }

private:
    //! The square of the normalized distance from the center of a bell, up to 1.
    double Distance(double lon, double lat, double z, double lon_c, double lat_c, double z_c, double Rt,
                    double Zt) const
    {
        const double r = RPlanet_ * std::acos(std::sin(lat_c) * std::sin(lat) +
                                              std::cos(lat_c) * std::cos(lat) * std::cos(lon - lon_c));
        const double rh = r / Rt, rz = (z - z_c) / Zt, d = rh * rh + rz * rz;
        return d < 1.0 ? d : 1.0;
    }
    double PI_, RPlanet_;
};

//! The deformational flow at a time (Fortran DCMIP2012_deformation_flow). The factors that do not
//! depend on the position are computed in the constructor.
class DeformationFlow {
public:
    explicit DeformationFlow(double time)
    {
        const auto& c = common::Const();
        P00_ = c.PRE00;
        rscale_height_ = c.GRAV / (c.Rdry * kTemp0);
        OMG0_ = 23000.0 * c.PI / kTau;
        lon_shift_ = 2.0 * c.PI * time / kTau;
        cos_2t_ = std::cos(2.0 * c.PI * time / kTau);
        exp_ptop_ = std::exp((kPtop - P00_) / (kB * kPtop));
        ua_ = 10.0 * c.RADIUS / kTau * std::cos(c.PI * time / kTau);
        ub_ = 2.0 * c.PI * c.RADIUS / kTau;
        ud_ = OMG0_ * c.RADIUS / (kB * kPtop) * cos_2t_;
    }

    //! Eastward, northward and vertical velocity [m/s] at (lon, lat) [rad] and z [m].
    void Get(double lon, double lat, double z, double& u, double& v, double& w) const
    {
        const double lon2 = lon - lon_shift_;
        const double sin_lon = std::sin(lon2), cos_lon = std::cos(lon2), sin_lat = std::sin(lat),
                     cos_lat = std::cos(lat);
        const double pres = P00_ * std::exp(-rscale_height_ * z);
        const double exp_btm = std::exp((pres - P00_) / (kB * kPtop));
        const double exp_top = std::exp((kPtop - pres) / (kB * kPtop));
        const double omg = OMG0_ * sin_lon * cos_lat * cos_2t_ * (1.0 + exp_ptop_ - exp_btm - exp_top);
        u = ua_ * (sin_lon * sin_lon) * (2.0 * sin_lat * cos_lat) + ub_ * cos_lat +
            ud_ * cos_lon * (cos_lat * cos_lat) * (exp_top - exp_btm);
        v = ua_ * (2.0 * sin_lon * cos_lon) * cos_lat;
        w = -omg / (rscale_height_ * pres);
    }

private:
    static constexpr double kTau = 1036800.0;   //!< period of the motion [s]
    static constexpr double kB = 0.2;           //!< normalized pressure depth of the divergent layer
    static constexpr double kPtop = 254.944E2;  //!< [Pa]

    double P00_, rscale_height_;
    double OMG0_;  //!< maximum of the vertical pressure velocity [Pa/s]
    double lon_shift_, cos_2t_, exp_ptop_, ua_, ub_, ud_;
};

//! The momentum DENS_hyd (u, v, w) of the flow at the time, on the device.
void SetMomentum(AtmosComponent& atmos, double time)
{
    const DeformationFlow flow(time);
    auto& prg = atmos.Vars().PrgVars();
    const auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    const auto h2d = atmos.Mesh().Elem().DeviceData().IndexH2Dto3D;
    const auto& mesh = atmos.MeshGM().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto m = mesh.LocalMesh(n).DeviceData();
        const common::CubedSphereCoordCnv cnv(mesh.LocalMesh(n).PanelID());
        const auto rh = DENS_hyd.Local(n).DeviceData().val;
        const auto mx = prg[AtmosVars::MOMX].Local(n).DeviceData().val;
        const auto my = prg[AtmosVars::MOMY].Local(n).DeviceData().val;
        const auto mz = prg[AtmosVars::MOMZ].Local(n).DeviceData().val;
        utility::ParallelFor(mx.extent(0), m.Ne, [=](size_t p, size_t ke) {
            const size_t p2D = static_cast<size_t>(h2d(p)), ke2D = static_cast<size_t>(m.EMap3Dto2D(ke));
            double u = 0.0, v = 0.0, w = 0.0;
            flow.Get(m.lon2D(p2D, ke2D), m.lat2D(p2D, ke2D), m.zlev(p, ke), u, v, w);
            const common::Vec2 mom = cnv.LonLat2CSVec(m.pos_en(p, ke, 0), m.pos_en(p, ke, 1), m.gam(p, ke),
                                                      {rh(p, ke) * u, rh(p, ke) * v});
            mx(p, ke) = mom.v1;
            my(p, ke) = mom.v2;
            mz(p, ke) = rh(p, ke) * w;
        });
    }
    utility::Fence();
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}

    void RegisterTracers() override { common::TracerRegist("PTracer", "Passive tracer", "1"); }

    void MkInit(const std::string& conf, AtmosComponent& atmos) override;

    //! The flow for the next step (always, regardless of USER_do, as in Fortran).
    void CalcTendency(AtmosComponent& atmos) override
    {
        SetMomentum(atmos, atmos.TimeManager().DtSec() * static_cast<double>(common::TimeManagerState().nowstep - 1));
    }
};

void User::MkInit(const std::string& conf, AtmosComponent& atmos)
{
    auto& DENS_hyd = atmos.Vars().AuxVars()[AtmosVars::DENS_hyd];
    auto& PRES_hyd = atmos.Vars().AuxVars()[AtmosVars::PRES_hyd];
    fluid_dyn_solver::hydrostatic::CalcBasicStateConstT(DENS_hyd, PRES_hyd, kTemp0, ReadSfcPres(conf));

    auto& PTracer = atmos.Vars().Tracers()[common::TracerInqId("PTracer")];
    const TracerQ1 q1;
    const auto h2d = atmos.Mesh().Elem().DeviceData().IndexH2Dto3D;
    const auto& mesh = atmos.MeshGM().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto m = mesh.LocalMesh(n).DeviceData();
        const auto q = PTracer.Local(n).DeviceData().val;
        utility::ParallelFor(q.extent(0), m.Ne, [=](size_t p, size_t ke) {
            const size_t p2D = static_cast<size_t>(h2d(p)), ke2D = static_cast<size_t>(m.EMap3Dto2D(ke));
            q(p, ke) = q1(m.lon2D(p2D, ke2D), m.lat2D(p2D, ke2D), m.zlev(p, ke));
        });
    }
    utility::Fence();
    SetMomentum(atmos, 0.0);
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
