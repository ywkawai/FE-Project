/*
 * @par Description
 * Profiles of the fields for the C++ samples (C++ version of
 * sample/auxiliary/mod_fieldutil.f90): 1D, 2D and 3D on a box domain, and 2D and 3D on
 * the sphere (...Global...). The expressions are written in the same order as in
 * Fortran, so that the results are the same bit for bit.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace FElibSample {
namespace fieldutil {

//! Kind of the 1D profile of a tracer.
enum class Profile1D { kConstant, kSin, kGaussianHill, kCosineBell, kTopHat };

//! @throws std::invalid_argument for an unknown name.
inline Profile1D GetProfile1DId(const std::string& name)
{
    if (name == "constant") return Profile1D::kConstant;
    if (name == "sin") return Profile1D::kSin;
    if (name == "gaussian-hill") return Profile1D::kGaussianHill;
    if (name == "cosine-bell") return Profile1D::kCosineBell;
    if (name == "top-hat") return Profile1D::kTopHat;
    throw std::invalid_argument("fieldutil: the profile " + name + " is not supported. Check!");
}

//! Value of a 1D tracer profile at x (Fortran fieldutil_get_profile1d_tracer).
//! The domain is assumed to be 0 <= x <= 1.
//!  constant:      params[0]
//!  sin:           sin(params[0] * 2 pi x)        (params[0]: wavenumber)
//!  gaussian-hill: exp(-0.5 (x - params[0])^2 / params[1]^2)
//!  cosine-bell:   (1 + cos(pi d / params[1])) / 2 for d = |x - params[0]| <= params[1], else 0
//!  top-hat:       1 for |x - params[0]| <= params[1], else 0
inline double GetProfile1DTracer(Profile1D id, double x, const double* params, double pi)
{
    switch (id) {
    case Profile1D::kConstant:
        return params[0];
    case Profile1D::kSin:
        return std::sin(params[0] * 2.0 * pi * x);
    case Profile1D::kGaussianHill:
        return std::exp(-0.5 * ((x - params[0]) * (x - params[0])) / (params[1] * params[1]));
    case Profile1D::kCosineBell: {
        const double dist = std::abs(x - params[0]);
        return (dist <= params[1]) ? (1.0 + std::cos(pi * dist / params[1])) * 0.5 : 0.0;
    }
    case Profile1D::kTopHat:
        return (std::abs(x - params[0]) <= params[1]) ? 1.0 : 0.0;
    }
    return 0.0;
}

//! Upwind position of x after the advection with the speed adv_vel for the
//! time nowtime in the periodic domain [dom_min, dom_max]
//! (Fortran fieldutil_get_upwind_pos1d).
inline double GetUpwindPos1D(double x, double adv_vel, double nowtime, double dom_min, double dom_max)
{
    const int period = static_cast<int>(adv_vel * nowtime / (dom_max - dom_min));  // truncated, as in Fortran
    double upos = x - (adv_vel * nowtime - static_cast<double>(period) * (dom_max - dom_min));
    if (upos < dom_min) upos = dom_max + (upos - dom_min);
    return upos;
}

// ---- 2D ----------------------------------------------------------------------

//! Kind of the 2D profile of a tracer.
enum class Profile2D { kConstant, kSin, kGaussianHill, kCosineBell, kTopHat };

//! @throws std::invalid_argument for an unknown name.
inline Profile2D GetProfile2DId(const std::string& name)
{
    if (name == "constant") return Profile2D::kConstant;
    if (name == "sin") return Profile2D::kSin;
    if (name == "gaussian-hill") return Profile2D::kGaussianHill;
    if (name == "cosine-bell") return Profile2D::kCosineBell;
    if (name == "top-hat") return Profile2D::kTopHat;
    throw std::invalid_argument("fieldutil: the profile " + name + " is not supported. Check!");
}

//! Value of a 2D tracer profile at (x, y) (Fortran fieldutil_get_profile2d_tracer).
//! The domain is assumed to be 0 <= x, y <= 1.
//!  constant:      params[0]
//!  sin:           sin(params[0] 2 pi x) sin(params[1] 2 pi y)
//!  gaussian-hill: exp(-0.5 ((x - params[0])^2 + (y - params[1])^2) / params[2]^2)
//!  cosine-bell:   (1 + cos(pi d / params[2])) / 2 for d = |(x, y) - (params[0], params[1])| <= params[2], else 0
//!  top-hat:       1 for |x - params[0]| <= params[2] and |y - params[1]| <= params[3], else 0
inline double GetProfile2DTracer(Profile2D id, double x, double y, const double* params, double pi)
{
    switch (id) {
    case Profile2D::kConstant:
        return params[0];
    case Profile2D::kSin:
        return std::sin(params[0] * 2.0 * pi * x) * std::sin(params[1] * 2.0 * pi * y);
    case Profile2D::kGaussianHill:
        return std::exp(-0.5 * ((x - params[0]) * (x - params[0]) + (y - params[1]) * (y - params[1])) /
                        (params[2] * params[2]));
    case Profile2D::kCosineBell: {
        const double dist = std::sqrt((x - params[0]) * (x - params[0]) + (y - params[1]) * (y - params[1]));
        return (dist <= params[2]) ? (1.0 + std::cos(pi * dist / params[2])) * 0.5 : 0.0;
    }
    case Profile2D::kTopHat:
        return (std::abs(x - params[0]) <= params[2] && std::abs(y - params[1]) <= params[3]) ? 1.0 : 0.0;
    }
    return 0.0;
}

//! Kind of the 2D flow.
enum class Flow2D { kConstant, kRigidBodyRot, kSwirling };

//! @throws std::invalid_argument for an unknown name.
inline Flow2D GetFlow2DId(const std::string& name)
{
    if (name == "constant") return Flow2D::kConstant;
    if (name == "rigid-body-rot") return Flow2D::kRigidBodyRot;
    if (name == "swirling") return Flow2D::kSwirling;
    throw std::invalid_argument("fieldutil: the flow " + name + " is not supported. Check!");
}

//! Velocity of a 2D flow at (x, y) (Fortran fieldutil_get_profile2d_flow).
//! The domain is assumed to be 0 <= x, y <= 1.
//!  constant:       (params[0], params[1])
//!  rigid-body-rot: the rotation with the period params[2]:
//!                  (-2 pi / params[2] (y - params[0]), 2 pi / params[2] (x - params[1]))
//!                  (as in Fortran, y is measured from params[0] and x from params[1])
//!  swirling:       (sin^2(pi x) sin(2 pi y), -sin^2(pi y) sin(2 pi x)) cos(pi params[3] / params[2]),
//!                  where params[3] is the current time
inline void GetProfile2DFlow(Flow2D id, double x, double y, const double* params, double pi, double& u, double& v)
{
    switch (id) {
    case Flow2D::kConstant:
        u = params[0];
        v = params[1];
        return;
    case Flow2D::kRigidBodyRot:
        u = -(2.0 * pi / params[2] * (y - params[0]));
        v = +(2.0 * pi / params[2] * (x - params[1]));
        return;
    case Flow2D::kSwirling: {
        const double fac = std::cos(pi * params[3] / params[2]);
        const double sx = std::sin(pi * x), sy = std::sin(pi * y);
        u = +(sx * sx) * std::sin(2.0 * pi * y) * fac;
        v = -(sy * sy) * std::sin(2.0 * pi * x) * fac;
        return;
    }
    }
}

//! Upwind position of (x, y) after the advection by the flow for the time
//! nowtime (Fortran fieldutil_get_upwind_pos2d): constant (in the periodic
//! domain) and rigid-body-rot only.
//! @param ux, uy [out] the upwind position.
inline void GetUpwindPos2D(Flow2D id, double x, double y, const double* params, double nowtime, double pi,
                           double dom_xmin, double dom_xmax, double dom_ymin, double dom_ymax, double& ux, double& uy)
{
    switch (id) {
    case Flow2D::kConstant:
        ux = GetUpwindPos1D(x, params[0], nowtime, dom_xmin, dom_xmax);
        uy = GetUpwindPos1D(y, params[1], nowtime, dom_ymin, dom_ymax);
        return;
    case Flow2D::kRigidBodyRot: {
        const double r = std::sqrt((x - params[0]) * (x - params[0]) + (y - params[1]) * (y - params[1]));
        const double phi = std::atan2(y - params[1], x - params[0]) - 2.0 * pi / params[2] * nowtime;
        ux = params[0] + r * std::cos(phi);
        uy = params[1] + r * std::sin(phi);
        return;
    }
    case Flow2D::kSwirling:
        ux = x;  // not supported (rejected by CheckUpwindPos2D)
        uy = y;
        return;
    }
}

//! @throws std::invalid_argument if GetUpwindPos2D does not support the flow.
inline void CheckUpwindPos2D(Flow2D id, const std::string& name)
{
    if (id == Flow2D::kSwirling) {
        throw std::invalid_argument("fieldutil_get_upwind_pos2d: " + name + " is not supported. Check!");
    }
}

// ---- 3D ----------------------------------------------------------------------

//! Kind of the 3D profile of a tracer (the names are those of 2D).
using Profile3D = Profile2D;
inline Profile3D GetProfile3DId(const std::string& name) { return GetProfile2DId(name); }

//! Value of a 3D tracer profile at (x, y, z) (Fortran fieldutil_get_profile3d_tracer).
//! The domain is assumed to be 0 <= x, y, z <= 1.
//!  constant:      params[0]
//!  sin:           sin(params[0] 2 pi x) sin(params[1] 2 pi y) sin(params[2] 2 pi z)
//!  gaussian-hill: exp(-0.5 d), d = |(x, y, z) - (params[0], params[1], params[2])|^2 / params[3]^2
//!  cosine-bell:   (1 + cos(pi d / params[3])) / 2 for d = |(x, y, z) - (params[0], params[1], params[2])|
//!                 <= params[3], else 0
//!  top-hat:       1 for |x - params[0]| <= params[3], |y - params[1]| <= params[4] and
//!                 |y - params[2]| <= params[5], else 0 (y in the last condition, as in Fortran)
inline double GetProfile3DTracer(Profile3D id, double x, double y, double z, const double* params, double pi)
{
    switch (id) {
    case Profile3D::kConstant:
        return params[0];
    case Profile3D::kSin:
        return std::sin(params[0] * 2.0 * pi * x) * std::sin(params[1] * 2.0 * pi * y) *
               std::sin(params[2] * 2.0 * pi * z);
    case Profile3D::kGaussianHill: {
        const double dist =
            ((x - params[0]) * (x - params[0]) + (y - params[1]) * (y - params[1]) + (z - params[2]) * (z - params[2])) /
            (params[3] * params[3]);
        return std::exp(-0.5 * dist);
    }
    case Profile3D::kCosineBell: {
        const double dist = std::sqrt((x - params[0]) * (x - params[0]) + (y - params[1]) * (y - params[1]) +
                                      (z - params[2]) * (z - params[2]));
        return (dist <= params[3]) ? (1.0 + std::cos(pi * dist / params[3])) * 0.5 : 0.0;
    }
    case Profile3D::kTopHat:
        return (std::abs(x - params[0]) <= params[3] && std::abs(y - params[1]) <= params[4] &&
                std::abs(y - params[2]) <= params[5])
                   ? 1.0
                   : 0.0;
    }
    return 0.0;
}

//! Kind of the 3D flow: constant only (as in Fortran, where the others are commented out).
enum class Flow3D { kConstant };

//! @throws std::invalid_argument for an unknown name.
inline Flow3D GetFlow3DId(const std::string& name)
{
    if (name == "constant") return Flow3D::kConstant;
    throw std::invalid_argument("fieldutil_get_profile3d_flow: " + name + " is not supported. Check!");
}

//! Velocity of a 3D flow (Fortran fieldutil_get_profile3d_flow).
//!  constant: (params[0], params[1], params[2])
inline void GetProfile3DFlow(Flow3D id, const double* params, double& u, double& v, double& w)
{
    switch (id) {
    case Flow3D::kConstant:
        u = params[0];
        v = params[1];
        w = params[2];
        return;
    }
}

//! Upwind position of (x, y, z) after the advection by the flow for the time
//! nowtime in the periodic domain (Fortran fieldutil_get_upwind_pos3d).
inline void GetUpwindPos3D(Flow3D id, double x, double y, double z, const double* params, double nowtime,
                           double dom_xmin, double dom_xmax, double dom_ymin, double dom_ymax, double dom_zmin,
                           double dom_zmax, double& ux, double& uy, double& uz)
{
    switch (id) {
    case Flow3D::kConstant:
        ux = GetUpwindPos1D(x, params[0], nowtime, dom_xmin, dom_xmax);
        uy = GetUpwindPos1D(y, params[1], nowtime, dom_ymin, dom_ymax);
        uz = GetUpwindPos1D(z, params[2], nowtime, dom_zmin, dom_zmax);
        return;
    }
}

//-- On the sphere ----------------------------------------------------------

//! Constants used by the profiles on the sphere (Fortran: those of scale_const).
struct GlobalConst {
    double pi;       //< PI
    double RPlanet;  //< planetary radius [m]
    double P00;      //< reference pressure [Pa]
    double Grav;     //< gravitational acceleration [m/s2]
    double Rdry;     //< gas constant of the dry air [J/kg/K]
};

//! Distance on the sphere [m] between (lon, lat) and (lon_c, lat_c).
inline double GreatCircleDistance(double lon, double lat, double lon_c, double lat_c, const GlobalConst& cst)
{
    return cst.RPlanet *
           std::acos(std::sin(lat_c) * std::sin(lat) + std::cos(lat_c) * std::cos(lat) * std::cos(lon - lon_c));
}

//! Kind of the profile of a tracer on the sphere: those supported in Fortran.
enum class ProfileGlobal { kCosineBell, kDCMIP11q1 };

//! @throws std::invalid_argument for a name not supported in 2D.
inline ProfileGlobal GetProfile2DGlobalId(const std::string& name)
{
    if (name == "cosine-bell") return ProfileGlobal::kCosineBell;
    throw std::invalid_argument("fieldutil_get_profile2dGlobal: " + name + " is not supported. Check!");
}

//! @throws std::invalid_argument for a name not supported in 3D.
inline ProfileGlobal GetProfile3DGlobalId(const std::string& name)
{
    if (name == "cosine-bell") return ProfileGlobal::kCosineBell;
    if (name == "DCMIP_Test1-1_q1") return ProfileGlobal::kDCMIP11q1;
    throw std::invalid_argument("fieldutil_get_profile3dGlobal: " + name + " is not supported. Check!");
}

//! The tracer q1 of the DCMIP2012 test 1-1: two bells at 5 km on the equator (Fortran DCMIP2012_tracer).
inline double GetDCMIP2012Tracer1(double lon, double lat, double z, const GlobalConst& cst)
{
    const double Rt = 0.5 * cst.RPlanet;       // horizontal half-width
    constexpr double Zt = 1000.0;              // vertical half-width
    constexpr double lat_c = 0.0, z_c = 5000.0;
    const double lon_c[2] = {5.0 * cst.pi / 6.0, 7.0 * cst.pi / 6.0};
    double d[2] = {0.0, 0.0};
    for (int i = 0; i < 2; ++i) {
        const double r = GreatCircleDistance(lon, lat, lon_c[i], lat_c, cst);
        const double dist = (r / Rt) * (r / Rt) + ((z - z_c) / Zt) * ((z - z_c) / Zt);
        d[i] = dist < 1.0 ? dist : 1.0;
    }
    return 1.0 + 0.5 * (std::cos(cst.pi * d[0]) + std::cos(cst.pi * d[1]));
}

//! Value of a tracer profile at (lon, lat) [rad] and z [m] (Fortran
//! fieldutil_get_profile3dGlobal_tracer; in 2D fieldutil_get_profile2dGlobal_tracer, without z).
//!  cosine-bell:      (1 + cos(pi d / params[2])) / 2 for d <= params[2], else 0
//!                    (d: distance [m] from (params[0], params[1]) [rad])
//!  DCMIP_Test1-1_q1: see GetDCMIP2012Tracer1
inline double GetProfileGlobalTracer(ProfileGlobal id, double lon, double lat, double z, const double* params,
                                     const GlobalConst& cst)
{
    switch (id) {
    case ProfileGlobal::kCosineBell: {
        const double dist = GreatCircleDistance(lon, lat, params[0], params[1], cst);
        return (dist <= params[2]) ? (1.0 + std::cos(cst.pi * dist / params[2])) * 0.5 : 0.0;
    }
    case ProfileGlobal::kDCMIP11q1:
        return GetDCMIP2012Tracer1(lon, lat, z, cst);
    }
    return 0.0;
}

//! Kind of the flow on the sphere.
enum class FlowGlobal { kRigidBodyRot, kDCMIP11 };

//! @throws std::invalid_argument for a name not supported in 2D.
inline FlowGlobal GetFlow2DGlobalId(const std::string& name)
{
    if (name == "rigid-body-rot") return FlowGlobal::kRigidBodyRot;
    throw std::invalid_argument("fieldutil_get_flow2dGlobal: " + name + " is not supported. Check!");
}

//! @throws std::invalid_argument for a name not supported in 3D.
inline FlowGlobal GetFlow3DGlobalId(const std::string& name)
{
    if (name == "rigid-body-rot") return FlowGlobal::kRigidBodyRot;
    if (name == "DCMIP_Test1-1") return FlowGlobal::kDCMIP11;
    throw std::invalid_argument("fieldutil_get_flow3dGlobal: " + name + " is not supported. Check!");
}

//! A flow on the sphere (Fortran fieldutil_get_profile3dGlobal_flow; in 2D
//! fieldutil_get_profile2dGlobal_flow). Trivially copyable.
//!  rigid-body-rot: speed params[0] [m/s], axis tilted by params[1] [rad]
//!  DCMIP_Test1-1:  3D deformational flow of the DCMIP2012 test 1-1, with the period of 12
//!                  days, at the time params[3] [s] (Fortran DCMIP2012_deformation_flow)
//! The factors that do not depend on the position are computed in the constructor.
class GlobalFlow {
public:
    GlobalFlow(FlowGlobal id, const double* params, const GlobalConst& cst)
        : id_(id), cst_(cst), speed_(params[0]), cos_tilt_(std::cos(params[1])), sin_tilt_(std::sin(params[1]))
    {
        const double pi = cst.pi, time = params[3];
        OMG0_ = 23000.0 * pi / kTau;
        lon_shift_ = 2.0 * pi * time / kTau;
        cos_t_ = std::cos(pi * time / kTau);
        cos_2t_ = std::cos(2.0 * pi * time / kTau);
        exp_ptop_ = std::exp((kPtop - cst.P00) / (kB * kPtop));
    }

    //! Eastward, northward and vertical velocity [m/s] at (lon, lat) [rad] and z [m].
    void Get(double lon, double lat, double z, double& u, double& v, double& w) const
    {
        switch (id_) {
        case FlowGlobal::kRigidBodyRot:
            u = speed_ * (cos_tilt_ * std::cos(lat) + sin_tilt_ * std::cos(lon) * std::sin(lat));
            v = -speed_ * sin_tilt_ * std::sin(lon);
            w = 0.0;
            return;
        case FlowGlobal::kDCMIP11:
            GetDCMIP11(lon, lat, z, u, v, w);
            return;
        }
    }

private:
    static constexpr double kTau = 1036800.0;   //< period of the motion [s]
    static constexpr double kB = 0.2;           //< normalized pressure depth of the divergent layer
    static constexpr double kPtop = 254.944E2;  //< [Pa]
    static constexpr double kT0 = 300.0;        //< isothermal atmospheric temperature [K]

    void GetDCMIP11(double lon, double lat, double z, double& u, double& v, double& w) const
    {
        const double R = cst_.RPlanet;
        const double lon2 = lon - lon_shift_;
        const double sin_lon2 = std::sin(lon2), cos_lat = std::cos(lat);

        const double pres = cst_.P00 * std::exp(-cst_.Grav * z / (cst_.Rdry * kT0));
        const double exp_bot = std::exp((pres - cst_.P00) / (kB * kPtop));
        const double exp_top = std::exp((kPtop - pres) / (kB * kPtop));
        const double omg = OMG0_ * sin_lon2 * cos_lat * cos_2t_ * (1.0 + exp_ptop_ - exp_bot - exp_top);

        const double ua = 10.0 * R / kTau * (sin_lon2 * sin_lon2) * std::sin(2.0 * lat) * cos_t_ +
                          2.0 * cst_.pi * R / kTau * cos_lat;
        const double ud =
            OMG0_ * R / (kB * kPtop) * std::cos(lon2) * (cos_lat * cos_lat) * cos_2t_ * (-exp_bot + exp_top);

        u = ua + ud;
        v = 10.0 * R / kTau * std::sin(2.0 * lon2) * cos_lat * cos_t_;
        w = -omg / (cst_.Grav * pres / (cst_.Rdry * kT0));
    }

    FlowGlobal id_;
    GlobalConst cst_;
    double speed_, cos_tilt_, sin_tilt_;
    double OMG0_;  //< maximum of the vertical pressure velocity [Pa/s]
    double lon_shift_, cos_t_, cos_2t_, exp_ptop_;
};

}  // namespace fieldutil
}  // namespace FElibSample
