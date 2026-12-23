/*
 * @par Description
 * Profiles of the fields for the C++ samples (C++ version of the 1D, 2D and 3D
 * (box domain) parts of sample/auxiliary/mod_fieldutil.f90). The expressions are written in the
 * same order as in Fortran, so that the results are the same bit for bit.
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

}  // namespace fieldutil
}  // namespace FElibSample
