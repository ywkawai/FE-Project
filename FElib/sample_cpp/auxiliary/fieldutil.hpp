/*
 * @par Description
 * Profiles of the fields for the C++ samples (C++ version of the 1D part of
 * sample/auxiliary/mod_fieldutil.f90). The expressions are written in the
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

}  // namespace fieldutil
}  // namespace FElibSample
