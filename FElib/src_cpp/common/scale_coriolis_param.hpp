/*
 * @par Description
 * Coriolis parameter. Ported from FElib/src/common/scale_coriolis_param.F90.
 *
 * CoriolisParam is trivially copyable and gives the value at one point, on the
 * host and in the lambda of a kernel:
 *
 *   const auto cor = CoriolisParam::Sphere();
 *   ... f(p, ke) = cor(y, lat(p, ke));
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"

namespace FElib {
namespace common {

enum class CoriolisType { kNone, kPlane, kSphere };

//! Type from its name in the namelist (NONE, PLANE, SPHERE).
//! @throws std::invalid_argument for another name.
inline CoriolisType CoriolisTypeFromName(const std::string& name)
{
    if (name == "NONE") return CoriolisType::kNone;
    if (name == "PLANE") return CoriolisType::kPlane;
    if (name == "SPHERE") return CoriolisType::kSphere;
    throw std::invalid_argument("CoriolisTypeFromName: the type must be NONE, PLANE or SPHERE: " + name);
}

class CoriolisParam {
public:
    //! No rotation: 0.
    static CoriolisParam None() { return {CoriolisType::kNone, 0.0, 0.0, 0.0, 0.0}; }
    //! f0 + beta * (y - y0).
    static CoriolisParam Plane(double f0, double beta, double y0) { return {CoriolisType::kPlane, f0, beta, y0, 0.0}; }
    //! 2 * OHM * sin(lat), with the current Const().OHM.
    static CoriolisParam Sphere() { return {CoriolisType::kSphere, 0.0, 0.0, 0.0, Const().OHM}; }

    CoriolisType Type() const noexcept { return type_; }

    //! Value at a point; y is used by PLANE only, and lat [rad] by SPHERE only.
    double operator()(double y, double lat) const
    {
        if (type_ == CoriolisType::kPlane) return f0_ + beta_ * (y - y0_);
        if (type_ == CoriolisType::kSphere) return 2.0 * ohm_ * std::sin(lat);
        return 0.0;
    }

private:
    CoriolisParam(CoriolisType type, double f0, double beta, double y0, double ohm)
        : type_(type), f0_(f0), beta_(beta), y0_(y0), ohm_(ohm)
    {
    }
    CoriolisType type_;
    double f0_, beta_, y0_, ohm_;
};

}  // namespace common
}  // namespace FElib
