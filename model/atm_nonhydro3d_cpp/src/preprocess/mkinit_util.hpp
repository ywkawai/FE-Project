/*
 * @par Description
 * Functions useful to make the initial data (mod_mkinit_util of
 * model/atm_nonhydro3d).
 *
 * The user files (user.cpp) are compiled with $(CXXFLAGS_NOMATHERRNO), so that
 * the functions given to these templates can use utility/simd_math.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "common/scale_random.hpp"
#include "felib/common.hpp"
#include "felib/mesh_3d.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/simd_math.hpp"

namespace ScaleDG {
namespace mkinit_util {

//! The Galerkin projection of a function on the elements of a local mesh
//! (Fortran mkinitutil_GalerkinProjection): func is evaluated at the nodes of
//! an element of the orders order_h, order_v, and projected.
//! @param func double(double x, double y, double z); it is called in a SIMD loop.
//! @return the values at the nodes, (p, ke) -> [p + ke * Np], over the interior.
template <typename Func>
std::vector<double> GalerkinProjection(const FElib::element::HexahedralElement& elem,
                                       const FElib::mesh::LocalMesh3D& lcmesh, int order_h, int order_v,
                                       const Func& func)
{
    using std::size_t;
    const FElib::element::HexahedralElement elem_intrp(order_h, order_v, false);
    const size_t np = static_cast<size_t>(elem.Np()), npi = static_cast<size_t>(elem_intrp.Np());
    const size_t ne = static_cast<size_t>(lcmesh.Ne());
    std::vector<double> L2ProjMat_buf(np * npi);
    FElib::utility::HostView<double, 2> L2ProjMat(L2ProjMat_buf.data(), np, npi);
    elem.GenL2ProjMat(elem_intrp, L2ProjMat);

    const auto x1 = elem_intrp.x1(), x2 = elem_intrp.x2(), x3 = elem_intrp.x3();
    const auto pos_ev = lcmesh.pos_ev();
    const auto EToV = lcmesh.EToV();
    // the coordinate d of the vertex v (0-based) of an element
    const auto vertex = [&](size_t ke, size_t v, size_t d) { return pos_ev(static_cast<size_t>(EToV(ke, v)), d); };

    std::vector<double> q(np * ne), q_intrp(npi);
    for (size_t ke = 0; ke < ne; ++ke) {
        const double vx1 = vertex(ke, 0, 0), vx2 = vertex(ke, 1, 0);
        const double vy1 = vertex(ke, 0, 1), vy4 = vertex(ke, 3, 1);
        const double vz1 = vertex(ke, 0, 2), vz5 = vertex(ke, 4, 2);
        FELIB_OMP_SIMD(omp simd)
        for (size_t j = 0; j < npi; ++j) {
            q_intrp[j] = func(vx1 + 0.5 * (x1(j) + 1.0) * (vx2 - vx1), vy1 + 0.5 * (x2(j) + 1.0) * (vy4 - vy1),
                              vz1 + 0.5 * (x3(j) + 1.0) * (vz5 - vz1));
        }
        for (size_t i = 0; i < np; ++i) {
            double s = 0.0;
            for (size_t j = 0; j < npi; ++j) s = s + L2ProjMat(i, j) * q_intrp[j];
            q[i + ke * np] = s;
        }
    }
    return q;
}

//! A cosine bell (Fortran mkinitutil_calc_cosinebell without z_func_type and
//! cosbell_exponent): qmax (1 + cos(pi r)) / 2 for r <= 1 and 0 for r > 1, with
//! r^2 = ((x - xc)/rx)^2 + ((y - yc)/ry)^2 + ((z - zc)/rz)^2, projected as GalerkinProjection.
inline std::vector<double> CosineBell(const FElib::element::HexahedralElement& elem,
                                      const FElib::mesh::LocalMesh3D& lcmesh, double qmax, double rx, double ry,
                                      double rz, double xc, double yc, double zc, int order_h, int order_v)
{
    const double pi = FElib::common::Const().PI;
    return GalerkinProjection(elem, lcmesh, order_h, order_v, [=](double x, double y, double z) {
        const double xr = (x - xc) / rx, yr = (y - yc) / ry, zr = (z - zc) / rz;
        const double r = std::sqrt(xr * xr + yr * yr + zr * zr);
        const double bell = qmax * (0.5 * (1.0 + std::cos(pi * r)));
        return r <= 1.0 ? bell : 0.0;
    });
}

//! GalerkinProjection on the cubed sphere (Fortran mkinitutil_GalerkinProjection_global).
//! @param func double(double lon, double lat, double z).
template <typename Func>
std::vector<double> GalerkinProjectionGlobal(const FElib::element::HexahedralElement& elem,
                                             const FElib::mesh::LocalMesh3D& lcmesh, int order_h, int order_v,
                                             const Func& func)
{
    const FElib::common::CubedSphereCoordCnv cnv(lcmesh.PanelID());
    return GalerkinProjection(elem, lcmesh, order_h, order_v, [=](double alpha, double beta, double z) {
        const FElib::common::Vec2 pos = cnv.CS2LonLatPos(alpha, beta, 1.0);
        return func(pos.v1, pos.v2, z);
    });
}

//! The central angle between (lon, lat) and (lonc, latc) [rad]. The cosine is limited to [-1, 1]:
//! Fortran does not do it, and has NaN if a rounding error makes it larger than 1.
inline double CentralAngle(double lon, double lat, double lonc, double latc)
{
    const double c = std::sin(latc) * std::sin(lat) + std::cos(latc) * std::cos(lat) * std::cos(lon - lonc);
    return std::acos(std::max(-1.0, std::min(1.0, c)));
}

//! A cosine bell on the sphere with a sine function in the vertical (Fortran
//! mkinitutil_calc_cosinebell_global with z_func_type = 'sin' and without cosbell_exponent):
//! qmax (1 + cos(pi r)) / 2 * sin(nv pi z / zt) for r <= 1 and 0 for r > 1, where r rh is the distance
//! from (lonc, latc) on the sphere of radius rplanet, projected as GalerkinProjection.
inline std::vector<double> CosineBellGlobal(const FElib::element::HexahedralElement& elem,
                                            const FElib::mesh::LocalMesh3D& lcmesh, double qmax, double rh, double lonc,
                                            double latc, double rplanet, int nv, double zt, int order_h, int order_v)
{
    const double pi = FElib::common::Const().PI;
    return GalerkinProjectionGlobal(elem, lcmesh, order_h, order_v, [=](double lon, double lat, double z) {
        const double r = rplanet / rh * CentralAngle(lon, lat, lonc, latc);
        const double bell = qmax * (0.5 * (1.0 + std::cos(pi * r))) * std::sin(nv * pi * z / zt);
        return r <= 1.0 ? bell : 0.0;
    });
}

//! The random numbers for the disturbances of the initial state, with the settings of PARAM_RANDOM:
//! RANDOM_FIX (default: false) and RANDOM_FIXED_SEED. Without RANDOM_FIX the seed is made from the time.
inline FElib::common::Random MakeRandom(const std::string& conf, int rank)
{
    bool RANDOM_FIX = false;
    int RANDOM_FIXED_SEED = -999;
    FElib::common::ReadNamelist(conf, "PARAM_RANDOM",
                                {{"RANDOM_FIX", RANDOM_FIX}, {"RANDOM_FIXED_SEED", RANDOM_FIXED_SEED}},
                                "RANDOM_setup");
    const auto time = std::chrono::system_clock::now().time_since_epoch().count();
    return FElib::common::Random(static_cast<std::uint64_t>(RANDOM_FIX ? RANDOM_FIXED_SEED : time), rank);
}

}  // namespace mkinit_util
}  // namespace ScaleDG
