/*
 * @par Description
 * Unit test of common::CoriolisParam (FElib/src_cpp/common/scale_coriolis_param.hpp).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>

#include "common/scale_coriolis_param.hpp"
#include "cpp_test_harness.hpp"

using namespace FElib::test;
using namespace FElib::common;

int main()
{
    return RunTestMain("test_coriolis_param_cpp", [] {
        const double PI = Const().PI, OHM = Const().OHM;
        Check(CoriolisTypeFromName("NONE") == CoriolisType::kNone && CoriolisTypeFromName("PLANE") == CoriolisType::kPlane &&
                  CoriolisTypeFromName("SPHERE") == CoriolisType::kSphere,
              "types from the names");
        CheckThrows([] { CoriolisTypeFromName("plane"); }, "unknown name");

        Check(CoriolisParam::None()(3.0, 1.0) == 0.0, "NONE is 0");
        const auto plane = CoriolisParam::Plane(1.0e-4, 2.0e-11, 1.0e6);
        Check(std::abs(plane(3.0e6, 1.0) - 1.4e-4) < 1.0e-18, "PLANE: f0 + beta * (y - y0)");
        Check(plane(1.0e6, 0.3) == 1.0e-4, "PLANE does not use lat");
        const auto sphere = CoriolisParam::Sphere();
        Check(sphere(5.0, 0.0) == 0.0, "SPHERE: 0 at the equator");
        Check(std::abs(sphere(5.0, PI / 6.0) - OHM) < 1.0e-15 * OHM, "SPHERE: OHM at 30N");
        Check(sphere(5.0, -0.5 * PI) == -2.0 * OHM, "SPHERE: -2 OHM at the south pole");
    });
}
