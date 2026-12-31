/*
 * @par Description
 * Functions shared by the unit tests of the C++ version of the model.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>

#include "cpp_test_harness.hpp"

namespace ScaleDG {
namespace test {

using std::size_t;

//! Writes a configuration file and returns its name.
inline std::string Conf(const std::string& groups)
{
    static int num = 0;
    const std::string name = "test_" + std::to_string(num++) + ".conf";
    std::ofstream(name) << groups;
    return name;
}

//! Sets field to f(n, p, ke) at the nodes of the interior elements.
template <typename FieldT, typename F>
void SetField(FieldT& field, F&& f)
{
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto v = field.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(field.Local(n).Mesh().Ne()); ++ke) {
            for (size_t p = 0; p < v.extent(0); ++p) v(p, ke) = f(n, p, ke);
        }
    }
    field.UpdateDevice();
}

//! The maximum of |field - f(n, p, ke)|.
template <typename FieldT, typename F>
double MaxError(FieldT& field, F&& f)
{
    field.UpdateHost();
    double m = 0.0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto v = field.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(field.Local(n).Mesh().Ne()); ++ke) {
            for (size_t p = 0; p < v.extent(0); ++p) {
                const double e = std::abs(v(p, ke) - f(n, p, ke));
                m = e <= m ? m : e;  // NaN is an error
            }
        }
    }
    return m;
}

//! Checks err < tol, and writes err if it is not.
inline void CheckError(double err, double tol, const std::string& what)
{
    std::ostringstream os;
    if (!(err < tol)) os << " (error " << err << ", tolerance " << tol << ")";
    FElib::test::Check(err < tol, what + os.str());
}

//! Values that are different at each node.
inline double Noise(int n, size_t p, size_t ke)
{
    return std::sin(1.3 * n + 0.7 * static_cast<double>(p) + 2.9 * static_cast<double>(ke));
}

}  // namespace test
}  // namespace ScaleDG
