/*
 * @par Description
 * Unit test of fluid_dyn_solver::hydrostatic (scale_atm_dyn_dgm_hydrostatic):
 * the hydrostatic state with a constant Brunt-Vaisala frequency
 * (CalcBasicStateConstBVFreq).
 *  - The values at the nodes of the interior elements are those of the formulas of
 *    the Fortran version evaluated on the host; the halos are left untouched.
 *  - The state is hydrostatic: in each element, the volume integral of DENS_hyd * g
 *    equals the horizontal area times the difference of PRES_hyd between the
 *    bottom and the top of the element (the box has a flat bottom).
 *  - Fields on different meshes are rejected.
 * The comparison with the Fortran version is in test_cpp/compare/nh3d_igw.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>

#include "common/scale_const.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace hs = FElib::fluid_dyn_solver::hydrostatic;
using Real = double;
using std::size_t;

namespace {

constexpr Real kN = 1.0e-2, kPT0 = 300.0, kPsfc = 9.8e4;
constexpr Real kLx = 2000.0, kLy = 1000.0, kZtop = 10000.0;

std::string Str(Real v)
{
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << v;
    return os.str();
}

struct Setup {
    HexahedralElement elem{5, 5, true};
    // 2 x 1 x 4 elements, two local meshes along x
    MeshCubeDom3D mesh{2, 1, 4, 0.0, kLx, 0.0, kLy, 0.0, kZtop, false, false, false, elem, 2, 2, 1, 1, 0};
    MeshField3D dens{"DENS_hyd", "kg/m3", mesh}, pres{"PRES_hyd", "Pa", mesh};

    Setup()
    {
        hs::CalcBasicStateConstBVFreq(dens, pres, kN, kPT0, kPsfc);
        dens.UpdateHost();
        pres.UpdateHost();
    }
};

void TestValues()
{
    Setup s;
    const auto& c = Const();
    Real err = 0.0, halo = 0.0;
    for (int n = 0; n < s.mesh.LocalMeshNum(); ++n) {
        const auto& lc = s.mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const auto d = s.dens.Local(n).val(), p = s.pres.Local(n).val();
        const size_t np = pos.extent(0), ne = static_cast<size_t>(lc.Ne());
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t q = 0; q < np; ++q) {
                const Real pt = kPT0 * std::exp(kN * kN / c.GRAV * pos(q, ke, 2));
                const Real exner = std::pow(kPsfc / c.PRE00, c.Rdry / c.CPdry) +
                                   c.GRAV * c.GRAV / (c.CPdry * kN * kN) * (1.0 / pt - 1.0 / kPT0);
                const Real pref = c.PRE00 * std::pow(exner, c.CPdry / c.Rdry);
                const Real dref = pref / (c.Rdry * exner * pt);
                err = std::max({err, std::abs(p(q, ke) - pref) / pref, std::abs(d(q, ke) - dref) / dref});
            }
        }
        for (size_t ke = ne; ke < static_cast<size_t>(lc.NeA()); ++ke) {
            for (size_t q = 0; q < np; ++q) halo = std::max({halo, std::abs(p(q, ke)), std::abs(d(q, ke))});
        }
    }
    Check(err <= 1e-14, "values at the nodes: max relative difference from the host formulas " + Str(err));
    Check(halo == 0.0, "halos untouched");
}

void TestHydrostaticBalance()
{
    Setup s;
    const Real g = Const().GRAV;
    const auto w = s.elem.IntWeightLgl();
    Real err = 0.0, psfc_err = 0.0;
    for (int n = 0; n < s.mesh.LocalMeshNum(); ++n) {
        const auto& lc = s.mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const auto J = lc.J();
        const auto d = s.dens.Local(n).val(), p = s.pres.Local(n).val();
        const size_t np = pos.extent(0);
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            Real mass = 0.0, zb = pos(0, ke, 2), zt = zb, pb = p(0, ke), pt = pb;
            Real xmin = pos(0, ke, 0), xmax = xmin, ymin = pos(0, ke, 1), ymax = ymin;
            for (size_t q = 0; q < np; ++q) {
                mass += w(q) * J(q, ke) * d(q, ke) * g;
                if (pos(q, ke, 2) < zb) zb = pos(q, ke, 2), pb = p(q, ke);
                if (pos(q, ke, 2) > zt) zt = pos(q, ke, 2), pt = p(q, ke);
                xmin = std::min(xmin, pos(q, ke, 0)), xmax = std::max(xmax, pos(q, ke, 0));
                ymin = std::min(ymin, pos(q, ke, 1)), ymax = std::max(ymax, pos(q, ke, 1));
            }
            const Real dp = (pb - pt) * (xmax - xmin) * (ymax - ymin);
            err = std::max(err, std::abs(mass - dp) / dp);
            if (zb == 0.0) psfc_err = std::max(psfc_err, std::abs(pb - kPsfc) / kPsfc);
        }
    }
    Check(err <= 1e-12, "hydrostatic balance in each element: max relative error " + Str(err));
    Check(psfc_err <= 1e-14, "PRES_hyd at the bottom = pres_sfc: max relative difference " + Str(psfc_err));
}

void TestArgs()
{
    Setup a, b;
    CheckThrows([&] { hs::CalcBasicStateConstBVFreq(a.dens, b.pres, kN, kPT0, kPsfc); },
                "fields on different meshes");
    CheckThrows([&] { hs::CalcBasicStateConstBVFreq(a.dens.Local(0), a.pres.Local(1), kN, kPT0, kPsfc); },
                "local fields on different local meshes");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_hydrostatic_cpp", argc, argv, [] {
        TestValues();
        TestHydrostaticBalance();
        TestArgs();
    });
}
