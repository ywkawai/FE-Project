/*
 * @par Description
 * Unit test of mesh::MeshTopography (FElib/src_cpp/mesh/scale_mesh_topography.*): the
 * metrics of a 3D mesh with nonuniform levels for flat and linear topographies, for which
 * the DG gradient is exact, against the closed forms, including the halo, and a second
 * call after the topography is changed.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_topography.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

using namespace FElib::test;
using FElib::data::MeshFieldCommCubeDom3D;
using FElib::data::MeshFieldCommRectDom2D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshTopography;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr Real kZTop = 3000.0;
const std::vector<Real> kFz{0.0, 500.0, 1300.0, kZTop};

//! Topography zs = a + sx x + sy y (interior, host only).
void SetLinear(const MeshCubeDom3D& mesh, MeshTopography& topography, Real a, Real sx, Real sy)
{
    const auto pos = mesh.MeshRect2D().LocalMesh(0).pos_en();
    const auto h = topography.Topo().Local(0).val();
    for (size_t ke = 0; ke < pos.extent(1); ++ke) {
        for (size_t p = 0; p < pos.extent(0); ++p) h(p, ke) = a + sx * pos(p, ke, 0) + sy * pos(p, ke, 1);
    }
}

void CheckMetrics(const std::string& name, const MeshCubeDom3D& mesh, Real a, Real sx, Real sy)
{
    const auto& lc = mesh.LocalMesh(0);
    const auto pos = lc.pos_en();
    const auto zlev = lc.zlev();
    const auto Gsqrt = lc.Gsqrt();
    const auto GI3 = lc.GI3();
    const size_t np = Gsqrt.extent(0), ne = pos.extent(1);
    Real ez = 0.0, eg = 0.0, e13 = 0.0, e23 = 0.0, eh = 0.0;
    for (size_t ke = 0; ke < ne; ++ke) {
        for (size_t p = 0; p < np; ++p) {
            const Real zeta = pos(p, ke, 2), zs = a + sx * pos(p, ke, 0) + sy * pos(p, ke, 1);
            const Real gv = 1.0 - zs / kZTop, c = -(1.0 - zeta / kZTop) / gv;
            ez = std::max(ez, std::abs(zlev(p, ke) - (zeta + (1.0 - zeta / kZTop) * zs)));
            eg = std::max(eg, std::abs(Gsqrt(p, ke) - gv));
            e13 = std::max(e13, std::abs(GI3(p, ke, 0) - c * sx));
            e23 = std::max(e23, std::abs(GI3(p, ke, 1) - c * sy));
        }
    }
    // The metrics are continuous, and the halo of a boundary has the values of the inside.
    const auto vm = lc.VMapM(), vp = lc.VMapP();
    for (size_t i = 0; i < vm.size(); ++i) {
        const size_t m = static_cast<size_t>(vm.data()[i]), p = static_cast<size_t>(vp.data()[i]);
        eh = std::max(eh, std::abs(Gsqrt.data()[p] - Gsqrt.data()[m]));
        for (size_t d = 0; d < 2; ++d) {
            eh = std::max(eh, std::abs(GI3(p % np, p / np, d) - GI3(m % np, m / np, d)));
        }
    }
    Check(ez < 1e-9, name + ": zlev = zeta + (1 - zeta/zTop) zs");
    Check(eg < 1e-14, name + ": Gsqrt = 1 - zs/zTop");
    Check(e13 < 1e-12, name + ": G13 = -(1 - zeta/zTop)/Gsqrt dzs/dx");
    Check(e23 < 1e-12, name + ": G23 = -(1 - zeta/zTop)/Gsqrt dzs/dy");
    Check(eh < 1e-12, name + ": the same metrics on both sides of the faces (halo)");
}

void TestMetrics()
{
    std::cout << "TestMetrics\n";
    const HexahedralElement elem(2, 3, true);
    MeshCubeDom3D mesh(4, 2, 3, 0.0, 4000.0, 0.0, 2000.0, 0.0, kZTop, false, false, false, elem, 1, 1, 1, 1, 0, kFz);
    MeshFieldCommRectDom2D comm2D(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
    MeshFieldCommCubeDom3D comm3D(MPI_COMM_SELF, 4, 0, 0, mesh);
    MeshTopography topography("topo", mesh.MeshRect2D());

    topography.SetVCoordinate(mesh, vc::kTerrainFollowingID, kZTop, comm3D, comm2D);
    CheckMetrics("zero (initial)", mesh, 0.0, 0.0, 0.0);
    SetLinear(mesh, topography, 100.0, 0.05, -0.02);
    topography.SetVCoordinate(mesh, vc::kTerrainFollowingID, kZTop, comm3D, comm2D);
    CheckMetrics("linear (second call)", mesh, 100.0, 0.05, -0.02);
}

void TestErrors()
{
    std::cout << "TestErrors\n";
    const HexahedralElement elem(1, 1, true);
    MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, kZTop, false, false, false, elem, 1, 1, 1, 1, 0);
    MeshCubeDom3D other(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, kZTop, false, false, false, elem, 1, 1, 1, 1, 0);
    MeshFieldCommRectDom2D comm2D(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
    MeshFieldCommCubeDom3D comm3D(MPI_COMM_SELF, 4, 0, 0, mesh);
    MeshTopography topography("topo", mesh.MeshRect2D());
    CheckThrows([&] { topography.SetVCoordinate(other, vc::kTerrainFollowingID, kZTop, comm3D, comm2D); },
                "the 2D mesh of another 3D mesh");
    CheckThrows([&] { topography.SetVCoordinate(mesh, 2, kZTop, comm3D, comm2D); }, "unknown vcoord_id");
    SetLinear(mesh, topography, kZTop, 0.0, 0.0);
    CheckThrows([&] { topography.SetVCoordinate(mesh, vc::kTerrainFollowingID, kZTop, comm3D, comm2D); },
                "the topography reaches zTop");
    SetLinear(mesh, topography, std::nan(""), 0.0, 0.0);
    CheckThrows([&] { topography.SetVCoordinate(mesh, vc::kTerrainFollowingID, kZTop, comm3D, comm2D); },
                "NaN in the topography");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_mesh_topography_cpp", argc, argv, [] {
        TestMetrics();
        TestErrors();
    });
}
