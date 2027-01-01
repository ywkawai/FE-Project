/*
 * @par Description
 * Unit test of the metrics of the terrain-following coordinate
 * (mesh::meshutil_vcoord, FElib/src_cpp/mesh/scale_meshutil_vcoord.*):
 * flat and linear topographies, for which the DG gradient of the topography
 * is exact, against the closed forms. The halo of the topography is filled
 * by the halo exchange (MPI_COMM_SELF).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <cstddef>
#include <string>

#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;

namespace {

constexpr Real kZTop = 3000.0;

//! Topography zs = a + s * x on the 2D mesh of mesh, with the halo exchanged.
void FillTopo(const MeshCubeDom3D& mesh, MeshField2D& topo, Real a, Real s)
{
    const auto& lc2 = mesh.MeshRect2D().LocalMesh(0);
    const auto pos = lc2.pos_en();
    auto val = topo.Local(0).val();
    for (std::size_t ke = 0; ke < pos.extent(1); ++ke) {
        for (std::size_t p = 0; p < pos.extent(0); ++p) val(p, ke) = a + s * pos(p, ke, 0);
    }
    FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
    topo.UpdateDevice();
    comm.Put({&topo}, 0);
    comm.Exchange();
    comm.Get({&topo}, 0);
    topo.UpdateHost();
}

struct Metrics {
    FElib::utility::DualArray<Real> G13, G23, zlev, GsqrtV;
    std::size_t np, neA;
    Metrics(std::size_t np_, std::size_t neA_)
        : G13(np_ * neA_), G23(np_ * neA_), zlev(np_ * neA_), GsqrtV(np_ * neA_), np(np_), neA(neA_)
    {
        for (auto* a : {&G13, &G23, &zlev, &GsqrtV}) {
            for (std::size_t i = 0; i < a->size(); ++i) a->HostData()[i] = -7.0;  // marker of the halo
        }
    }
    auto V(FElib::utility::DualArray<Real>& a) { return a.HostView<2>(np, neA); }
};

void TestTopo(const std::string& name, Real a, Real s)
{
    std::cout << name << "\n";
    const HexahedralElement elem(2, 2, true);
    const MeshCubeDom3D mesh(4, 2, 3, 0.0, 4000.0, 0.0, 2000.0, 0.0, kZTop, false, false, false, elem, 1, 1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    MeshField2D topo("topo", "m", mesh.MeshRect2D());
    FillTopo(mesh, topo, a, s);

    const std::size_t np = static_cast<std::size_t>(elem.Np()), ne = static_cast<std::size_t>(lc.Ne());
    Metrics m(np, static_cast<std::size_t>(lc.NeA()));
    vc::GetMetric(m.V(m.G13), m.V(m.G23), m.V(m.zlev), m.V(m.GsqrtV), topo.Local(0).val(), kZTop,
                  vc::kTerrainFollowingID, lc, *lc.LcMesh2D());

    const auto pos = lc.pos_en();
    Real ez = 0.0, eg = 0.0, e13 = 0.0, e23 = 0.0;
    bool halo_kept = true;
    for (std::size_t ke = 0; ke < m.neA; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            if (ke >= ne) {
                halo_kept = halo_kept && m.V(m.G13)(p, ke) == -7.0 && m.V(m.zlev)(p, ke) == -7.0;
                continue;
            }
            const Real x = pos(p, ke, 0), zeta = pos(p, ke, 2), zs = a + s * x;
            const Real gv = 1.0 - zs / kZTop;
            ez = std::max(ez, std::abs(m.V(m.zlev)(p, ke) - (zeta + (1.0 - zeta / kZTop) * zs)));
            eg = std::max(eg, std::abs(m.V(m.GsqrtV)(p, ke) - gv));
            e13 = std::max(e13, std::abs(m.V(m.G13)(p, ke) - (-(1.0 - zeta / kZTop) / gv * s)));
            e23 = std::max(e23, std::abs(m.V(m.G23)(p, ke)));
        }
    }
    Check(ez < 1e-9, name + ": zlev = zeta + (1 - zeta/zTop) zs (err " + std::to_string(ez) + ")");
    Check(eg < 1e-14, name + ": GsqrtV = 1 - zs/zTop");
    Check(e13 < 1e-12, name + ": G13 = -(1 - zeta/zTop)/GsqrtV dzs/dx");
    Check(e23 < 1e-12, name + ": G23 = 0 (zs independent of y)");
    Check(halo_kept, name + ": the halo is not changed");
}

void TestErrors()
{
    std::cout << "TestErrors\n";
    Check(vc::VCoordTypeID("TERRAIN_FOLLOWING") == vc::kTerrainFollowingID, "VCoordTypeID(TERRAIN_FOLLOWING)");
    CheckThrows([] { vc::VCoordTypeID("SIGMA"); }, "unknown vertical coordinate");
    const HexahedralElement elem(1, 1, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    const MeshField2D topo("topo", "m", mesh.MeshRect2D());
    Metrics m(static_cast<std::size_t>(elem.Np()), static_cast<std::size_t>(lc.NeA()));
    Metrics bad(static_cast<std::size_t>(elem.Np()), static_cast<std::size_t>(lc.Ne()));
    const auto t = topo.Local(0).val();
    CheckThrows([&] { vc::GetMetric(m.V(m.G13), m.V(m.G23), m.V(m.zlev), m.V(m.GsqrtV), t, 1.0, 2, lc, *lc.LcMesh2D()); },
                "unknown vcoord_id");
    CheckThrows([&] { vc::GetMetric(bad.V(bad.G13), m.V(m.G23), m.V(m.zlev), m.V(m.GsqrtV), t, 1.0, 1, lc, *lc.LcMesh2D()); },
                "G13 of (Np, Ne)");
    CheckThrows([&] { vc::GetMetric(m.V(m.G13), m.V(m.G23), m.V(m.zlev), m.V(m.GsqrtV), t, 0.0, 1, lc, *lc.LcMesh2D()); },
                "zTop = 0");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_meshutil_vcoord_cpp", argc, argv, [] {
        TestTopo("TestFlat", 0.0, 0.0);
        TestTopo("TestLinear", 100.0, 0.05);
        TestErrors();
    });
}
