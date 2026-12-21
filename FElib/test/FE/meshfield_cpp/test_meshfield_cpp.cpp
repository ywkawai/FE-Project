/*
 * @par Description
 * Unit test of the C++ mesh fields (MeshField1D/2D/3D, LocalMeshField) and
 * VariableInfo. TestKernel also reads the device data of a local mesh and of a
 * field in kernels (utility::ParallelFor), on the GPU in an OpenACC build.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_variableinfo.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

using namespace FElib::test;
using FElib::data::LocalMeshFieldType;
using FElib::data::MeshField1D;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::element::LineElement;
using FElib::element::QuadrilateralElement;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshLineDom1D;
using FElib::mesh::MeshRectDom2D;
using Real = double;

namespace {

//! Every entry of a host view is zero.
template <typename V>
bool AllZero(const V& v)
{
    for (std::size_t j = 0; j < v.extent(1); ++j) {
        for (std::size_t i = 0; i < v.extent(0); ++i) {
            if (v(i, j) != 0.0) return false;
        }
    }
    return true;
}

void TestShapes()
{
    std::cout << "TestShapes\n";
    const LineElement e1(3, true);
    const MeshLineDom1D m1(4, 0.0, 1.0, e1, 1, 1, 0);
    const QuadrilateralElement e2(2, true);
    const MeshRectDom2D m2(3, 2, 0.0, 1.0, 0.0, 1.0, false, false, e2, 1, 1, 1, 1, 0);
    const HexahedralElement e3(2, 1, true);
    const MeshCubeDom3D m3(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, e3, 1, 1, 1, 1, 0);

    const MeshField1D f1("u", "m/s", m1);
    const MeshField2D f2("h", "m", m2);
    const MeshField3D f3("DDENS", "kg/m3", m3);
    const MeshField3D g3("flux", "kg/m2/s", m3, LocalMeshFieldType::kNodesFaceVal);
    const auto& l1 = m1.LocalMesh(0);
    const auto& l2 = m2.LocalMesh(0);
    const auto& l3 = m3.LocalMesh(0);
    const auto sz = [](int a) { return static_cast<std::size_t>(a); };

    Check(f1.Local(0).val().extent(0) == sz(e1.Np()) && f1.Local(0).val().extent(1) == sz(l1.NeA()), "1D: val (Np, NeA)");
    Check(f2.Local(0).val().extent(0) == sz(e2.Np()) && f2.Local(0).val().extent(1) == sz(l2.NeA()), "2D: val (Np, NeA)");
    Check(f3.Local(0).val().extent(0) == sz(e3.Np()) && f3.Local(0).val().extent(1) == sz(l3.NeA()), "3D: val (Np, NeA)");
    Check(g3.Local(0).face_val().extent(0) == sz(e3.NfpTot()) && g3.Local(0).face_val().extent(1) == sz(l3.Ne()),
          "3D: face_val (NfpTot, Ne)");
    Check(AllZero(f1.Local(0).val()) && AllZero(f3.Local(0).val()) && AllZero(g3.Local(0).face_val()),
          "arrays start at zero");
    Check(f3.Local(0).DataType() == LocalMeshFieldType::kNodesVal
              && g3.Local(0).DataType() == LocalMeshFieldType::kNodesFaceVal,
          "DataType");
    Check(&f3.Local(0).Mesh() == &l3 && &f3.Local(0).LcMeshBase() == &l3 && &f3.Mesh() == &m3, "mesh references");
    CheckThrows([&] { (void)f3.Local(0).face_val(); }, "face_val() of a field of all nodes");
    CheckThrows([&] { (void)g3.Local(0).val(); }, "val() of a field of face nodes");
    CheckThrows([&] { MeshField3D("x", "1", m3, static_cast<LocalMeshFieldType>(3)); }, "unknown data type");
    CheckThrows([&] { (void)f3.Local(1); }, "Local out of range");

    const auto d = g3.Local(0).DeviceData();
    Check(d.Np == sz(e3.Np()) && d.Ne == sz(l3.Ne()) && d.NeA == sz(l3.NeA()) && d.NfpTot == sz(e3.NfpTot())
              && d.face_val.extent(1) == sz(l3.Ne()) && d.val.extent(0) == 0,
          "DeviceData: sizes, only the array of the data type");
}

void TestMeshField()
{
    std::cout << "TestMeshField\n";
    const QuadrilateralElement elem(2, true);
    // 2 x 2 tiles, two local meshes in this process (rank 1 of 2).
    const MeshRectDom2D mesh(4, 4, 0.0, 1.0, 0.0, 1.0, true, true, elem, 2, 2, 2, 2, 1);
    MeshField2D f("PRES", "Pa", mesh);
    Check(f.VarName() == "PRES" && f.Unit() == "Pa" && f.HistID() == -1 && f.MonitorID() == -1,
          "names; hist_id = monitor_id = -1");
    f.SetHistID(3);
    f.SetMonitorID(5);
    Check(f.HistID() == 3 && f.MonitorID() == 5, "SetHistID, SetMonitorID");
    Check(f.LocalMeshNum() == 2 && &f.Local(0).Mesh() == &mesh.LocalMesh(0) && &f.Local(1).Mesh() == &mesh.LocalMesh(1),
          "one local field per local mesh");

    // Through the base class.
    FElib::data::MeshFieldBase& base = f;
    base.LocalField(1).val()(0, 0) = 7.0;
    Check(f.Local(1).val()(0, 0) == 7.0 && &base.LocalField(0) == &f.Local(0), "LocalField (base class)");
    CheckThrows([&] { (void)base.LocalField(2); }, "LocalField out of range");

    // Fields can be moved (e.g. kept in a std::vector); the arrays move with them.
    std::vector<MeshField2D> fields;
    fields.push_back(std::move(f));
    fields.emplace_back("DENS", "kg/m3", mesh);
    fields.emplace_back("RHOT", "kg/m3.K", mesh);
    Check(fields.size() == 3 && fields[0].VarName() == "PRES" && fields[0].Local(1).val()(0, 0) == 7.0
              && &fields[0].Local(1).Mesh() == &mesh.LocalMesh(1) && fields[2].VarName() == "RHOT",
          "fields in a std::vector");
}

void TestKernel()
{
    std::cout << "TestKernel\n";
    using FElib::utility::Fence;
    using FElib::utility::ParallelFor;
    const HexahedralElement elem(2, 2, true);
    const MeshCubeDom3D mesh(3, 2, 2, 0.0, 3.0, 0.0, 2.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    MeshField3D q("q", "1", mesh);
    MeshField3D qf("qf", "1", mesh, LocalMeshFieldType::kNodesFaceVal);
    const std::size_t np = static_cast<std::size_t>(elem.Np()), ne = static_cast<std::size_t>(lc.Ne());
    const std::size_t nfpTot = static_cast<std::size_t>(elem.NfpTot());

    // q = z * J + ke at the interior nodes, from the device data of the mesh.
    const auto dm = lc.DeviceData();
    const auto dq = q.Local(0).DeviceData();
    ParallelFor(np, ne, [=](std::size_t p, std::size_t ke) {
        dq.val(p, ke) = dm.pos_en(p, ke, 2) * dm.J(p, ke) + static_cast<Real>(ke);
    });
    // qf = q at the face nodes (gathered through VMapM).
    const auto dqf = qf.Local(0).DeviceData();
    ParallelFor(nfpTot, ne, [=](std::size_t fp, std::size_t ke) {
        const std::size_t m = static_cast<std::size_t>(dm.VMapM(fp, ke));
        dqf.face_val(fp, ke) = dq.val(m % dq.Np, m / dq.Np);
    });
    Fence();
    q.UpdateHost();
    qf.UpdateHost();

    const auto x = lc.pos_en();
    const auto J = lc.J();
    const auto VMapM = lc.VMapM();
    const auto val = q.Local(0).val();
    const auto fval = qf.Local(0).face_val();
    bool ok_v = true, ok_h = true, ok_f = true;
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) ok_v = ok_v && val(p, ke) == x(p, ke, 2) * J(p, ke) + static_cast<Real>(ke);
        for (std::size_t fp = 0; fp < nfpTot; ++fp) {
            const std::size_t m = static_cast<std::size_t>(VMapM(fp, ke));
            ok_f = ok_f && fval(fp, ke) == val(m % np, m / np);
        }
    }
    for (std::size_t ke = ne; ke < static_cast<std::size_t>(lc.NeA()); ++ke) {
        for (std::size_t p = 0; p < np; ++p) ok_h = ok_h && val(p, ke) == 0.0;
    }
    Check(ok_v, "kernel reads the mesh (pos_en, J) and writes val");
    Check(ok_f, "kernel gathers val to face_val through VMapM");
    Check(ok_h, "the halo is left untouched");

    // Host -> device -> kernel -> host.
    auto v = q.Local(0).val();
    for (std::size_t ke = 0; ke < static_cast<std::size_t>(lc.NeA()); ++ke) {
        for (std::size_t p = 0; p < np; ++p) v(p, ke) = static_cast<Real>(p + ke * np);
    }
    q.UpdateDevice();
    const std::size_t neA = static_cast<std::size_t>(lc.NeA());
    ParallelFor(np, neA, [=](std::size_t p, std::size_t ke) { dq.val(p, ke) *= 2.0; });
    Fence();
    q.UpdateHost();
    bool ok_r = true;
    for (std::size_t ke = 0; ke < neA; ++ke) {
        for (std::size_t p = 0; p < np; ++p) ok_r = ok_r && v(p, ke) == 2.0 * static_cast<Real>(p + ke * np);
    }
    Check(ok_r, "UpdateDevice, kernel, UpdateHost");
}

void TestVariableInfo()
{
    std::cout << "TestVariableInfo\n";
    const FElib::data::VariableInfo vi{1, "DDENS", "deviation of density", "kg/m3", 3, "XYZ", "density"};
    Check(vi.keyID == 1 && vi.NAME == "DDENS" && vi.ndims == 3 && vi.dim_type == "XYZ" && vi.STDNAME == "density",
          "VariableInfo");
}

}  // namespace

int main()
{
    return RunTestMain("test_meshfield_cpp", [] {
        TestShapes();
        TestMeshField();
        TestKernel();
        TestVariableInfo();
    });
}
