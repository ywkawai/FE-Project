/*
 * @par Description
 * Unit test of VarSet (the variables of a model component). The history and
 * the monitor, which need the SCALE library, are tested in
 * test_cpp/compare/model_framework.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "cpp_test_harness.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "model_framework/scale_model_var_set.hpp"

using namespace FElib::test;
using FElib::data::VariableInfo;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
using FElib::model_framework::VarSet2D;
using FElib::model_framework::VarSet3D;

namespace {

enum Var { kDens, kMomx, kVarNum };
std::vector<VariableInfo> Info()
{
    return {{kDens, "DDENS", "deviation of density", "kg/m3", 3, "XYZ", ""},
            {kMomx, "MOMX", "momentum x", "kg/m2/s", 3, "XYZ", ""}};
}

void TestVarSet()
{
    std::cout << "TestVarSet\n";
    const HexahedralElement elem(2, 1, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, false, false, false, elem, 1, 1, 1, 1, 0);

    VarSet3D v(mesh, Info());
    Check(v.Num() == kVarNum && v[kDens].VarName() == "DDENS" && v[kMomx].VarName() == "MOMX"
              && v[kMomx].Unit() == "kg/m2/s" && &v[kDens].Mesh() == &mesh,
          "the fields are made from the list");
    Check(v.Info(kMomx).DESC == "momentum x" && v.Find("MOMX") == kMomx && v.Find("MOMY") == -1, "Info, Find");
    Check(v[kDens].HistID() == -1 && v[kDens].MonitorID() == -1, "not registered at first");
    bool zero = true;
    const auto val = v[kDens].Local(0).val();
    for (std::size_t ke = 0; ke < val.extent(1); ++ke) {
        for (std::size_t p = 0; p < val.extent(0); ++p) zero = zero && val(p, ke) == 0.0;
    }
    Check(zero, "the values are zero");

    std::string names;
    for (const auto& f : v) names += f.VarName() + " ";
    Check(names == "DDENS MOMX ", "range-based for");

    auto* const p = &v[kMomx];
    p->Local(0).val()(0, 0) = 3.0;
    VarSet3D w(std::move(v));
    Check(&w[kMomx] == p && w[kMomx].Local(0).val()(0, 0) == 3.0 && w.Num() == kVarNum,
          "the references stay valid when the set is moved");
    Check(!std::is_copy_constructible_v<VarSet3D>, "not copyable");

    CheckThrows([&] { (void)w[kVarNum]; }, "index out of range");
    CheckThrows([&] { (void)w[-1]; }, "negative index");
    CheckThrows([&] { (void)w.Info(kVarNum); }, "Info out of range");

    VarSet3D none(mesh, {});
    Check(none.Num() == 0 && none.begin() == none.end(), "an empty set (no tracers)");
    VarSet2D h(mesh.MeshRect2D(), {{0, "PREC", "precipitation", "kg/m2/s", 2, "XY", ""}});
    Check(h.Num() == 1 && &h[0].Mesh() == &mesh.MeshRect2D(), "2D fields on the horizontal plane");

    CheckThrows([&] { auto i = Info(); std::swap(i[0], i[1]); VarSet3D(mesh, i); }, "keyID is not the index");
    CheckThrows([&] { auto i = Info(); i[1].NAME = "DDENS"; VarSet3D(mesh, i); }, "the same name twice");
    CheckThrows([&] { auto i = Info(); i[1].NAME = ""; VarSet3D(mesh, i); }, "no name");
}

}  // namespace

int main()
{
    return RunTestMain("test_var_set_cpp", [] { TestVarSet(); });
}
