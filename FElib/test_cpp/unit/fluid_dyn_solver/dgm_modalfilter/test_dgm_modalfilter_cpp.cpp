/*
 * @par Description
 * Unit test of the modal filter applied to the prognostic variables of the
 * atmospheric dynamical cores (fluid_dyn_solver::AtmDynModalFilter,
 * FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.*), without the
 * Fortran version (the comparison with it is FElib/test_cpp/compare/bnd_modalfilter):
 *  - without the weight, each variable equals element::ApplyModalFilter of it;
 *  - a field in the span of the low modes (a polynomial of low degree in each
 *    element) is not changed, without the weight and, on a flat box (Gsqrt = 1),
 *    with it;
 *  - with the weight over a topography, Gsqrt * q after the filter equals the
 *    filter of Gsqrt * q;
 *  - the halo is not changed; the tensor-product and the general filters agree;
 *  - the argument checks.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::element::ModalFilter3DGeneral;
using FElib::element::ModalFilter3DTensorProd;
using FElib::element::ModalFilterParams;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
using Real = double;
using std::size_t;

namespace {

const ModalFilterParams kMFh{0.5, 36.0, 16}, kMFv{0.5, 36.0, 16};

struct Box {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    std::vector<MeshField3D> q;

    Box(int ph, int pv)
        : elem(ph, pv, true), mesh(3, 2, 2, 0.0, 3000.0, 0.0, 2000.0, 0.0, 2000.0, true, true, false, elem, 1, 1, 1, 1, 0)
    {
        q.reserve(5);
        for (const char* n : {"DDENS", "MOMX", "MOMY", "MOMZ", "THERM"}) q.emplace_back(n, "1", mesh);
    }
    size_t Np() const { return static_cast<size_t>(elem.Np()); }
    size_t Ne() const { return static_cast<size_t>(mesh.LocalMesh(0).Ne()); }

    //! Random values in the whole arrays (with the halo), then on the device.
    void FillRandom(unsigned seed)
    {
        unsigned s = seed * 2654435761u + 12345u;
        for (auto& f : q) {
            auto v = f.Local(0).val();
            for (size_t i = 0; i < v.extent(0) * v.extent(1); ++i) {
                s = s * 1664525u + 1013904223u;
                v.data()[i] = -1.0 + 2.0 * static_cast<Real>(s >> 8) / static_cast<Real>(1u << 24);
            }
            f.UpdateDevice();
        }
    }
    //! A topography over which Gsqrt varies (terrain-following coordinate).
    void SetTopography()
    {
        MeshField2D topo("topo", "m", mesh.MeshRect2D());
        const auto& lc2 = mesh.MeshRect2D().LocalMesh(0);
        const auto pos = lc2.pos_en();
        auto v = topo.Local(0).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                v(p, ke) = 200.0 + 150.0 * std::sin(2.0 * std::acos(-1.0) * pos(p, ke, 0) / 3000.0);
            }
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
        comm.Put({&topo}, 0);
        comm.Exchange();
        comm.Get({&topo}, 0);
        topo.UpdateHost();
        MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
        const auto& lc = mesh.LocalMesh(0);
        FElib::mesh::meshutil_vcoord::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(),
                                                GsqrtV.Local(0).val(), topo.Local(0).val(), 2000.0,
                                                FElib::mesh::meshutil_vcoord::kTerrainFollowingID, lc, lc2);
        mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(),
                                    G23.Local(0).val());
    }
    std::vector<std::vector<Real>> Snapshot()
    {
        std::vector<std::vector<Real>> s;
        for (auto& f : q) {
            f.UpdateHost();
            const auto v = f.Local(0).val();
            s.emplace_back(v.data(), v.data() + v.extent(0) * v.extent(1));
        }
        return s;
    }
    template <typename Filter>
    void Apply(fd::AtmDynModalFilter& mf, const Filter& filter, bool weight)
    {
        mf.Apply(q[0].Local(0), q[1].Local(0), q[2].Local(0), q[3].Local(0), q[4].Local(0), filter, weight);
    }
};

//! out = filter(in) for the interior (Np, Ne) by element::ApplyModalFilter.
template <typename Filter>
std::vector<Real> Reference(const Filter& filter, const std::vector<Real>& in, size_t np, size_t ne)
{
    FElib::utility::DualArray<Real> a(np * ne), b(np * ne), w(np * ne);
    std::copy(in.begin(), in.begin() + static_cast<std::ptrdiff_t>(np * ne), a.HostData());
    a.UpdateDevice();
    FElib::element::ApplyModalFilter(filter.DeviceOp(), a.DeviceView<2>(np, ne), b.DeviceView<2>(np, ne),
                                     w.DeviceView<2>(np, ne));
    FElib::utility::FenceAll();
    b.UpdateHost();
    return std::vector<Real>(b.HostData(), b.HostData() + np * ne);
}

Real MaxDiff(const Real* a, const Real* b, size_t n)
{
    Real d = 0.0;
    for (size_t i = 0; i < n; ++i) d = std::max(d, std::abs(a[i] - b[i]));
    return d;
}

template <typename Filter>
void CheckUnweighted(const std::string& name, int ph, int pv)
{
    Box box(ph, pv);
    const Filter filter(box.elem, kMFh, kMFv);
    box.FillRandom(1);
    const auto before = box.Snapshot();
    fd::AtmDynModalFilter mf;
    box.Apply(mf, filter, false);
    const auto after = box.Snapshot();
    const size_t n = box.Np() * box.Ne();
    Real d = 0.0, halo = 0.0, change = 0.0;
    for (size_t v = 0; v < 5; ++v) {
        const auto ref = Reference(filter, before[v], box.Np(), box.Ne());
        d = std::max(d, MaxDiff(after[v].data(), ref.data(), n));
        change = std::max(change, MaxDiff(after[v].data(), before[v].data(), n));
        halo = std::max(halo, MaxDiff(after[v].data() + n, before[v].data() + n, before[v].size() - n));
    }
    std::ostringstream m;
    m << name << ": without the weight, each variable = ApplyModalFilter (diff " << d << ", change " << change << ")";
    Check(d == 0.0 && change > 1e-3, m.str());
    Check(halo == 0.0, name + ": the halo is not changed");
}

//! A polynomial of degree 1 in each direction inside each element is in the span of the low modes.
template <typename Filter>
void CheckLowModes(const std::string& name, int ph, int pv)
{
    Box box(ph, pv);
    const Filter filter(box.elem, kMFh, kMFv);
    const auto pos = box.mesh.LocalMesh(0).pos_en();
    for (size_t v = 0; v < 5; ++v) {
        auto val = box.q[v].Local(0).val();
        for (size_t ke = 0; ke < box.Ne(); ++ke) {
            for (size_t p = 0; p < box.Np(); ++p) {
                val(p, ke) = 1.0 + 0.3 * v + 1e-3 * pos(p, ke, 0) - 2e-3 * pos(p, ke, 1) + 5e-4 * pos(p, ke, 2) +
                             0.01 * static_cast<Real>(ke);
            }
        }
        box.q[v].UpdateDevice();
    }
    const auto before = box.Snapshot();
    fd::AtmDynModalFilter mf;
    for (int weight = 0; weight <= 1; ++weight) {
        box.Apply(mf, filter, weight != 0);
        const auto after = box.Snapshot();
        Real d = 0.0;
        for (size_t v = 0; v < 5; ++v) d = std::max(d, MaxDiff(after[v].data(), before[v].data(), after[v].size()));
        std::ostringstream m;
        m << name << ": a linear field is not changed" << (weight ? " (Gsqrt weight, flat)" : "") << " (diff " << d
          << ")";
        Check(d <= 1e-12, m.str());
    }
}

template <typename Filter>
void CheckWeighted(const std::string& name, int ph, int pv)
{
    Box box(ph, pv);
    box.SetTopography();
    const Filter filter(box.elem, kMFh, kMFv);
    box.FillRandom(2);
    const auto before = box.Snapshot();
    fd::AtmDynModalFilter mf;
    box.Apply(mf, filter, true);
    const auto after = box.Snapshot();
    const auto g = box.mesh.LocalMesh(0).Gsqrt();
    const size_t n = box.Np() * box.Ne();
    Real d = 0.0, s = 0.0, gmin = 1e300, gmax = 0.0;
    for (size_t i = 0; i < n; ++i) {
        gmin = std::min(gmin, g.data()[i]);
        gmax = std::max(gmax, g.data()[i]);
    }
    for (size_t v = 0; v < 5; ++v) {
        std::vector<Real> gq(before[v]);
        for (size_t i = 0; i < n; ++i) gq[i] *= g.data()[i];
        const auto ref = Reference(filter, gq, box.Np(), box.Ne());
        for (size_t i = 0; i < n; ++i) {
            d = std::max(d, std::abs(g.data()[i] * after[v][i] - ref[i]));
            s = std::max(s, std::abs(ref[i]));
        }
    }
    std::ostringstream m;
    m << name << ": with the weight, Gsqrt q = filter(Gsqrt q) (rel. " << d / s << ", Gsqrt in [" << gmin << ", "
      << gmax << "])";
    Check(d <= 1e-14 * s && gmax - gmin > 0.05, m.str());
}

void TestFilters()
{
    std::cout << "TestFilters\n";
    CheckUnweighted<ModalFilter3DTensorProd>("tensor-product p=3", 3, 3);
    CheckUnweighted<ModalFilter3DGeneral>("general p_h=3 p_v=2", 3, 2);
    CheckLowModes<ModalFilter3DTensorProd>("tensor-product p=3", 3, 3);
    CheckLowModes<ModalFilter3DGeneral>("general p_h=3 p_v=2", 3, 2);
    CheckWeighted<ModalFilter3DTensorProd>("tensor-product p=3", 3, 3);
    CheckWeighted<ModalFilter3DGeneral>("general p_h=3 p_v=2", 3, 2);
}

void TestFiltersAgree()
{
    std::cout << "TestFiltersAgree\n";
    Box a(3, 3), b(3, 3);
    a.SetTopography();
    b.SetTopography();
    a.FillRandom(3);
    b.FillRandom(3);
    fd::AtmDynModalFilter mf;
    a.Apply(mf, ModalFilter3DTensorProd(a.elem, kMFh, kMFv), true);
    b.Apply(mf, ModalFilter3DGeneral(b.elem, kMFh, kMFv), true);
    const auto sa = a.Snapshot(), sb = b.Snapshot();
    Real d = 0.0;
    for (size_t v = 0; v < 5; ++v) d = std::max(d, MaxDiff(sa[v].data(), sb[v].data(), sa[v].size()));
    std::ostringstream m;
    m << "tensor-product and general filters agree (diff " << d << ")";
    Check(d <= 1e-13, m.str());
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    Box box(2, 2), other(2, 2);
    const HexahedralElement elem3(3, 3, true);
    const ModalFilter3DTensorProd f3(elem3, kMFh, kMFv);
    fd::AtmDynModalFilter mf;
    CheckThrows([&] { box.Apply(mf, f3, false); }, "a filter of another element throws");
    const ModalFilter3DTensorProd f2(box.elem, kMFh, kMFv);
    CheckThrows(
        [&] {
            mf.Apply(box.q[0].Local(0), box.q[1].Local(0), other.q[2].Local(0), box.q[3].Local(0), box.q[4].Local(0),
                     f2, true);
        },
        "a field on another local mesh throws");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_dgm_modalfilter_cpp", argc, argv, [] {
        TestFilters();
        TestFiltersAgree();
        TestArgumentChecks();
    });
}
