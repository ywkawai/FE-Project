// Unit test of the field-data utilities in FElib/src_cpp/utility:
// View (view.hpp), DualArray (dual_array.hpp) and the kernel launchers
// (parallel_for.hpp). Built with OpenACC (nvc++ -acc), the kernels run on the
// GPU; otherwise they run on the host, and the same checks apply.

#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "cpp_test_harness.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"
#include "utility/view.hpp"

using namespace FElib::utility;
using namespace FElib::test;
using std::size_t;

namespace {

// ---------------------------------------------------------------------------
// View
// ---------------------------------------------------------------------------

void TestViewTraits()
{
    using V3 = View<double, 3, DeviceSpace>;
    Check(std::is_trivially_copyable_v<V3>, "View is trivially copyable");
    Check(sizeof(V3) == sizeof(double*) + 3 * sizeof(size_t), "View holds only a pointer and the extents");
    Check((std::is_same_v<View<double, 2>, View<double, 2, HostSpace, LayoutLeft>>),
          "View defaults to HostSpace and LayoutLeft");
    Check((!std::is_convertible_v<View<double, 2, HostSpace>, View<double, 2, DeviceSpace>>),
          "a HostSpace view does not convert to a DeviceSpace view");
    Check((!std::is_convertible_v<View<const double, 2>, View<double, 2>>),
          "a view of const does not convert to a view of non-const");
}

void TestViewLayoutLeft()
{
    const size_t n0 = 3, n1 = 4, n2 = 5;
    std::vector<int> buf(n0 * n1 * n2);
    std::iota(buf.begin(), buf.end(), 0);
    View<int, 3> v(buf.data(), n0, n1, n2);

    bool ok = true;
    for (size_t k = 0; k < n2; ++k)
        for (size_t j = 0; j < n1; ++j)
            for (size_t i = 0; i < n0; ++i) ok = ok && v(i, j, k) == static_cast<int>(i + n0 * (j + n1 * k));
    Check(ok, "LayoutLeft: (i,j,k) -> i + n0*(j + n1*k) (first index fastest, as in Fortran)");
    Check(v.size() == n0 * n1 * n2 && v.extent(0) == n0 && v.extent(1) == n1 && v.extent(2) == n2,
          "size() and extent()");

    View<const int, 3> cv = v;  // implicit conversion to const
    Check(cv(2, 3, 4) == v(2, 3, 4) && cv.data() == v.data(), "conversion to a view of const");

    // Rank 4 and Rank 1
    View<int, 4> v4(buf.data(), n0, n1, 2, 2);  // 3*4*2*2 = 48 <= 60
    Check(v4(1, 2, 1, 1) == static_cast<int>(1 + n0 * (2 + n1 * (1 + 2 * 1))), "LayoutLeft, rank 4");
    View<int, 1> v1(buf.data(), buf.size());
    Check(v1(7) == 7, "rank 1");
}

void TestViewLayoutRight()
{
    const size_t n0 = 3, n1 = 4, n2 = 5;
    std::vector<int> buf(n0 * n1 * n2);
    std::iota(buf.begin(), buf.end(), 0);
    View<int, 3, HostSpace, LayoutRight> v(buf.data(), n0, n1, n2);
    bool ok = true;
    for (size_t i = 0; i < n0; ++i)
        for (size_t j = 0; j < n1; ++j)
            for (size_t k = 0; k < n2; ++k) ok = ok && v(i, j, k) == static_cast<int>(k + n2 * (j + n1 * i));
    Check(ok, "LayoutRight: (i,j,k) -> k + n2*(j + n1*i) (last index fastest)");
}

void TestViewReshapeAndSlice()
{
    // (Np, Ne) <-> (Nh*Nh, Nv, Ne)
    const size_t nh2 = 4, nv = 3, ne = 5, np = nh2 * nv;
    std::vector<double> buf(np * ne);
    std::iota(buf.begin(), buf.end(), 0.0);
    View<double, 2> q(buf.data(), np, ne);
    auto q3 = q.Reshape<3>(nh2, nv, ne);
    Check(q3(1, 2, 3) == q(1 + nh2 * 2, 3), "Reshape (Np,Ne) -> (Nh^2,Nv,Ne) keeps the element order");
    CheckThrows([&] { (void)q.Reshape<2>(np + 1, ne); }, "Reshape with a different total size");

    // Time-integration buffer (Np, Ne, nvar, nstage): a (var, stage) slice is a contiguous (Np, Ne) field.
    const size_t nvar = 3, nstage = 2;
    std::vector<double> tb(np * ne * nvar * nstage);
    std::iota(tb.begin(), tb.end(), 0.0);
    View<double, 4> tend(tb.data(), np, ne, nvar, nstage);
    View<double, 2> s = tend.SliceLast(1).SliceLast(2);
    Check(s.extent(0) == np && s.extent(1) == ne && s.data() == &tend(0, 0, 2, 1),
          "SliceLast: (Np,Ne,nvar,nstage) -> contiguous (Np,Ne) slice of (var=2, stage=1)");
    Check(s(5, 4) == tend(5, 4, 2, 1), "SliceLast: elements match");
}

// ---------------------------------------------------------------------------
// DualArray
// ---------------------------------------------------------------------------

void TestDualArrayBasic()
{
    const size_t n0 = 7, n1 = 5;
    DualArray<double> a(n0 * n1);
    Check(a.size() == n0 * n1 && a.owns(), "DualArray(n): size and ownership");
    Check(reinterpret_cast<std::uintptr_t>(a.HostData()) % DualArray<double>::kAlignment == 0,
          "DualArray: host buffer is aligned");

    auto h = a.HostView<2>(n0, n1);
    bool zero = true;
    for (size_t j = 0; j < n1; ++j)
        for (size_t i = 0; i < n0; ++i) zero = zero && h(i, j) == 0.0;
    Check(zero, "DualArray: host buffer is zero-initialized");

    for (size_t j = 0; j < n1; ++j)
        for (size_t i = 0; i < n0; ++i) h(i, j) = static_cast<double>(i + 10 * j);
    a.UpdateDevice();

    auto d = a.DeviceView<2>(n0, n1);
    ParallelFor(n0, n1, [=](size_t i, size_t j) { d(i, j) = 2.0 * d(i, j) + 1.0; });
    // The host copy is unchanged until UpdateHost (only observable with a separate device memory).
    if (kHasDevice) {
        Fence();
        Check(h(3, 2) == 23.0, "DualArray: the host copy is not changed by a device kernel before UpdateHost");
    }
    a.UpdateHost();

    bool ok = true;
    for (size_t j = 0; j < n1; ++j)
        for (size_t i = 0; i < n0; ++i) ok = ok && h(i, j) == 2.0 * (i + 10 * j) + 1.0;
    Check(ok, "DualArray: host -> device -> kernel -> host round trip");

    CheckThrows([&] { (void)a.HostView<2>(n0, n1 + 1); }, "DualArray::HostView with a wrong shape");
    CheckThrows([&] { (void)a.DeviceView<3>(n0, n1, 2); }, "DualArray::DeviceView with a wrong shape");

    DualArray<double> b = std::move(a);
    Check(a.size() == 0 && a.HostData() == nullptr && b.size() == n0 * n1 && b.HostView()(3 + n0 * 2) == 47.0,
          "DualArray: move construction transfers the buffers");
    DualArray<double> c(3);
    c = std::move(b);
    Check(b.size() == 0 && c.size() == n0 * n1, "DualArray: move assignment");

    DualArray<double> e(0);
    Check(e.size() == 0 && e.HostData() == nullptr, "DualArray(0) holds nothing");
}

// A buffer owned by someone else (as a Fortran array placed on the device by
// `!$acc enter data`) is wrapped with Adopt.
//! The zero fill of the host buffer (parallel with OpenMP above kParallelFillMinBytes):
//! every byte in range is cleared, the bytes after it are untouched. The sizes are not
//! multiples of 8 or of the thread count.
void TestDualArrayZeroFill()
{
    namespace dd = FElib::utility::dual_array_detail;
    for (const size_t bytes : {size_t(100), dd::kParallelFillMinBytes + 13, 3 * dd::kParallelFillMinBytes + 7}) {
        constexpr size_t kGuard = 64;  // bytes after the range, which must stay untouched
        std::vector<unsigned char> buf(bytes, 0xFF);
        buf.insert(buf.end(), kGuard, 0xFF);
        dd::ZeroFill(buf.data(), buf.size() - kGuard);
        bool zero = true, untouched = true;
        for (size_t i = 0; i < bytes; ++i) zero = zero && buf[i] == 0;
        for (size_t i = bytes; i < buf.size(); ++i) untouched = untouched && buf[i] == 0xFF;
        Check(zero && untouched, "ZeroFill clears exactly the range (" + std::to_string(bytes) + " bytes)");
    }
}

void TestDualArrayAdopt()
{
    const size_t n = 1000;
    std::vector<float> ext(n, 1.0f);
#ifdef _OPENACC
    acc_copyin(ext.data(), n * sizeof(float));
#endif
    {
        DualArray<float> a = DualArray<float>::Adopt(ext.data(), n);
        Check(!a.owns() && a.HostData() == ext.data(), "Adopt: wraps the external buffer without owning it");
        auto d = a.DeviceView();
        ParallelFor(n, [=](size_t i) { d(i) += static_cast<float>(i); });
        a.UpdateHost();
    }  // does not free or delete the external buffer
    bool ok = true;
    for (size_t i = 0; i < n; ++i) ok = ok && ext[i] == 1.0f + static_cast<float>(i);
    Check(ok, "Adopt: kernel results reach the external buffer");
#ifdef _OPENACC
    Check(acc_is_present(ext.data(), n * sizeof(float)) != 0, "Adopt: the external buffer stays on the device");
    acc_delete(ext.data(), n * sizeof(float));
    std::vector<float> absent(10);
    CheckThrows([&] { (void)DualArray<float>::Adopt(absent.data(), absent.size()); },
                "Adopt of a buffer that is not on the device");
#endif
}

// ---------------------------------------------------------------------------
// Launchers
// ---------------------------------------------------------------------------

// Each launcher writes a value encoding the indices to every point: checks
// that every point is visited once with the right (first-index-first) order.
template <typename Launch>
bool CheckLauncher3(Launch launch, size_t n0, size_t n1, size_t n2, Queue q)
{
    DualArray<double> a(n0 * n1 * n2);
    auto d = a.DeviceView<3>(n0, n1, n2);
    launch(n0, n1, n2, [=](size_t i, size_t j, size_t k) { d(i, j, k) += i + 1000.0 * j + 1.0e6 * k; }, q);
    a.UpdateHost(q);
    auto h = a.HostView<3>(n0, n1, n2);
    bool ok = true;
    for (size_t k = 0; k < n2; ++k)
        for (size_t j = 0; j < n1; ++j)
            for (size_t i = 0; i < n0; ++i) ok = ok && h(i, j, k) == i + 1000.0 * j + 1.0e6 * k;
    return ok;
}

template <typename Launch>
bool CheckLauncher2(Launch launch, size_t n0, size_t n1, Queue q)
{
    DualArray<double> a(n0 * n1);
    auto d = a.DeviceView<2>(n0, n1);
    launch(n0, n1, [=](size_t i, size_t j) { d(i, j) += i + 1000.0 * j; }, q);
    a.UpdateHost(q);
    auto h = a.HostView<2>(n0, n1);
    bool ok = true;
    for (size_t j = 0; j < n1; ++j)
        for (size_t i = 0; i < n0; ++i) ok = ok && h(i, j) == i + 1000.0 * j;
    return ok;
}

void TestLaunchers()
{
    auto flat3 = [](size_t a, size_t b, size_t c, auto f, Queue q) { ParallelFor(a, b, c, f, q); };
    auto gv3 = [](size_t a, size_t b, size_t c, auto f, Queue q) { ParallelForGangVector(a, b, c, f, q); };
    auto flat2 = [](size_t a, size_t b, auto f, Queue q) { ParallelFor(a, b, f, q); };
    auto gv2 = [](size_t a, size_t b, auto f, Queue q) { ParallelForGangVector(a, b, f, q); };

    // Small, odd sizes and a size large enough for the host OpenMP path.
    Check(CheckLauncher3(flat3, 9, 4, 3, kQueueDefault), "ParallelFor (3D, small)");
    Check(CheckLauncher3(flat3, 64, 8, 100, kQueueDefault), "ParallelFor (3D, large)");
    Check(CheckLauncher3(gv3, 9, 4, 3, kQueueDefault), "ParallelForGangVector (3D, small)");
    Check(CheckLauncher3(gv3, 64, 8, 100, kQueueDefault), "ParallelForGangVector (3D, large)");
    Check(CheckLauncher2(flat2, 13, 7, kQueueDefault), "ParallelFor (2D)");
    Check(CheckLauncher2(gv2, 130, 170, kQueueDefault), "ParallelForGangVector (2D)");
    Check(CheckLauncher3(flat3, 9, 4, 3, kQueueSync), "ParallelFor on the synchronous queue");
    Check(CheckLauncher3(gv3, 9, 4, 3, 2), "ParallelForGangVector on queue 2");
    Check(CheckLauncher3(flat3, 0, 4, 3, kQueueDefault), "ParallelFor with an empty range");

    {
        const size_t n = 20000;
        DualArray<double> a(n);
        auto d = a.DeviceView();
        ParallelFor(n, [=](size_t i) { d(i) = 0.5 * i; });
        a.UpdateHost();
        bool ok = true;
        for (size_t i = 0; i < n; ++i) ok = ok && a.HostView()(i) == 0.5 * i;
        Check(ok, "ParallelFor (1D)");
    }

#ifdef _OPENACC
    {
        DualArray<int> on(64);
        auto d = on.DeviceView();
        ParallelFor(64, [=](size_t i) { d(i) = acc_on_device(acc_device_not_host) ? 1 : 0; });
        on.UpdateHost();
        int cnt = 0;
        for (size_t i = 0; i < 64; ++i) cnt += on.HostView()(i);
        Check(cnt == 64, "the kernels run on the device");
    }
#endif
}

// A sum-factorization kernel as used in the DG operators, with the order as a
// template parameter: out(ij,k,ke) = sum_kk D(k,kk) * in(ij,kk,ke).
// D is a small (NP x NP) matrix held in a device View captured by the lambda.
template <int NP, bool kGangVector>
void DerivZ(View<const double, 2, DeviceSpace> D, View<const double, 3, DeviceSpace> in,
            View<double, 3, DeviceSpace> out)
{
    auto body = [=](size_t ij, size_t k, size_t ke) {
        double s = 0.0;
        for (int kk = 0; kk < NP; ++kk) s += D(k, kk) * in(ij, kk, ke);
        out(ij, k, ke) = s;
    };
    if constexpr (kGangVector) {
        ParallelForGangVector(in.extent(0), NP, in.extent(2), body);
    } else {
        ParallelFor(in.extent(0), NP, in.extent(2), body);
    }
}

void TestSumFactorizationKernel()
{
    constexpr int NP = 4;
    const size_t nh2 = NP * NP, ne = 300;
    DualArray<double> D(NP * NP), in(nh2 * NP * ne), out_flat(nh2 * NP * ne), out_gv(nh2 * NP * ne);
    auto hD = D.HostView<2>(NP, NP);
    for (int j = 0; j < NP; ++j)
        for (int i = 0; i < NP; ++i) hD(i, j) = 1.0 / (1.0 + i + 2 * j);
    auto hin = in.HostView<3>(nh2, NP, ne);
    for (size_t ke = 0; ke < ne; ++ke)
        for (int k = 0; k < NP; ++k)
            for (size_t ij = 0; ij < nh2; ++ij) hin(ij, k, ke) = static_cast<double>((ij * 7 + k * 3 + ke) % 11);
    D.UpdateDevice();
    in.UpdateDevice();

    DerivZ<NP, false>(D.DeviceView<2>(NP, NP), in.DeviceView<3>(nh2, NP, ne), out_flat.DeviceView<3>(nh2, NP, ne));
    DerivZ<NP, true>(D.DeviceView<2>(NP, NP), in.DeviceView<3>(nh2, NP, ne), out_gv.DeviceView<3>(nh2, NP, ne));
    out_flat.UpdateHost();
    out_gv.UpdateHost();

    double err_flat = 0.0, err_gv = 0.0;
    auto hf = out_flat.HostView<3>(nh2, NP, ne);
    auto hg = out_gv.HostView<3>(nh2, NP, ne);
    for (size_t ke = 0; ke < ne; ++ke)
        for (int k = 0; k < NP; ++k)
            for (size_t ij = 0; ij < nh2; ++ij) {
                double ref = 0.0;
                for (int kk = 0; kk < NP; ++kk) ref += hD(k, kk) * hin(ij, kk, ke);
                err_flat = std::max(err_flat, std::abs(hf(ij, k, ke) - ref));
                err_gv = std::max(err_gv, std::abs(hg(ij, k, ke) - ref));
            }
    Check(err_flat < 1.0e-13, "sum-factorization kernel (flat) matches the host reference");
    Check(err_gv < 1.0e-13, "sum-factorization kernel (gang-vector) matches the host reference");
}

void TestParallelCount()
{
    const size_t n0 = 512, n1 = 37;
    DualArray<double> a(n0 * n1);
    const auto h = a.HostView<2>(n0, n1);
    for (size_t j = 0; j < n1; ++j)
        for (size_t i = 0; i < n0; ++i) h(i, j) = static_cast<double>(i + n0 * j);
    h(3, 0) = std::numeric_limits<double>::quiet_NaN();
    h(n0 - 1, n1 - 1) = -std::numeric_limits<double>::infinity();
    a.UpdateDevice();
    const auto d = a.DeviceView<2>(n0, n1);
    Check(ParallelCount(n0, n1, [=](size_t i, size_t j) { return d(i, j) < 100.0; }) == 100,
          "ParallelCount: the number of the nodes (-inf is less, NaN is not)");
    Check(ParallelCount(n0, n1, [=](size_t i, size_t j) { return !(d(i, j) >= 0.0 && d(i, j) <= 1.0e6); }) == 2,
          "ParallelCount: NaN and infinity are out of the range");
    Check(ParallelCount(n0, 0, [=](size_t, size_t) { return true; }) == 0, "ParallelCount: no index point");
}

//! b = the sums of the columns of a; the columns of a are then multiplied by their numbers of negative values.
//! The lambdas also hold pad (zeros).
template <typename Pad>
bool CheckParallelForWithSums(size_t n0, size_t n1, Pad pad)
{
    DualArray<double> a(n0 * n1), b(n0 * n1);
    const auto h = a.HostView<2>(n0, n1), hb = b.HostView<2>(n0, n1);
    // integers, so that the sums do not depend on the order
    const auto value = [](size_t i, size_t j) { return static_cast<double>((7 * i + 3 * j) % 11) - 2.0; };
    for (size_t j = 0; j < n1; ++j)
        for (size_t i = 0; i < n0; ++i) h(i, j) = value(i, j);
    a.UpdateDevice();
    const auto d = a.DeviceView<2>(n0, n1), db = b.DeviceView<2>(n0, n1);
    ParallelForWithSums(
        n0, n1,
        [=](size_t i, size_t j, double& s, double& c) {
            s = d(i, j) + pad.v[i % 2];
            if (d(i, j) < 0.0) c = 1.0;  // not set otherwise
        },
        [=](size_t i, size_t j, double s, double c) {
            db(i, j) = s;
            d(i, j) = c * d(i, j);
        });
    Fence();
    a.UpdateHost();
    b.UpdateHost();
    bool ok = true;
    for (size_t j = 0; j < n1; ++j) {
        double s = 0.0, c = 0.0;
        for (size_t i = 0; i < n0; ++i) {
            s += value(i, j);
            c += value(i, j) < 0.0 ? 1.0 : 0.0;
        }
        for (size_t i = 0; i < n0; ++i) ok = ok && hb(i, j) == s && h(i, j) == c * value(i, j);
    }
    return ok;
}

void TestParallelForWithSums()
{
    struct Small {
        double v[2] = {0.0, 0.0};
    };
    struct Large {  // does not fit in the slots of the launcher
        double v[1200] = {};
    };
    Check(CheckParallelForWithSums(1, 5, Small{}), "ParallelForWithSums (1 point in the sum)");
    Check(CheckParallelForWithSums(36, 1000, Small{}), "ParallelForWithSums (less points than the vector lanes)");
    Check(CheckParallelForWithSums(1331, 40, Small{}), "ParallelForWithSums (more points than the vector lanes)");
    Check(CheckParallelForWithSums(216, 50, Large{}), "ParallelForWithSums with large lambdas");
}

}  // namespace

int main()
{
    return RunTestMain("test_view_cpp", [] {
        TestViewTraits();
        TestViewLayoutLeft();
        TestViewLayoutRight();
        TestViewReshapeAndSlice();
        TestDualArrayBasic();
    TestDualArrayZeroFill();
        TestDualArrayAdopt();
        TestLaunchers();
        TestSumFactorizationKernel();
        TestParallelCount();
        TestParallelForWithSums();
    });
}
