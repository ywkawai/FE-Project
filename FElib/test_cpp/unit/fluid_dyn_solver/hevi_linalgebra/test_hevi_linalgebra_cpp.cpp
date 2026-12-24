/*
 * @par Description
 * Unit test of scale_atm_dyn_dgm_hevi_linalgebra.hpp: the solutions of random block
 * tridiagonal systems (uv and var3) of kVL columns by the host version (*Lanes) and the
 * version for one column (*Column; on the device with OpenACC) are compared with the
 * solution of the whole system of each column by LAPACK (common::SolveLinEq), and the
 * solutions with the stored factors with those of the first call. The rows of the diagonal
 * blocks are permuted in some columns, so that the pivot rows differ among the lanes.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_linalgebra.hpp"
#include "cpp_test_harness.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hevi_linalgebra.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

using namespace FElib::test;
namespace hevi = FElib::fluid_dyn_solver::hevi;
using FElib::utility::DualArray;
using FElib::utility::HostView;
using Real = double;
using std::size_t;

namespace {

constexpr size_t kVL = 16;

struct Random {
    unsigned s;
    Real operator()()  // [-1, 1)
    {
        s = s * 1664525u + 1013904223u;
        return 2.0 * static_cast<Real>(s >> 8) / static_cast<Real>(1u << 24) - 1.0;
    }
};

DualArray<Real> Copy(const std::vector<Real>& v)
{
    DualArray<Real> a(v.size());
    std::copy(v.begin(), v.end(), a.HostData());
    a.UpdateDevice();
    return a;
}

Real MaxDiff(const Real* a, const std::vector<Real>& b)
{
    Real d = 0.0, m = 0.0;
    for (size_t i = 0; i < b.size(); ++i) {
        d = std::max(d, std::abs(a[i] - b[i]));
        m = std::max(m, std::abs(b[i]));
    }
    return d / m;
}

void Report(const std::string& what, Real d, Real tol)
{
    std::ostringstream s;
    s << what << ": " << d;
    Check(d <= tol, s.str());
}

//! The solution of the dense system of size n of each column; mat(c, i, j) and rhs(c, i, r).
template <typename Mat, typename Rhs>
std::vector<Real> SolveDense(size_t n, size_t nrhs, Mat mat, Rhs rhs)
{
    std::vector<Real> x(kVL * n * nrhs), A(n * n), B(n * nrhs), X(n * nrhs);
    for (size_t c = 0; c < kVL; ++c) {
        for (size_t j = 0; j < n; ++j)
            for (size_t i = 0; i < n; ++i) A[i + n * j] = mat(c, i, j);
        for (size_t r = 0; r < nrhs; ++r)
            for (size_t i = 0; i < n; ++i) B[i + n * r] = rhs(c, i, r);
        FElib::common::linalgebra::SolveLinEq(HostView<const Real, 2>(A.data(), n, n),
                                              HostView<const Real, 2>(B.data(), n, nrhs),
                                              HostView<Real, 2>(X.data(), n, nrhs));
        for (size_t i = 0; i < n * nrhs; ++i) x[c + kVL * i] = X[i];
    }
    return x;
}

template <size_t Nv>
void TestUv(size_t nez)
{
    const std::string name = "uv Nv=" + std::to_string(Nv) + " NeZ=" + std::to_string(nez);
    Random rnd{static_cast<unsigned>(7 * Nv + nez)};
    std::vector<Real> D(kVL * Nv * 2 * nez), L(kVL * Nv * nez), G(L.size()), b(kVL * Nv * 2 * nez), b2(b.size());
    for (auto& v : D) v = 0.6 * rnd();
    for (auto& v : L) v = 0.6 * rnd();
    for (auto& v : G) v = 0.6 * rnd();
    for (auto& v : b) v = rnd();
    for (auto& v : b2) v = rnd();
    std::fill(G.end() - static_cast<std::ptrdiff_t>(kVL * Nv), G.end(), 0.0);

    const auto mat = [&](size_t c, size_t i, size_t j) {
        const size_t ki = i % Nv, zi = i / Nv, kj = j % Nv, zj = j / Nv;
        Real a = i == j ? 1.0 : 0.0;
        if (zi == zj && kj == 0) a += D[c + kVL * (ki + Nv * 2 * zi)];
        if (zi == zj && kj == Nv - 1) a += D[c + kVL * (ki + Nv * (1 + 2 * zi))];
        if (zi == zj + 1 && kj == Nv - 1) a += L[c + kVL * (ki + Nv * zi)];
        if (zi + 1 == zj && kj == 0) a += G[c + kVL * (ki + Nv * zi)];
        return a;
    };
    const auto reference = [&](const std::vector<Real>& rhs) {
        const auto x = SolveDense(Nv * nez, 2, mat, [&](size_t c, size_t i, size_t r) {
            return rhs[c + kVL * (i % Nv + Nv * (r + 2 * (i / Nv)))];
        });
        std::vector<Real> y(rhs.size());
        for (size_t c = 0; c < kVL; ++c)
            for (size_t r = 0; r < 2; ++r)
                for (size_t i = 0; i < Nv * nez; ++i)
                    y[c + kVL * (i % Nv + Nv * (r + 2 * (i / Nv)))] = x[c + kVL * (i + Nv * nez * r)];
        return y;
    };
    const auto x1 = reference(b), x2 = reference(b2);
    {
        auto d = D, g = G, y = b, y2 = b2, y3 = b;
        hevi::SolveUvLanes<kVL, Nv>(y.data(), d.data(), L.data(), g.data(), nez, true);
        Report(name + " lanes", MaxDiff(y.data(), x1), 1.0e-11);
        hevi::SolveUvLanes<kVL, Nv>(y2.data(), d.data(), L.data(), g.data(), nez, false);
        Report(name + " lanes, stored factors", MaxDiff(y2.data(), x2), 1.0e-11);
        hevi::SolveUvLanes<kVL, Nv>(y3.data(), d.data(), L.data(), g.data(), nez, false);
        Check(y3 == y, name + " lanes: the same bits with the stored factors");
    }
    {
        auto d = Copy(D), l = Copy(L), g = Copy(G), y = Copy(b), y2 = Copy(b2);
        Real *pd = d.DeviceData(), *pl = l.DeviceData(), *pg = g.DeviceData();
        Real *py = y.DeviceData(), *py2 = y2.DeviceData();
        FElib::utility::ParallelFor(kVL, [=](size_t c) {
            hevi::SolveUvColumn<Nv>(py + c, pd + c, pl + c, pg + c, kVL, nez, true);
        });
        FElib::utility::ParallelFor(kVL, [=](size_t c) {
            hevi::SolveUvColumn<Nv>(py2 + c, pd + c, pl + c, pg + c, kVL, nez, false);
        });
        FElib::utility::Fence();
        y.UpdateHost();
        y2.UpdateHost();
        Report(name + " column", MaxDiff(y.HostData(), x1), 1.0e-11);
        Report(name + " column, stored factors", MaxDiff(y2.HostData(), x2), 1.0e-11);
    }
}

template <size_t Nv>
void TestVar3(size_t nez)
{
    constexpr size_t N = 3 * Nv;
    const std::string name = "var3 Nv=" + std::to_string(Nv) + " NeZ=" + std::to_string(nez);
    Random rnd{static_cast<unsigned>(13 * Nv + nez)};
    std::vector<Real> A(kVL * N * N * nez), L(kVL * N * 3 * nez), G(L.size()), b(kVL * N * nez), b2(b.size());
    for (auto& v : A) v = rnd();
    for (auto& v : L) v = 0.5 * rnd();
    for (auto& v : G) v = 0.5 * rnd();
    for (auto& v : b) v = rnd();
    for (auto& v : b2) v = rnd();
    std::fill(G.end() - static_cast<std::ptrdiff_t>(kVL * N * 3), G.end(), 0.0);
    // Large elements on the diagonal, whose rows are shifted by the lane number in the odd
    // layers: the pivot rows are common to the lanes in the even layers, and not in the odd ones.
    for (size_t z = 0; z < nez; ++z)
        for (size_t j = 0; j < N; ++j)
            for (size_t c = 0; c < kVL; ++c) {
                const size_t i = z % 2 == 0 ? j : (j + c) % N;
                A[c + kVL * (i + N * (j + N * z))] += 2.0 * static_cast<Real>(N);
            }

    const auto mat = [&](size_t c, size_t i, size_t j) {
        const size_t ri = i % N, zi = i / N, rj = j % N, zj = j / N;
        if (zi == zj) return A[c + kVL * (ri + N * (rj + N * zi))];
        if (zi == zj + 1 && rj >= N - 3) return L[c + kVL * (ri + N * (rj - (N - 3) + 3 * zi))];
        if (zi + 1 == zj && rj < 3) return G[c + kVL * (ri + N * (rj + 3 * zi))];
        return 0.0;
    };
    const auto reference = [&](const std::vector<Real>& rhs) {
        return SolveDense(N * nez, 1, mat, [&](size_t c, size_t i, size_t) { return rhs[c + kVL * i]; });
    };
    const auto x1 = reference(b), x2 = reference(b2);
    {
        auto a = A, g = G, y = b, y2 = b2, y3 = b;
        std::vector<int> ip(kVL * N * nez);
        const auto none = [](size_t) {};
        constexpr size_t kStride = kVL * N * N;
        hevi::SolveVar3Lanes<kVL, Nv>(y.data(), a.data(), ip.data(), L.data(), g.data(), nez, true, kStride, none);
        Report(name + " lanes", MaxDiff(y.data(), x1), 1.0e-11);
        hevi::SolveVar3Lanes<kVL, Nv>(y2.data(), a.data(), ip.data(), L.data(), g.data(), nez, false, kStride, none);
        Report(name + " lanes, stored factors", MaxDiff(y2.data(), x2), 1.0e-11);
        hevi::SolveVar3Lanes<kVL, Nv>(y3.data(), a.data(), ip.data(), L.data(), g.data(), nez, false, kStride, none);
        Check(y3 == y, name + " lanes: the same bits with the stored factors");

        // One block of A only, set layer by layer
        auto g4 = G, y4 = b;
        std::vector<Real> a4(kStride);
        const auto build = [&](size_t z) {
            std::copy(A.begin() + static_cast<std::ptrdiff_t>(kStride * z),
                      A.begin() + static_cast<std::ptrdiff_t>(kStride * (z + 1)), a4.begin());
        };
        hevi::SolveVar3Lanes<kVL, Nv>(y4.data(), a4.data(), ip.data(), L.data(), g4.data(), nez, true, 0, build);
        Check(y4 == y, name + " lanes: the same bits with one block of A");
    }
    {
        auto a = Copy(A), l = Copy(L), g = Copy(G), y = Copy(b), y2 = Copy(b2);
        DualArray<int> ip(kVL * N * nez);
        Real *pa = a.DeviceData(), *pl = l.DeviceData(), *pg = g.DeviceData();
        Real *py = y.DeviceData(), *py2 = y2.DeviceData();
        int* pi = ip.DeviceData();
        FElib::utility::ParallelFor(kVL, [=](size_t c) {
            hevi::SolveVar3Column<Nv>(py + c, pa + c, pi + c, pl + c, pg + c, kVL, nez, true);
        });
        FElib::utility::ParallelFor(kVL, [=](size_t c) {
            hevi::SolveVar3Column<Nv>(py2 + c, pa + c, pi + c, pl + c, pg + c, kVL, nez, false);
        });
        FElib::utility::Fence();
        y.UpdateHost();
        y2.UpdateHost();
        Report(name + " column", MaxDiff(y.HostData(), x1), 1.0e-11);
        Report(name + " column, stored factors", MaxDiff(y2.HostData(), x2), 1.0e-11);
    }
}

template <size_t Nv>
void TestNv()
{
    for (const size_t nez : {size_t{1}, size_t{2}, size_t{5}}) {
        TestUv<Nv>(nez);
        TestVar3<Nv>(nez);
    }
}

}  // namespace

int main()
{
    return RunTestMain("test_hevi_linalgebra", [] {
        TestNv<2>();
        TestNv<3>();
        TestNv<4>();
        TestNv<8>();
        TestNv<12>();
    });
}
