/*
 * @par Description
 * Comparison with the Fortran version of the metrics of the terrain-following coordinate on
 * the cubed sphere (mesh::MeshTopography::SetVCoordinate with
 * data::MeshFieldCommCubedSphereDom3D), with a C++ main program, for 1, 6 and 24 processes:
 * zlev on the interior, and Gsqrt and GI3 with the received halo, for a mountain over a
 * corner of the panels and a random topography, which is discontinuous between the elements.
 *
 * Also without Fortran: for the mountain, GI3 of the two sides of each lateral face, which
 * has the components of the own panel on both sides, must agree up to the discretization
 * error, and that error must decrease with the resolution on the panel edges too.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_topography.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

extern "C" {
void felib_cmp_topo_f(int porder_h, int porder_v, int NeG, int NeGZ, double RPlanet, double zTop, int nlocal, int len2D,
                      int lenI, int lenA, const double* topo, double* zlev, double* Gsqrt, double* GI3, int* ok);
}

using namespace FElib;
using namespace FElib::test;
using std::size_t;

namespace {

constexpr double kZTop = 30.0e3;
constexpr int kPh = 3, kPv = 2, kNeGZ = 3;

enum class Topo { kMountain, kRandom };

struct Case {
    element::HexahedralElement elem{kPh, kPv, true};
    mesh::MeshCubedSphereDom3D mesh;
    mesh::MeshTopography topography;

    Case(Topo type, int NeG, int nprocs, int myrank)
        : mesh(NeG, NeG, kNeGZ, common::Const().RADIUS, 0.0, kZTop, elem, nprocs == 1 ? 6 : 1, nprocs, myrank),
          topography("topo", mesh.Mesh2D())
    {
        const double lonc = 0.25 * common::Const().PI, latc = std::atan(std::sqrt(0.5));  // a corner of the panels
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.Mesh2D().LocalMesh(n);
            const auto lon = lc.lon(), lat = lc.lat();
            const auto h = topography.Topo().Local(n).val();
            for (size_t ke = 0; ke < lon.extent(1); ++ke) {
                for (size_t p = 0; p < lon.extent(0); ++p) {
                    const double cosr = std::sin(latc) * std::sin(lat(p, ke)) +
                                        std::cos(latc) * std::cos(lat(p, ke)) * std::cos(lon(p, ke) - lonc);
                    const double i = static_cast<double>(p + lon.extent(0) * ke) + 1000.0 * lc.TileID();
                    h(p, ke) = type == Topo::kMountain ? 4000.0 * std::exp(4.0 * (cosr - 1.0))
                                                       : 2000.0 * (1.0 + std::sin(1.7 * i * i + 0.3));
                }
            }
        }
        data::MeshFieldCommCubedSphereDom2D comm2D(MPI_COMM_WORLD, 1, 0, 0, mesh.MeshCubedSphere2D());
        data::MeshFieldCommCubedSphereDom3D comm3D(MPI_COMM_WORLD, 2, 1, 0, mesh);
        topography.SetVCoordinate(mesh, mesh::meshutil_vcoord::kTerrainFollowingID, kZTop, comm3D, comm2D);
    }
};

double GlobalMax(double v)
{
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return v;
}

void Compare(const std::string& name, Topo type, int nprocs, int myrank)
{
    constexpr int kNeG = 4;
    const Case c(type, kNeG, nprocs, myrank);
    const int nlocal = c.mesh.LocalMeshNum();
    const auto& lc0 = c.mesh.LocalMesh(0);
    const size_t np = static_cast<size_t>(c.elem.Np()), lenI = np * static_cast<size_t>(lc0.Ne());
    const size_t lenA = np * static_cast<size_t>(lc0.NeA()), len2D = static_cast<size_t>(c.elem.Nfp_v() * lc0.Ne2D());
    const size_t len_halo = lenI + lc0.VMapB().extent(0);  // the interior and the received nodes
    const size_t nl = static_cast<size_t>(nlocal);
    std::vector<double> topo, zlev(lenI * nl), Gsqrt(lenA * nl), GI3(lenA * 2 * nl);
    for (int n = 0; n < nlocal; ++n) {
        const double* const h = c.topography.Topo().Local(n).val().data();
        topo.insert(topo.end(), h, h + len2D);
    }
    int ok = 0;
    felib_cmp_topo_f(kPh, kPv, kNeG, kNeGZ, common::Const().RADIUS, kZTop, nlocal, static_cast<int>(len2D),
                     static_cast<int>(lenI), static_cast<int>(lenA), topo.data(), zlev.data(), Gsqrt.data(), GI3.data(),
                     &ok);
    Check(ok == 1, name + ": Fortran version");

    // largest difference and |value|; NaN is kept
    const char* what[4] = {"zlev", "Gsqrt", "G13", "G23"};
    double d[4] = {}, a[4] = {};
    const auto cmp = [&](int k, const double* x, const double* y, size_t len) {
        for (size_t i = 0; i < len; ++i) {
            const double e = std::abs(x[i] - y[i]);
            d[k] = (e <= d[k]) ? d[k] : e;
            a[k] = std::max(a[k], std::abs(y[i]));
        }
    };
    for (int n = 0; n < nlocal; ++n) {
        const auto& lc = c.mesh.LocalMesh(n);
        const size_t m = static_cast<size_t>(n);
        cmp(0, lc.zlev().data(), &zlev[lenI * m], lenI);
        cmp(1, lc.Gsqrt().data(), &Gsqrt[lenA * m], len_halo);
        for (size_t i = 0; i < 2; ++i) {
            cmp(static_cast<int>(2 + i), lc.GI3().data() + lenA * i, &GI3[lenA * (i + 2 * m)], len_halo);
        }
    }
    for (int k = 0; k < 4; ++k) {
        const double dk = GlobalMax(d[k]), ak = GlobalMax(a[k]);
        if (myrank == 0) std::cout << "    " << name << ": " << what[k] << ": " << dk / ak << "\n";
        Check(ak > 0.0 && dk <= 1.0e-13 * ak, name + ": " + what[k]);
    }
}

//! The largest difference of GI3 between the two sides of the lateral faces, relative to the largest |GI3|, on
//! the panel edges [0] and on the other faces between the tiles or in them [1].
void Jump(int NeG, int nprocs, int myrank, double (&jump)[2])
{
    const Case c(Topo::kMountain, NeG, nprocs, myrank);
    const size_t np = static_cast<size_t>(c.elem.Np());
    double d[2] = {}, a = 0.0;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto& lc = c.mesh.LocalMesh(n);
        const auto GI3 = lc.GI3();
        const auto vm = lc.VMapM(), vp = lc.VMapP();
        const auto pos = lc.pos_en();
        const auto normal = lc.normal_fn();
        const double edge = 0.25 * common::Const().PI * (1.0 - 1.0e-10);
        for (size_t ke = 0; ke < vm.extent(1); ++ke) {
            for (size_t fp = 0; fp < vm.extent(0); ++fp) {
                if (normal(fp, ke, 2) != 0.0) continue;
                const size_t m = static_cast<size_t>(vm(fp, ke)), p = static_cast<size_t>(vp(fp, ke));
                const size_t dir = normal(fp, ke, 0) != 0.0 ? 0 : 1;
                const int k = std::abs(pos(m % np, m / np, dir)) > edge ? 0 : 1;
                for (size_t i = 0; i < 2; ++i) {
                    d[k] = std::max(d[k], std::abs(GI3(p % np, p / np, i) - GI3(m % np, m / np, i)));
                    a = std::max(a, std::abs(GI3(m % np, m / np, i)));
                }
            }
        }
    }
    for (int k = 0; k < 2; ++k) jump[k] = GlobalMax(d[k]) / GlobalMax(a);
}

void RunAll()
{
    int nprocs = 1, myrank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    const std::string tag = std::to_string(nprocs) + " processes, ";
    Compare(tag + "mountain", Topo::kMountain, nprocs, myrank);
    Compare(tag + "random", Topo::kRandom, nprocs, myrank);

    double coarse[2], fine[2];
    Jump(8, nprocs, myrank, coarse);
    Jump(16, nprocs, myrank, fine);
    const char* where[2] = {"panel edges", "other faces"};
    for (int k = 0; k < 2; ++k) {
        if (myrank == 0) std::cout << "    jump on the " << where[k] << ": " << coarse[k] << " -> " << fine[k] << "\n";
        Check(fine[k] < 0.25 * coarse[k] && coarse[k] < 0.05,
              tag + "GI3 of the two sides agrees on the " + where[k] + ", and converges");
    }
}

}  // namespace

int main()
{
    common::ScaleSetup("compare_topography_cubedsphere");
    common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_topography_cubedsphere", [] {
        RunAll();
        int total = 0;
        MPI_Allreduce(&g_failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        g_failures = total;
    });
    common::ScaleFinalize();
    return ret;
}
