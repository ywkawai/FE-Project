/*
 * @par Description
 * Comparison with the Fortran version of the halo exchange on the cubed sphere
 * (data::MeshFieldCommCubedSphereDom2D, data::MeshFieldCommCubedSphereDom3D), with a
 * C++ main program, for 1, 6 and 24 processes. The values of the interior differ from
 * node to node, so that a node taken from another place is detected.
 *
 * The scalars must be bit-identical. The vectors and tensors are converted with one
 * matrix in C++ and in two steps in Fortran: the tolerance is relative to the largest
 * |value|. The tensors are compared with and without vector fields.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_quadrilateral.hpp"

extern "C" {
void felib_cmp_cscomm_f_2d(int porder, int NeG, double RPlanet, int nlocal, int ns, int nv, int nt, int halo, int len,
                           double* q, double* u, int* ok);
void felib_cmp_cscomm_f_3d(int porder_h, int porder_v, int NeG, int NeGZ, double RPlanet, int nlocal, int ns, int nv,
                           int nt, int halo, int len, double* q, double* u, int* ok);
}

using namespace FElib;
using namespace FElib::test;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-14;

struct Counts {
    int ns, nv, nt;
};

//! fortran(len, q, u, ok) runs the Fortran version.
template <typename FieldT, typename MeshT, typename CommT, typename Fortran>
void Compare(const std::string& name, const MeshT& mesh, CommT& comm, Counts c, int myrank, Fortran&& fortran)
{
    const int nvar = c.ns + 2 * c.nv + 4 * c.nt, nlocal = mesh.LocalMeshNum();
    const size_t halo0 = static_cast<size_t>(mesh.LocalMesh(0).RefElem().Np()) * mesh.LocalMesh(0).Ne();
    const size_t len = static_cast<size_t>(mesh.LocalMesh(0).RefElem().Np()) * mesh.LocalMesh(0).NeA();
    std::vector<double> q(len * nlocal * nvar, 0.0), u(len * nlocal * 2, 0.0);
    std::vector<std::unique_ptr<FieldT>> f, uc;
    std::vector<const data::MeshFieldBase*> in;
    std::vector<data::MeshFieldBase*> out;
    for (int v = 0; v < 2; ++v) uc.push_back(std::make_unique<FieldT>("u", "1", mesh));
    for (int v = 0; v < nvar; ++v) {
        f.push_back(std::make_unique<FieldT>("q", "1", mesh));
        for (int n = 0; n < nlocal; ++n) {
            double* const val = f.back()->Local(n).val().data();
            for (size_t i = 0; i < halo0; ++i) {
                val[i] = 1.5 + std::sin(1.3 * i + 7.1 * (n + nlocal * myrank) + 2.3 * v);
                q[i + len * (n + nlocal * v)] = val[i];
            }
        }
        f.back()->UpdateDevice();
        in.push_back(f.back().get());
        out.push_back(f.back().get());
    }
    comm.Put(in, 0);
    comm.Exchange();
    comm.Get(out, 0);
    if (c.nv > 0) comm.SetCovariantHalo(*f[c.ns], *f[c.ns + 1], *uc[0], *uc[1]);
    for (auto& x : f) x->UpdateHost();
    for (auto& x : uc) x->UpdateHost();

    int ok = 0;
    fortran(static_cast<int>(len), q.data(), u.data(), &ok);
    Check(ok == 1, name + ": Fortran version");

    // largest difference and |value| over the halo; NaN is kept
    double d[4] = {0.0, 0.0, 0.0, 0.0}, a[4] = {0.0, 0.0, 0.0, 0.0};
    const auto cmp = [&](int k, const double* x, const double* y) {
        for (size_t i = halo0; i < len; ++i) {
            const double e = std::abs(x[i] - y[i]);
            d[k] = (e <= d[k]) ? d[k] : e;
            a[k] = std::max(a[k], std::abs(y[i]));
        }
    };
    for (int n = 0; n < nlocal; ++n) {
        for (int v = 0; v < nvar; ++v) {
            cmp(v < c.ns ? 0 : (v < c.ns + 2 * c.nv ? 1 : 2), f[v]->Local(n).val().data(), &q[len * (n + nlocal * v)]);
        }
        if (c.nv == 0) continue;
        for (int v = 0; v < 2; ++v) cmp(3, uc[v]->Local(n).val().data(), &u[len * (n + nlocal * v)]);
    }
    MPI_Allreduce(MPI_IN_PLACE, d, 4, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, a, 4, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    const char* what[4] = {"scalars", "vectors", "tensors", "covariant components"};
    const bool used[4] = {c.ns > 0, c.nv > 0, c.nt > 0, c.nv > 0};
    for (int k = 0; k < 4; ++k) {
        if (!used[k]) continue;
        if (myrank == 0) std::cout << "    " << name << ": " << what[k] << ": " << d[k] / a[k] << "\n";
        Check(a[k] > 0.0 && d[k] <= (k == 0 ? 0.0 : kTol * a[k]), name + ": " + what[k]);
    }
}

void RunAll()
{
    int nprocs = 1, myrank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    const double R = common::Const().RADIUS;
    const int nlocal = nprocs == 1 ? 6 : 1;
    const element::QuadrilateralElement e2(3, true);
    const element::HexahedralElement e3(3, 2, true);
    const mesh::MeshCubedSphereDom2D m2(4, 4, R, e2, nlocal, nprocs, myrank);
    const mesh::MeshCubedSphereDom3D m3(4, 4, 3, R, 0.0, 1.0, e3, nlocal, nprocs, myrank);
    struct Case {
        int halo;
        Counts c;
    };
    for (const Case& cs : {Case{1, {2, 2, 2}}, Case{1, {1, 0, 2}}, Case{3, {3, 0, 0}}}) {
        const int halo = cs.halo;
        const Counts c = cs.c;
        const std::string tag = std::to_string(nprocs) + " processes, halo " + std::to_string(halo) + ", " +
                                std::to_string(c.nv) + " vectors";
        data::MeshFieldCommCubedSphereDom2D comm2(MPI_COMM_WORLD, c.ns, c.nv, c.nt, m2, halo);
        Compare<data::MeshField2D>("2D, " + tag, m2, comm2, c, myrank, [&](int len, double* q, double* u, int* ok) {
            felib_cmp_cscomm_f_2d(3, 4, R, nlocal, c.ns, c.nv, c.nt, halo, len, q, u, ok);
        });
        data::MeshFieldCommCubedSphereDom3D comm3(MPI_COMM_WORLD, c.ns, c.nv, c.nt, m3, halo);
        Compare<data::MeshField3D>("3D, " + tag, m3, comm3, c, myrank, [&](int len, double* q, double* u, int* ok) {
            felib_cmp_cscomm_f_3d(3, 2, 4, 3, R, nlocal, c.ns, c.nv, c.nt, halo, len, q, u, ok);
        });
    }
}

}  // namespace

int main()
{
    common::ScaleSetup("compare_meshfieldcomm_cubedsphere");
    common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_meshfieldcomm_cubedsphere", [] {
        RunAll();
        int total = 0;
        MPI_Allreduce(&g_failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        g_failures = total;
    });
    common::ScaleFinalize();
    return ret;
}
