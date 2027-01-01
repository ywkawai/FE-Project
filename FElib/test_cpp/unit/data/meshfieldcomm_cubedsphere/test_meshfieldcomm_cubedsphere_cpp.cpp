/*
 * @par Description
 * Unit test of the halo exchange on the cubed sphere (MeshFieldCommCubedSphereDom2D,
 * MeshFieldCommCubedSphereDom3D). Run with one MPI process and with several
 * (TEST_MPI_NPROCS in the Makefile), with 6 and 24 tiles.
 *
 * The fields are smooth functions of the Cartesian position on the sphere: scalars,
 * tangential vectors (two rotations of the sphere) and the tensor product of both,
 * the components of which on each panel are computed with Cart2CSVec. After the
 * exchange, the halo must hold the components on the own panel at the halo nodes,
 * whichever panel they come from.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "utility/device.hpp"

using namespace FElib::test;
using FElib::common::CubedSphereCoordCnv;
using FElib::common::Vec2;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::data::MeshFieldBase;
using FElib::data::MeshFieldCommCubedSphereBase;
using FElib::data::MeshFieldCommCubedSphereDom2D;
using FElib::data::MeshFieldCommCubedSphereDom3D;
using FElib::element::HexahedralElement;
using FElib::element::QuadrilateralElement;
using FElib::mesh::LocalMeshBase;
using FElib::mesh::MeshCubedSphereDom2D;
using FElib::mesh::MeshCubedSphereDom3D;
using Real = double;
using std::size_t;

namespace {

const Real R = FElib::common::Const().RADIUS;

//! Coordinates of a node: on a panel, and the height.
struct Node {
    int panel;
    Real alpha, beta, z;
};

//! Values of all the slots at a node, for ns scalars, nv vectors and nt tensors.
std::vector<Real> Values(const Node& x, int ns, int nv, int nt)
{
    const CubedSphereCoordCnv cnv(x.panel);
    const auto c = cnv.CS2CartPos(x.alpha, x.beta, 1.0);
    const Real p[3] = {c.v1 / R, c.v2 / R, c.v3 / R};
    std::vector<Real> q;
    for (int s = 0; s < ns; ++s) q.push_back(s < 3 ? p[s] + x.z : std::sin(p[0] + s) * std::cos(2.0 * p[1]) + p[2]);
    // vector i: the rotation about the axis w (times 1 + z)
    const auto vec = [&](int i) {
        const Real w[3] = {R * (0.3 + i), R * (1.0 - 0.4 * i), R * (0.7 * i - 0.5)}, f = 1.0 + x.z;
        return cnv.Cart2CSVec(x.alpha, x.beta, 1.0,
                              {f * (w[1] * p[2] - w[2] * p[1]), f * (w[2] * p[0] - w[0] * p[2]), f * (w[0] * p[1] - w[1] * p[0])});
    };
    for (int i = 0; i < nv; ++i) {
        q.push_back(vec(i).v1);
        q.push_back(vec(i).v2);
    }
    for (int i = 0; i < nt; ++i) {
        const Vec2 a = vec(i), b = vec(i + 1);
        for (Real t : {a.v1 * b.v1, a.v2 * b.v1, a.v1 * b.v2, a.v2 * b.v2}) q.push_back(t);
    }
    return q;
}

Node GetNode(const LocalMeshBase& lc, size_t node, int ndim)
{
    const auto pos = lc.pos_en();
    const size_t p = node % pos.extent(0), ke = node / pos.extent(0);
    return {lc.PanelID(), pos(p, ke, 0), pos(p, ke, 1), ndim == 3 ? pos(p, ke, 2) : 0.0};
}

//! The node of row h beyond lateral face f, in front of the own node x of row h: as far
//! beyond the edge as x is inside it, in the coordinates of the panel where it is.
Node Beyond(Node x, const LocalMeshBase& lc, int f, int s_panel, int s_face, bool reversed, Real lo, Real hi)
{
    Real& n = (f % 2 == 0) ? x.beta : x.alpha;
    const Real edge = (f == 0 || f == 3) ? lo : hi, d = std::abs(n - edge);
    n = (f == 0 || f == 3) ? edge - d : edge + d;
    if (s_panel == lc.PanelID()) return x;
    const Real q = 0.25 * FElib::common::Const().PI, along = (f % 2 == 0) ? x.alpha : x.beta, t = reversed ? -along : along;
    switch (s_face) {
    case 0: return {s_panel, t, -q + d, x.z};
    case 1: return {s_panel, q - d, t, x.z};
    case 2: return {s_panel, t, q - d, x.z};
    default: return {s_panel, -q + d, t, x.z};
    }
}

struct Counts {
    int ns, nv, nt;
    int Total() const { return ns + 2 * nv + 4 * nt; }
};

template <typename FieldT, typename MeshT>
void CheckExchange(const std::string& name, const MeshT& mesh, MeshFieldCommCubedSphereBase& comm, Counts c,
                   int ndim, bool split_get)
{
    std::vector<std::unique_ptr<FieldT>> f, u;
    for (int v = 0; v < c.Total(); ++v) f.push_back(std::make_unique<FieldT>("q" + std::to_string(v), "1", mesh));
    for (int v = 0; v < 2 * c.nv; ++v) u.push_back(std::make_unique<FieldT>("u" + std::to_string(v), "1", mesh));
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const LocalMeshBase& lc = mesh.LocalMesh(n);
        const size_t np = lc.RefElem().Np();
        for (size_t i = 0; i < np * lc.NeA(); ++i) {
            std::vector<Real> q(f.size(), -999.0);
            if (i < np * lc.Ne()) q = Values(GetNode(lc, i, ndim), c.ns, c.nv, c.nt);
            for (size_t v = 0; v < f.size(); ++v) f[v]->Local(n).val().data()[i] = q[v];
        }
    }
    for (auto& x : f) {
        x->UpdateDevice();
        if (!FElib::utility::kHasDevice) continue;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {  // Put and Get must use the device arrays
            const auto val = x->Local(n).val();
            std::fill_n(val.data(), val.extent(0) * val.extent(1), 12345.0);
        }
    }

    std::vector<const MeshFieldBase*> in;
    std::vector<MeshFieldBase*> out;
    for (auto& x : f) in.push_back(x.get()), out.push_back(x.get());
    comm.Put(in, 0);
    comm.Exchange();
    if (split_get) {  // in two calls, which separate the components of a vector
        const auto mid = out.begin() + c.ns + 1;
        comm.Get(std::vector<MeshFieldBase*>(out.begin(), mid), 0);
        comm.Put(in, 0);
        comm.Exchange();
        comm.Get(std::vector<MeshFieldBase*>(mid, out.end()), c.ns + 1);
    } else {
        comm.Get(out, 0);
    }
    for (int i = 0; i < c.nv; ++i) {
        const size_t v = static_cast<size_t>(2 * i), s = static_cast<size_t>(c.ns) + v;
        comm.SetCovariantHalo(*f[s], *f[s + 1], *u[v], *u[v + 1]);
    }
    for (auto& x : f) x->UpdateHost();
    for (auto& x : u) x->UpdateHost();

    Real err[3] = {0.0, 0.0, 0.0}, err_u = 0.0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const LocalMeshBase& lc = mesh.LocalMesh(n);
        const size_t np = lc.RefElem().Np(), halo0 = np * lc.Ne();
        size_t b = 0;
        for (int fc = 0; fc < comm.NfacesComm(); ++fc) {
            const auto& face = comm.Face(fc, n);
            const bool lateral = fc < 4;
            const auto& m = mesh.LocalMesh(n);
            const Real lo = (fc % 2 == 0) ? m.ymin() : m.xmin(), hi = (fc % 2 == 0) ? m.ymax() : m.xmax();
            for (int i = 0; i < face.Nnode; ++i, ++b) {
                const size_t node = comm.UseVMapWide() ? comm.VMapB2()[b] : lc.VMapB()(b);
                const Node own = GetNode(lc, node, ndim);
                Node x = own;
                if (lateral) x = Beyond(own, lc, fc, face.s_panelID, face.s_faceID, face.reversed, lo, hi);
                // vectors and tensors: the components on the own panel (halo = 1: the same point)
                const auto qs = Values(x, c.ns, 0, 0), q = Values(own, c.ns, c.nv, c.nt);
                for (int v = 0; v < c.Total(); ++v) {
                    const int k = v < c.ns ? 0 : (v < c.ns + 2 * c.nv ? 1 : 2);
                    const Real ref = k == 0 ? qs[v] : q[v];
                    err[k] = std::max(err[k], std::abs(f[v]->Local(n).val().data()[halo0 + b] - ref));
                }
                if (c.nv == 0) continue;
                const auto g = FElib::common::CubedSphereGetMetric(own.alpha, own.beta, R);
                for (int v = 0; v < 2 * c.nv; ++v) {
                    const int s = c.ns + v / 2 * 2, a = v % 2;
                    const Real ref = g.G_ij[a][0] * q[s] + g.G_ij[a][1] * q[s + 1];
                    err_u = std::max(err_u, std::abs(u[v]->Local(n).val().data()[halo0 + b] - ref) / (R * R));
                }
            }
        }
    }
    Check(err[0] < 1e-13, name + ": scalars");
    if (c.nv > 0) Check(err[1] < 1e-13, name + ": vectors");
    if (c.nt > 0) Check(err[2] < 1e-13, name + ": tensors");
    if (c.nv > 0) Check(err_u < 1e-13, name + ": covariant components");
}

struct World {
    MPI_Comm comm;
    int nprocs, myrank;
};

std::vector<World> Worlds()
{
    int size = 0, rank = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::vector<World> w;
    if (size == 1) w.push_back({MPI_COMM_SELF, 1, 0});
    if (size > 1) w.push_back({MPI_COMM_WORLD, size, rank});
    return w;
}

std::vector<bool> GPUAwareModes()
{
    if (FElib::utility::kHasDevice) return {false, true};
    return {false};
}

template <typename CommT, typename FieldT, typename MeshT>
void Run(const std::string& tag, const World& w, const MeshT& mesh, int ndim)
{
    for (const bool ga : GPUAwareModes()) {
        const std::string g = ga ? " gpu-aware" : "";
        {
            const Counts c{2, 2, 1};
            CommT comm(w.comm, c.ns, c.nv, c.nt, mesh);
            comm.SetGPUAwareMPI(ga);
            CheckExchange<FieldT>(tag + g, mesh, comm, c, ndim, false);
            comm.PreparePC();
            CheckExchange<FieldT>(tag + " persistent" + g, mesh, comm, c, ndim, true);
        }
        {  // more slots than one kernel unpacks (16), the vector at slots 15 and 16
            const Counts c{15, 1, 1};
            CommT comm(w.comm, c.ns, c.nv, c.nt, mesh);
            comm.SetGPUAwareMPI(ga);
            CheckExchange<FieldT>(tag + " 21 slots" + g, mesh, comm, c, ndim, false);
        }
        for (int halo : {1, 3}) {
            const Counts c{4, 0, 0};
            CommT comm(w.comm, c.ns, c.nv, c.nt, mesh, halo);
            comm.SetGPUAwareMPI(ga);
            CheckExchange<FieldT>(tag + " scalars, halo " + std::to_string(halo) + g, mesh, comm, c, ndim, false);
        }
    }
}

void Test2D3D()
{
    const QuadrilateralElement e2(3, true);
    const HexahedralElement e3(3, 2, true);
    for (const World& w : Worlds()) {
        for (const int ntile : {6, 24}) {
            if (ntile % w.nprocs != 0) continue;
            const std::string tag = std::to_string(w.nprocs) + " processes, " + std::to_string(ntile) + " tiles";
            const MeshCubedSphereDom2D m2(4, 4, R, e2, ntile / w.nprocs, w.nprocs, w.myrank);
            Run<MeshFieldCommCubedSphereDom2D, MeshField2D>("2D " + tag, w, m2, 2);
            const MeshCubedSphereDom3D m3(4, 4, 2, R, 0.0, 1.0, e3, ntile / w.nprocs, w.nprocs, w.myrank);
            Run<MeshFieldCommCubedSphereDom3D, MeshField3D>("3D " + tag, w, m3, 3);
        }
    }
}

void TestErrors()
{
    const QuadrilateralElement e2(2, true);
    const HexahedralElement e3(2, 2, true);
    const MeshCubedSphereDom2D m2(2, 2, R, e2, 6, 1, 0), other(2, 2, R, e2, 6, 1, 0);
    const MeshCubedSphereDom3D m3(2, 2, 2, R, 0.0, 1.0, e3, 6, 1, 0);
    CheckThrows([&] { MeshFieldCommCubedSphereDom2D(MPI_COMM_SELF, 0, 1, 0, m2, 2); }, "2D: vector with halo 2");
    CheckThrows([&] { MeshFieldCommCubedSphereDom2D(MPI_COMM_SELF, 0, 0, 1, m2, 2); }, "2D: tensor with halo 2");
    CheckThrows([&] { MeshFieldCommCubedSphereDom3D(MPI_COMM_SELF, 0, 1, 0, m3, 2); }, "3D: vector with halo 2");
    CheckThrows([&] { MeshFieldCommCubedSphereDom3D(MPI_COMM_SELF, 0, 0, 1, m3, 2); }, "3D: tensor with halo 2");
    CheckThrows([&] { MeshFieldCommCubedSphereDom2D(MPI_COMM_SELF, 1, 0, 0, m2, 0); }, "2D: halo 0");
    CheckThrows([&] { MeshFieldCommCubedSphereDom2D(MPI_COMM_SELF, 1, 0, 0, m2, 4); }, "2D: halo > Nfp");
    CheckThrows([&] { MeshFieldCommCubedSphereDom3D(MPI_COMM_SELF, 1, 0, 0, m3, 1, 2); }, "3D: halo_v 2");
    MeshField2D a("a", "1", m2), b("b", "1", m2), c("c", "1", m2), d("d", "1", other);
    const MeshFieldCommCubedSphereDom2D scalar(MPI_COMM_SELF, 1, 0, 0, m2), vec(MPI_COMM_SELF, 0, 1, 0, m2);
    CheckThrows([&] { scalar.SetCovariantHalo(a, b, a, b); }, "SetCovariantHalo without vector fields");
    CheckThrows([&] { vec.SetCovariantHalo(a, b, c, d); }, "SetCovariantHalo for a field on another mesh");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_meshfieldcomm_cubedsphere_cpp", argc, argv, [] {
        Test2D3D();
        TestErrors();
    });
}
