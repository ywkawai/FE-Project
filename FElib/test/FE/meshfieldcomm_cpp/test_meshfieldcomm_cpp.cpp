/*
 * @par Description
 * Unit test of the halo exchange of mesh fields (MeshFieldComm1D,
 * MeshFieldCommRectDom2D, MeshFieldCommCubeDom3D). Run with one MPI process
 * and with several (TEST_MPI_NPROCS in the Makefile): every test builds a
 * mesh over MPI_COMM_WORLD and one over MPI_COMM_SELF, both with two local
 * meshes per process, so the remote (MPI) and the local (copy) paths are both
 * exercised.
 *
 * The fields are filled on the host and copied to the device (Put and Get work
 * on the device arrays); with OpenACC, the exchange is run both through host
 * copies of the buffers and with GPU-aware MPI.
 *
 * Two checks of the halo after an exchange:
 *  - Geometric (halo = 1): through VMapP, the halo node of each boundary face
 *    node holds a periodic function of the position of that face node.
 *  - Reference (any halo): the meshes of every rank are generated locally
 *    (mesh generation does no MPI), and the halo must hold, slot by slot, the
 *    values at the nodes that the neighbor tile sends.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_1d.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"
#include "mesh/scale_mesh_rectdom2d.hpp"
#include "utility/device.hpp"

using namespace FElib::test;
using FElib::data::LocalMeshFieldType;
using FElib::data::MeshFieldBase;
using FElib::data::MeshFieldCommBase;
using FElib::element::HexahedralElement;
using FElib::element::LineElement;
using FElib::element::QuadrilateralElement;
using FElib::mesh::LocalMeshBase;
using FElib::mesh::MeshBase;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshLineDom1D;
using FElib::mesh::MeshRectDom2D;
using Real = double;

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Box {
    Real lo[3] = {0, 0, 0}, hi[3] = {1, 1, 1};
};

//! Position of node `node` (flat index into (Np, Ne)) of a local mesh.
void NodePos(const LocalMeshBase& lc, int node, int ndim, Real x[3])
{
    const auto pos = lc.pos_en();
    const std::size_t np = pos.extent(0), ne = pos.extent(1);
    for (int d = 0; d < 3; ++d) {
        x[d] = d < ndim ? pos(static_cast<std::size_t>(node) % np, static_cast<std::size_t>(node) / np,
                              static_cast<std::size_t>(d))
                        : 0.0;
    }
    (void)ne;
}

//! Value of slot v at x: injective in x (for the reference check).
Real Linear(const Real x[3], int v) { return 1.0 + x[0] + 10.0 * x[1] + 100.0 * x[2] + 1000.0 * v; }

//! Value of slot v at x: periodic in the domain (for the geometric check).
Real Periodic(const Real x[3], int v, const Box& b)
{
    Real s = 3.0 + v;
    for (int d = 0; d < 3; ++d) {
        const Real t = 2.0 * kPi * (x[d] - b.lo[d]) / (b.hi[d] - b.lo[d]);
        s += (0.5 + 0.2 * d) * std::sin(t + 0.3 * (v + 1)) + 0.1 * (d + 1) * std::cos(2.0 * t);
    }
    return s;
}

using FieldList = std::vector<std::unique_ptr<MeshFieldBase>>;

template <class FieldT, class MeshT>
FieldList MakeFields(const MeshT& mesh, int n, LocalMeshFieldType type = LocalMeshFieldType::kNodesVal)
{
    FieldList f;
    for (int v = 0; v < n; ++v) f.push_back(std::make_unique<FieldT>("q" + std::to_string(v), "1", mesh, type));
    return f;
}

//! Fills the interior of field slot v with fn(x, v), and the halo with a marker.
template <class Fn>
void Fill(const MeshBase& mesh, const FieldList& fields, int ndim, Fn fn)
{
    for (std::size_t v = 0; v < fields.size(); ++v) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const LocalMeshBase& lc = fields[v]->LocalField(n).LcMeshBase();
            Real* val = fields[v]->LocalField(n).val().data();
            const int np = lc.RefElem().Np();
            for (int i = 0; i < np * lc.NeA(); ++i) {
                if (i < np * lc.Ne()) {
                    Real x[3];
                    NodePos(lc, i, ndim, x);
                    val[i] = fn(x, static_cast<int>(v));
                } else {
                    val[i] = -999.0;
                }
            }
        }
    }
}

std::vector<const MeshFieldBase*> Const(const FieldList& f, std::size_t b, std::size_t e)
{
    std::vector<const MeshFieldBase*> v;
    for (std::size_t i = b; i < e; ++i) v.push_back(f[i].get());
    return v;
}
std::vector<MeshFieldBase*> Mut(const FieldList& f, std::size_t b, std::size_t e)
{
    std::vector<MeshFieldBase*> v;
    for (std::size_t i = b; i < e; ++i) v.push_back(f[i].get());
    return v;
}

//! Copies the fields to the device; puts them in two calls (slot 0, then the
//! rest), exchanges, gets them in one call; copies them back to the host.
//! With a device, the host arrays are spoiled in between, so that the check
//! fails unless Put and Get use the device arrays.
void ExchangeAll(MeshFieldCommBase& comm, const FieldList& f)
{
    for (const auto& fld : f) {
        fld->UpdateDevice();
        if (!FElib::utility::kHasDevice) continue;
        for (int n = 0; n < fld->LocalMeshNum(); ++n) {
            auto val = fld->LocalField(n).val();
            for (std::size_t k = 0; k < val.extent(1); ++k) {
                for (std::size_t i = 0; i < val.extent(0); ++i) val(i, k) = 12345.0;
            }
        }
    }
    comm.Put(Const(f, 0, 1), 0);
    comm.Put(Const(f, 1, f.size()), 1);
    comm.Exchange();
    comm.Get(Mut(f, 0, f.size()), 0);
    for (const auto& fld : f) fld->UpdateHost();
}

//! GPU-aware MPI or not: both with a device, only "not" without (no difference).
std::vector<bool> GPUAwareModes()
{
    if (FElib::utility::kHasDevice) return {false, true};
    return {false};
}
std::string GPUAwareLabel(bool on) { return on ? " gpu-aware" : ""; }

//! Geometric check (halo = 1): the halo node of every boundary face node holds
//! Periodic at the position of the face node. Returns the max error.
Real GeometricError(const MeshBase& mesh, const FieldList& fields, int ndim, const Box& b)
{
    Real err = 0.0;
    for (std::size_t v = 0; v < fields.size(); ++v) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const LocalMeshBase& lc = fields[v]->LocalField(n).LcMeshBase();
            const Real* val = fields[v]->LocalField(n).val().data();
            const auto vmapM = lc.VMapM(), vmapP = lc.VMapP();
            const int nint = lc.RefElem().Np() * lc.Ne();
            for (std::size_t ke = 0; ke < vmapP.extent(1); ++ke) {
                for (std::size_t j = 0; j < vmapP.extent(0); ++j) {
                    if (vmapP(j, ke) < nint) continue;
                    Real x[3];
                    NodePos(lc, vmapM(j, ke), ndim, x);
                    err = std::max(err, std::abs(val[vmapP(j, ke)] - Periodic(x, static_cast<int>(v), b)));
                }
            }
        }
    }
    return err;
}

//! Reference check (any halo): meshes[r] is the mesh of rank r of the same
//! decomposition. The halo of face f of local mesh n, at i, holds Linear at the
//! node vmapB[is(sf) + i] of the neighbor tile, sf its face. Returns the max error.
template <class MeshT>
Real ReferenceError(const MeshFieldCommBase& comm, const std::vector<std::unique_ptr<MeshT>>& meshes,
                    const FieldList& fields, int ndim)
{
    Real err = 0.0;
    const int nf = comm.NfacesComm();
    for (int n = 0; n < comm.LocalMeshNum(); ++n) {
        std::vector<int> is(static_cast<std::size_t>(nf) + 1, 0);
        for (int f = 0; f < nf; ++f) is[static_cast<std::size_t>(f) + 1] = is[static_cast<std::size_t>(f)] + comm.Face(f, n).Nnode;
        for (int f = 0; f < nf; ++f) {
            const auto& face = comm.Face(f, n);
            const LocalMeshBase& nb = meshes[static_cast<std::size_t>(face.s_rank)]->LocalMesh(face.s_tilelocalID);
            const int sf = std::abs(face.s_faceID);
            for (std::size_t v = 0; v < fields.size(); ++v) {
                const LocalMeshBase& lc = fields[v]->LocalField(n).LcMeshBase();
                const Real* halo = fields[v]->LocalField(n).val().data() + lc.RefElem().Np() * lc.Ne();
                for (int i = 0; i < face.Nnode; ++i) {
                    const std::size_t k = static_cast<std::size_t>(is[static_cast<std::size_t>(sf)] + i);
                    const int node = comm.UseVMapWide() ? comm.VMapB2()[k] : nb.VMapB()(k);
                    Real x[3];
                    NodePos(nb, node, ndim, x);
                    err = std::max(err, std::abs(halo[is[static_cast<std::size_t>(f)] + i] - Linear(x, static_cast<int>(v))));
                }
            }
        }
    }
    return err;
}

//! Runs both checks (the geometric one only when halo == 1), with and without
//! persistent communication.
template <class FieldT, class MeshT, class CommT>
void CheckExchange(const std::string& name, const std::vector<std::unique_ptr<MeshT>>& meshes, int myrank,
                   CommT& comm, int ndim, const Box& b, bool halo1)
{
    const MeshT& mesh = *meshes[static_cast<std::size_t>(myrank)];
    const FieldList f = MakeFields<FieldT>(mesh, comm.FieldNumTot());
    const auto lin = [](const Real x[3], int v) { return Linear(x, v); };
    const auto per = [&b](const Real x[3], int v) { return Periodic(x, v, b); };

    for (int pc = 0; pc < 2; ++pc) {
        const std::string tag = name + (pc ? " (persistent)" : "");
        if (pc) comm.PreparePC();
        Fill(mesh, f, ndim, lin);
        ExchangeAll(comm, f);
        Check(ReferenceError(comm, meshes, f, ndim) == 0.0, tag + ": halo = values of the neighbor nodes");
        if (halo1) {
            Fill(mesh, f, ndim, per);
            ExchangeAll(comm, f);
            Check(GeometricError(mesh, f, ndim, b) < 1e-12, tag + ": halo through VMapP = value at the face node");
        }
    }
    Check(comm.UsesPC(), name + ": UsesPC after PreparePC");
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
    std::vector<World> w{{MPI_COMM_SELF, 1, 0}};
    if (size > 1) w.push_back({MPI_COMM_WORLD, size, rank});
    return w;
}

std::string Label(const World& w) { return w.nprocs == 1 ? "self" : "world(" + std::to_string(w.nprocs) + ")"; }

void Test1D()
{
    std::cout << "Test1D\n";
    const LineElement elem(3, true);
    Box b;
    b.lo[0] = -1.0;
    b.hi[0] = 2.0;
    for (const World& w : Worlds()) {
        std::vector<std::unique_ptr<MeshLineDom1D>> meshes;
        for (int r = 0; r < w.nprocs; ++r) {
            meshes.push_back(std::make_unique<MeshLineDom1D>(4 * 2 * w.nprocs, b.lo[0], b.hi[0], elem, 2, w.nprocs, r));
        }
        const MeshLineDom1D& mesh = *meshes[static_cast<std::size_t>(w.myrank)];
        for (int halo : {1, 2, 4}) {
          for (const bool ga : GPUAwareModes()) {
            FElib::data::MeshFieldComm1D comm(w.comm, 1, 1, mesh, halo);
            comm.SetGPUAwareMPI(ga);
            const std::string name = "1D " + Label(w) + " halo " + std::to_string(halo) + GPUAwareLabel(ga);
            Check(comm.FieldNumTot() == 3 && comm.NfacesComm() == 2 && comm.LocalMeshNum() == 2
                      && comm.UseVMapWide() == (halo > 1) && comm.Face(0, 0).Nnode == halo,
                  name + ": counts");
            CheckExchange<FElib::data::MeshField1D>(name, meshes, w.myrank, comm, 1, b, halo == 1);
          }
        }
    }
}

void Test2D()
{
    std::cout << "Test2D\n";
    const QuadrilateralElement elem(2, true);
    Box b;
    b.lo[0] = 0.0, b.hi[0] = 4.0, b.lo[1] = -1.0, b.hi[1] = 1.0;
    for (const World& w : Worlds()) {
        const int ntile = 2 * w.nprocs;
        const int nx = ntile % 4 == 0 ? 4 : 2, ny = ntile / nx;
        for (const bool per : {true, false}) {
            std::vector<std::unique_ptr<MeshRectDom2D>> meshes;
            for (int r = 0; r < w.nprocs; ++r) {
                meshes.push_back(std::make_unique<MeshRectDom2D>(2 * nx, 3 * ny, b.lo[0], b.hi[0], b.lo[1], b.hi[1],
                                                                 per, per, elem, 2, nx, ny, w.nprocs, r));
            }
            const MeshRectDom2D& mesh = *meshes[static_cast<std::size_t>(w.myrank)];
            for (int halo : {1, 3}) {
              for (const bool ga : GPUAwareModes()) {
                FElib::data::MeshFieldCommRectDom2D comm(w.comm, 1, 1, 1, mesh, halo);
                comm.SetGPUAwareMPI(ga);
                const std::string name = "2D " + Label(w) + (per ? " periodic" : " walls") + " halo "
                                         + std::to_string(halo) + GPUAwareLabel(ga);
                Check(comm.FieldNumTot() == 7 && comm.Face(0, 0).Nnode == 2 * 3 * halo
                          && comm.Face(1, 0).Nnode == 3 * 3 * halo && comm.BufSizePerField() == 2 * (2 + 3) * 3 * halo,
                      name + ": counts");
                CheckExchange<FElib::data::MeshField2D>(name, meshes, w.myrank, comm, 2, b, halo == 1);
              }
            }
        }
    }
}

void Test3D()
{
    std::cout << "Test3D\n";
    const HexahedralElement elem(2, 1, true);
    Box b;
    b.lo[0] = 0.0, b.hi[0] = 2.0, b.lo[1] = 0.0, b.hi[1] = 3.0, b.lo[2] = 0.0, b.hi[2] = 1.5;
    for (const World& w : Worlds()) {
        const int ntile = 2 * w.nprocs;
        const int nx = ntile % 4 == 0 ? 4 : 2, ny = ntile / nx;
        std::vector<std::unique_ptr<MeshCubeDom3D>> meshes;
        for (int r = 0; r < w.nprocs; ++r) {
            meshes.push_back(std::make_unique<MeshCubeDom3D>(2 * nx, ny, 3, b.lo[0], b.hi[0], b.lo[1], b.hi[1], b.lo[2],
                                                             b.hi[2], true, true, true, elem, 2, nx, ny, w.nprocs, r));
        }
        const MeshCubeDom3D& mesh = *meshes[static_cast<std::size_t>(w.myrank)];
        for (int halo : {1, 3}) {
          for (const bool ga : GPUAwareModes()) {
            FElib::data::MeshFieldCommCubeDom3D comm(w.comm, 2, 1, 0, mesh, halo, 1);
            comm.SetGPUAwareMPI(ga);
            const std::string name = "3D " + Label(w) + " halo_h " + std::to_string(halo) + GPUAwareLabel(ga);
            // NeX = 2, NeY = 1, NeZ = 3, Nfp_h = 3 * 2, Nfp_v = 9.
            Check(comm.FieldNumTot() == 4 && comm.Face(0, 0).Nnode == 2 * 3 * 6 * halo
                      && comm.Face(1, 0).Nnode == 1 * 3 * 6 * halo && comm.Face(4, 0).Nnode == 2 * 9
                      && comm.UseVMapWide() == (halo > 1),
                  name + ": counts");
            CheckExchange<FElib::data::MeshField3D>(name, meshes, w.myrank, comm, 3, b, halo == 1);
          }
        }
    }
}

//! Wrong call orders and wrong fields (on MPI_COMM_SELF: the errors are local).
void TestErrors()
{
    std::cout << "TestErrors\n";
    const QuadrilateralElement elem(2, true);
    const MeshRectDom2D mesh(4, 2, 0.0, 1.0, 0.0, 1.0, true, true, elem, 2, 2, 1, 1, 0);
    const MeshRectDom2D other(4, 2, 0.0, 1.0, 0.0, 1.0, true, true, elem, 2, 2, 1, 1, 0);
    FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 2, 0, 0, mesh);
    const FieldList f = MakeFields<FElib::data::MeshField2D>(mesh, 2);
    const FieldList g = MakeFields<FElib::data::MeshField2D>(other, 1);
    const FieldList h = MakeFields<FElib::data::MeshField2D>(mesh, 1, LocalMeshFieldType::kNodesFaceVal);

    CheckThrows([&] { comm.Get(Mut(f, 0, 2), 0); }, "Get before Exchange");
    CheckThrows([&] { comm.Put(Const(f, 0, 2), 1); }, "Put beyond FieldNumTot");
    CheckThrows([&] { comm.Put(Const(f, 0, 1), -1); }, "Put at a negative slot");
    CheckThrows([&] { comm.Put(Const(g, 0, 1), 0); }, "Put a field on another mesh");
    CheckThrows([&] { comm.Put(Const(h, 0, 1), 0); }, "Put a kNodesFaceVal field");
    CheckThrows([&] { comm.Put({nullptr}, 0); }, "Put a null field");
    comm.Put(Const(f, 0, 2), 0);
    comm.Exchange();
    CheckThrows([&] { comm.Exchange(); }, "Exchange twice");
    CheckThrows([&] { comm.Put(Const(f, 0, 2), 0); }, "Put before Get");
    CheckThrows([&] { comm.PreparePC(); }, "PreparePC before Get");
    CheckThrows([&] { comm.SetGPUAwareMPI(false); }, "SetGPUAwareMPI before Get");
    CheckThrows([&] { comm.Get(Mut(g, 0, 1), 0); }, "Get a field on another mesh");
    comm.Get(Mut(f, 0, 2), 0);
    Check(true, "Get after Exchange");
    comm.PreparePC();
    CheckThrows([&] { comm.PreparePC(); }, "PreparePC twice");
    CheckThrows([&] { comm.SetGPUAwareMPI(true); }, "SetGPUAwareMPI after PreparePC");
    CheckThrows([&] { comm.Face(4, 0); }, "Face out of range");

    // Constructor arguments.
    using FElib::data::MeshFieldComm1D;
    using FElib::data::MeshFieldCommCubeDom3D;
    using FElib::data::MeshFieldCommRectDom2D;
    CheckThrows([&] { MeshFieldCommRectDom2D(MPI_COMM_SELF, 0, 0, 0, mesh); }, "no field");
    CheckThrows([&] { MeshFieldCommRectDom2D(MPI_COMM_SELF, -1, 2, 0, mesh); }, "negative number of fields");
    CheckThrows([&] { MeshFieldCommRectDom2D(MPI_COMM_SELF, 1, 0, 0, mesh, 0); }, "halo 0");
    const LineElement e1(2, true);
    const MeshLineDom1D m1(4, 0.0, 1.0, e1, 1, 1, 0);
    CheckThrows([&] { MeshFieldComm1D(MPI_COMM_SELF, 1, 0, m1, 0); }, "1D: halo 0");
    const HexahedralElement e3(1, 1, true);
    const MeshCubeDom3D m3(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, true, e3, 1, 1, 1, 1, 0);
    CheckThrows([&] { MeshFieldCommCubeDom3D(MPI_COMM_SELF, 1, 0, 0, m3, 1, 2); }, "3D: halo_v 2");
    int size = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size > 1) {
        // The mesh is for one process, the communicator has several (collective throw).
        CheckThrows([&] { MeshFieldCommRectDom2D(MPI_COMM_WORLD, 1, 0, 0, mesh); }, "communicator size != PrcNum");
    }
}

}  // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    // Only rank 0 reports the passed checks; every rank reports its failures.
    std::ofstream devnull;
    std::streambuf* cout_buf = std::cout.rdbuf();
    if (rank != 0) {
        devnull.open("/dev/null");
        std::cout.rdbuf(devnull.rdbuf());
    }
    const std::string name = "test_meshfieldcomm_cpp (" + std::to_string(size) + " processes)";
    const int ret = RunTestMain(name, [&] {
        Test1D();
        Test2D();
        Test3D();
        TestErrors();
        int total = 0;
        MPI_Allreduce(&g_failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        g_failures = total;
    });
    std::cout.rdbuf(cout_buf);
    MPI_Finalize();
    return ret;
}
