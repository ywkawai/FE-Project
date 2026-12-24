/*
 * @par Description
 * Comparison with the Fortran version of the numerical diffusion of the atmospheric dynamical
 * core (fluid_dyn_solver::AtmDynNumdiff; Fortran scale_atm_dyn_dgm_nonhydro3d_numdiff), with a
 * C++ main program. Two steps are done by Fortran (compare_numdiff_f.F90, bind(C)) and by C++
 * from the same random fields, discontinuous across the elements, and the results are compared.
 * The box is periodic in x only, split into two local meshes along x (one process), over a
 * topography that jumps across the elements. The boundary conditions are those of test.conf (read
 * by the Fortran AtmDynBnd), set to the same values on the C++ side: SLIP and NOSLIP walls, and
 * walls with and without the adiabatic condition. The cases cover the options: the order and the
 * vertical coefficient, the diffused quantities, the substeps and the batches, for the
 * tensor-product and the general element operations.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_numdiff.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

extern "C" {
void felib_cmp_nd_f_init(int porder_h, int porder_v, int tensorprod, int NeGX, int NeGY, int NeGZ, double xmin,
                         double xmax, double ymin, double ymax, double zmin, double zmax, int perx, int pery,
                         int perz, int nlocal, double dt, int lap_num, double coef_h, double coef_v,
                         int diffuse_dens, int diffuse_qtrc, int therm_pt, int nsubstep, int batch_size, int* ok);
void felib_cmp_nd_f_final();
void felib_cmp_nd_f_set_vcoord(int lcdomID, int Np, int NeA, const double* GsqrtV, const double* zlev,
                               const double* G13, const double* G23);
void felib_cmp_nd_f_set(int lcdomID, int id, int Np, int Ne, const double* v);
void felib_cmp_nd_f_get(int lcdomID, int id, int Np, int Ne, double* v);
void felib_cmp_nd_f_apply();
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-12;  //< relative to the largest |change| of the Fortran result
constexpr int kNLocal = 2, kNStep = 2;
constexpr Real kDt = 0.1;

struct Case {
    std::string name;
    int porder_h, porder_v;
    bool tensorprod;
    fd::NumdiffParams p;
};

fd::NumdiffParams Params(int n, Real coef_h, Real coef_v, bool dens, bool qtrc, const char* therm, int nsub, int batch)
{
    fd::NumdiffParams p;
    p.laplacian_num = n;
    p.coef_h = coef_h;
    p.coef_v = coef_v;
    p.diffuse_dens = dens;
    p.diffuse_qtrc = qtrc;
    p.therm_type = therm;
    p.nsubstep = nsub;
    p.batch_size = batch;
    p.dt = kDt;
    return p;
}

//! The boundary conditions of test.conf.
fd::AtmDynBndParams TestConfParams()
{
    fd::AtmDynBndParams p;
    p.vel_bc[fd::kDomBndBtm] = "NOSLIP";
    p.vel_bc[fd::kDomBndTop] = "SLIP";
    p.vel_bc[fd::kDomBndNorth] = "SLIP";
    p.vel_bc[fd::kDomBndSouth] = "SLIP";
    p.thermal_bc[fd::kDomBndBtm] = "ADIABATIC";
    p.thermal_bc[fd::kDomBndTop] = "ADIABATIC";
    p.thermal_bc[fd::kDomBndNorth] = "ADIABATIC";
    return p;
}

//! Deterministic pseudo-random values in [lo, hi) in the interior of every local mesh of f.
void FillRandom(MeshField3D& f, unsigned seed, double lo, double hi)
{
    unsigned s = seed * 2654435761u + 12345u;
    for (int n = 0; n < f.LocalMeshNum(); ++n) {
        auto v = f.Local(n).val();
        const size_t ne = static_cast<size_t>(f.Local(n).Mesh().Ne());
        for (size_t i = 0; i < v.extent(0) * ne; ++i) {
            s = s * 1664525u + 1013904223u;
            v.data()[i] = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
        }
    }
}

void Exchange3D(const MeshCubeDom3D& mesh, const std::vector<MeshField3D*>& f)
{
    for (auto* x : f) x->UpdateDevice();
    FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, static_cast<int>(f.size()), 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    for (auto* x : f) x->UpdateHost();
}

//! Sets a topography that jumps across the elements, and the metrics to both meshes.
void SetTopography(MeshCubeDom3D& mesh, Real xmax, Real ymax, Real zTop)
{
    const Real pi = std::acos(-1.0);
    MeshField2D topo("topo", "m", mesh.MeshRect2D());
    for (int n = 0; n < kNLocal; ++n) {
        const auto pos = mesh.MeshRect2D().LocalMesh(n).pos_en();
        auto v = topo.Local(n).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                v(p, ke) = 150.0 + 200.0 * std::sin(2.0 * pi * pos(p, ke, 0) / xmax) *
                                       std::cos(pi * pos(p, ke, 1) / ymax) +
                           20.0 * std::sin(1.7 * static_cast<Real>(ke + 5 * n) + 0.3);
            }
        }
    }
    topo.UpdateDevice();
    FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
    comm.Put({&topo}, 0);
    comm.Exchange();
    comm.Get({&topo}, 0);
    topo.UpdateHost();

    MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
    for (int n = 0; n < kNLocal; ++n) {
        const auto& lc = mesh.LocalMesh(n);
        vc::GetMetric(G13.Local(n).val(), G23.Local(n).val(), zlev.Local(n).val(), GsqrtV.Local(n).val(),
                      topo.Local(n).val(), zTop, vc::kTerrainFollowingID, lc, *lc.LcMesh2D());
    }
    Exchange3D(mesh, {&G13, &G23, &zlev, &GsqrtV});
    for (int n = 0; n < kNLocal; ++n) {
        mesh.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), G13.Local(n).val(),
                                    G23.Local(n).val());
        const int np = mesh.RefElem3D().Np(), nea = mesh.LocalMesh(n).NeA();
        felib_cmp_nd_f_set_vcoord(n, np, nea, GsqrtV.Local(n).val().data(), zlev.Local(n).val().data(),
                                   G13.Local(n).val().data(), G23.Local(n).val().data());
    }
}

//! The fields (the IDs of compare_numdiff_f.F90). The tracer "FIXED" is not advected.
const std::vector<std::string> kNames = {"DDENS", "DRHOT",     "MOMZ", "MOMX",  "MOMY",
                                         "DENS_hyd", "THERM_hyd", "TRC1", "FIXED", "TRC2"};
constexpr double kRange[][2] = {{-0.02, 0.02}, {-3.0, 3.0},     {-5.0, 5.0}, {-10.0, 10.0}, {-10.0, 10.0},
                                {0.9, 1.2},    {330.0, 360.0}, {0.0, 1.0},  {0.0, 1.0},    {0.0, 0.1}};

template <typename Op>
void RunCase(const Case& c)
{
    std::cout << "Case: " << c.name << "\n";
    const int NeGX = 4, NeGY = 2, NeGZ = 2;
    const Real xmax = 4000.0, ymax = 2000.0, zTop = 2000.0;

    const HexahedralElement elem(c.porder_h, c.porder_v, true);
    const Op op(elem);
    MeshCubeDom3D mesh(NeGX, NeGY, NeGZ, 0.0, xmax, 0.0, ymax, 0.0, zTop, true, false, false, elem, kNLocal, kNLocal,
                       1, 1, 0);
    int ok;
    felib_cmp_nd_f_init(c.porder_h, c.porder_v, c.tensorprod ? 1 : 0, NeGX, NeGY, NeGZ, 0.0, xmax, 0.0, ymax, 0.0,
                        zTop, 1, 0, 0, kNLocal, kDt, c.p.laplacian_num, c.p.coef_h, c.p.coef_v, c.p.diffuse_dens,
                        c.p.diffuse_qtrc, c.p.therm_type == "PT", c.p.nsubstep, c.p.batch_size, &ok);
    Check(ok == 1, "Fortran init (RP = double)");
    if (ok != 1) return;
    SetTopography(mesh, xmax, ymax, zTop);

    const int np = elem.Np();
    std::vector<MeshField3D> f;
    f.reserve(kNames.size());
    for (size_t i = 0; i < kNames.size(); ++i) {
        f.emplace_back(kNames[i], "1", mesh);
        FillRandom(f.back(), static_cast<unsigned>(i + 1), kRange[i][0], kRange[i][1]);
        for (int n = 0; n < kNLocal; ++n) {
            felib_cmp_nd_f_set(n, static_cast<int>(i), np, mesh.LocalMesh(n).Ne(), f[i].Local(n).val().data());
        }
        f[i].UpdateDevice();
    }
    Exchange3D(mesh, {&f[5], &f[6]});
    const auto interior = [&](const MeshField3D& x, int n) {
        const Real* v = x.Local(n).val().data();
        return std::vector<Real>(v, v + np * mesh.LocalMesh(n).Ne());
    };
    std::vector<std::vector<Real>> org;
    for (auto& x : f) {
        for (int n = 0; n < kNLocal; ++n) org.push_back(interior(x, n));
    }

    const fd::AtmDynBnd bnd(TestConfParams(), mesh);
    fd::AtmDynNumdiff numdiff(FElib::common::ProcContext::FromComm(MPI_COMM_SELF), mesh, &op, bnd, c.p,
                              {{"TRC1"}, {"FIXED", false}, {"TRC2"}});
    std::vector<MeshField3D> other;  // not used by the numerical diffusion
    other.reserve(6);
    for (int i = 0; i < 6; ++i) other.emplace_back("other", "1", mesh);
    fd::PrgVars prg{f[0], f[3], f[4], f[2], f[1]};
    fd::AuxVars aux{other[0], f[5], f[6], other[1], other[2], other[3], other[4], other[5]};
    for (int i = 0; i < kNStep; ++i) {
        numdiff.Apply(prg, aux, {&f[7], &f[8], &f[9]});
        felib_cmp_nd_f_apply();
    }

    for (size_t i = 0; i < kNames.size(); ++i) {
        f[i].UpdateHost();
        const bool diffused = i == 0 ? c.p.diffuse_dens : (i < 5 || ((i == 7 || i == 9) && c.p.diffuse_qtrc));
        double d = 0.0, change = 0.0, val = 0.0;
        for (int n = 0; n < kNLocal; ++n) {
            const auto now = interior(f[i], n);
            const auto& o = org[i * kNLocal + static_cast<size_t>(n)];
            std::vector<Real> fv(now.size());
            felib_cmp_nd_f_get(n, static_cast<int>(i), np, mesh.LocalMesh(n).Ne(), fv.data());
            for (size_t k = 0; k < now.size(); ++k) {
                d = std::max(d, std::abs(now[k] - fv[k]));
                change = std::max(change, std::abs(fv[k] - o[k]));
                val = std::max(val, std::abs(o[k]));
            }
        }
        std::ostringstream m;
        m << kNames[i];
        if (diffused) {
            m << ": difference / change " << d / change << " (change / |value| " << change / val << ")";
            Check(d <= kTol * change && change >= 1e-3 * val && change <= 10.0 * val, m.str());
        } else {
            m << ": not changed";
            Check(d == 0.0 && change == 0.0, m.str());
        }
    }
    felib_cmp_nd_f_final();
}

}  // namespace

int main()
{
    FElib::common::ScaleSetup("compare_numdiff", "test.conf");
    FElib::common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_numdiff", [] {
        using TP = FElib::element::ElementOperationTensorProd3D;
        using GE = FElib::element::ElementOperationGeneral;
        FElib::common::TracerAttr fixed;
        fixed.advc = 0;
        FElib::common::TracerRegist("TRC1", "tracer 1", "1");
        FElib::common::TracerRegist("FIXED", "tracer which is not advected", "1", fixed);
        FElib::common::TracerRegist("TRC2", "tracer 2", "1");
        RunCase<TP>({"N = 1", 3, 3, true, Params(1, 1e4, 2e4, true, false, "DRHOT", 1, -1)});
        RunCase<TP>({"N = 1, no vertical diffusion, without DDENS", 7, 7, true,
                     Params(1, 1e3, 0.0, false, false, "DRHOT", 1, -1)});
        RunCase<TP>({"N = 2, tracers, PT, batches of 3", 3, 3, true, Params(2, 2e7, 4e7, true, true, "PT", 1, 3)});
        RunCase<TP>({"N = 3, no vertical diffusion, 2 substeps, tracers", 3, 3, true,
                     Params(3, 2e10, 0.0, true, true, "DRHOT", 2, -1)});
        RunCase<GE>({"general operation, p_h = 3, p_v = 2, N = 1, PT, tracers, batches of 1", 3, 2, false,
                     Params(1, 1e4, 1e4, true, true, "PT", 1, 1)});
        RunCase<GE>({"general operation, N = 2, 2 substeps", 3, 3, false, Params(2, 1e8, 2e8, true, false, "DRHOT", 2, 2)});
        FElib::common::TracerFinalize();
    });
    FElib::common::ScaleFinalize();
    return ret;
}
