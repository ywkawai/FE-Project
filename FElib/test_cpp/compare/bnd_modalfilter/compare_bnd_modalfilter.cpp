/*
 * @par Description
 * Comparison with the Fortran version of the boundary conditions and the modal
 * filter of the atmospheric dynamical cores (fluid_dyn_solver::AtmDynBnd and
 * AtmDynModalFilter; Fortran scale_atm_dyn_dgm_bnd and
 * scale_atm_dyn_dgm_modalfilter), with a C++ main program. The same computation
 * is called from Fortran (compare_bnd_modalfilter_f.F90, bind(C)) and from C++
 * on the same inputs, and the results are compared:
 *  1. the boundary information of AtmDynBnd (the velocity and thermal types and
 *     values of the boundary nodes, the face nodes with a velocity condition) and
 *     Inquire_bound_flag;
 *  2. the momentum after ApplyBC_PROGVARS_lc, in the whole array (with the halo);
 *  3. the five variables after the modal filter, with and without the Gsqrt weight.
 * The box is periodic in x only, split into two local meshes along x (one process),
 * over a topography (terrain-following coordinate) that jumps across the elements.
 * The boundary conditions are those of test.conf (the configuration file of
 * ScaleSetup, read by the Fortran AtmDynBnd), set to the same values on the C++ side;
 * the east and west conditions must be ignored (periodic). Two cases: the
 * tensor-product operator and filter (p_h = p_v = 3), and the general ones
 * (p_h = 3, p_v = 2).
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
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.hpp"
#include "mesh/scale_mesh_bndinfo.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"

extern "C" {
void felib_cmp_bnd_f_init(int porder_h, int porder_v, int tensorprod, int NeGX, int NeGY, int NeGZ, double xmin,
                          double xmax, double ymin, double ymax, double zmin, double zmax, int perx, int pery,
                          int perz, int nlocal, double etac_h, double alpha_h, int ord_h, double etac_v,
                          double alpha_v, int ord_v, int* ok);
void felib_cmp_bnd_f_final();
void felib_cmp_bnd_f_sizes(int lcdomID, int* Ne, int* NeA, int* list_size, int* fnode_num);
void felib_cmp_bnd_f_set_vcoord(int lcdomID, int Np, int NeA, const double* GsqrtV, const double* zlev,
                                const double* G13, const double* G23);
void felib_cmp_bnd_f_bcinfo(int lcdomID, int list_size, int fnode_num, int NfpTotNe, int* vel_list,
                            int* thermal_list, double* thermal_val, int* fnode_p, int* fnode_ke, int* fnode_type,
                            int* is_bound);
void felib_cmp_bnd_f_applybc(int lcdomID, int Np, int NeA, double* DDENS, double* MOMX, double* MOMY, double* MOMZ,
                             double* THERM, const double* DENS_hyd, const double* PRES_hyd);
void felib_cmp_bnd_f_modalfilter(int lcdomID, int Np, int NeA, double* DDENS, double* MOMX, double* MOMY,
                                 double* MOMZ, double* DRHOT, int weight);
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::element::ModalFilterParams;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-12;  //< relative to the largest |value| of the Fortran result
constexpr int kNLocal = 2;
const ModalFilterParams kMFh{0.5, 36.0, 16}, kMFv{0.6, 30.0, 8};

struct Case {
    std::string name;
    int porder_h, porder_v;
    bool tensorprod;
};

//! The boundary conditions of test.conf.
fd::AtmDynBndParams TestConfParams()
{
    fd::AtmDynBndParams p;
    p.vel_bc[fd::kDomBndBtm] = "SLIP";
    p.vel_bc[fd::kDomBndTop] = "SLIP";
    p.vel_bc[fd::kDomBndNorth] = "SLIP";
    p.vel_bc[fd::kDomBndSouth] = "NOSLIP";
    p.vel_bc[fd::kDomBndEast] = "NOSLIP";
    p.vel_bc[fd::kDomBndWest] = "SLIP";
    p.thermal_bc[fd::kDomBndBtm] = "FIXVAL";
    p.thermal_fixval[fd::kDomBndBtm] = 300.0;
    p.thermal_bc[fd::kDomBndTop] = "ADIABATIC";
    p.thermal_bc[fd::kDomBndNorth] = "ADIABATIC";
    p.thermal_bc[fd::kDomBndSouth] = "FIXVAL";
    p.thermal_fixval[fd::kDomBndSouth] = 290.0;
    return p;
}

void Compare(const std::string& what, const Real* a, const Real* b, size_t n, double tol = kTol)
{
    double d = 0.0, s = 1.0e-300;
    for (size_t i = 0; i < n; ++i) {
        d = std::max(d, std::abs(a[i] - b[i]));
        s = std::max(s, std::abs(b[i]));
    }
    std::ostringstream m;
    m << what << ": rel. diff " << d / s << " (max |Fortran| " << s << ")";
    Check(d / s <= tol, m.str());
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

//! Copy of the whole array (with the halo) of local mesh n.
std::vector<Real> Copy(const MeshField3D& f, int n)
{
    const auto v = f.Local(n).val();
    return std::vector<Real>(v.data(), v.data() + v.extent(0) * v.extent(1));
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
        felib_cmp_bnd_f_set_vcoord(n, np, nea, GsqrtV.Local(n).val().data(), zlev.Local(n).val().data(),
                                   G13.Local(n).val().data(), G23.Local(n).val().data());
    }
}

void CompareBCInfo(const fd::AtmDynBnd& bnd, const MeshCubeDom3D& mesh, int n)
{
    const auto& lc = mesh.LocalMesh(n);
    const std::string tag = "lcdom " + std::to_string(n) + ": ";
    int fne, fnea, flist, ffnode;
    felib_cmp_bnd_f_sizes(n, &fne, &fnea, &flist, &ffnode);
    const auto& vbc = bnd.VelBC(n);
    const auto& tbc = bnd.ThermalBC(n);
    Check(fne == lc.Ne() && fnea == lc.NeA() && flist == vbc.ListSize() && flist == tbc.ListSize() &&
              ffnode == vbc.FnodeNum(),
          tag + "sizes Ne, NeA, list size, fnode_num (" + std::to_string(ffnode) + " face nodes)");
    const size_t nl = static_cast<size_t>(flist), nf = static_cast<size_t>(ffnode);
    const size_t nfpne = static_cast<size_t>(mesh.RefElem3D().NfpTot()) * static_cast<size_t>(lc.Ne());
    std::vector<int> vl(nl), tl(nl), fp(nf), fk(nf), ft(nf), ib(nfpne);
    std::vector<Real> tv(nl);
    felib_cmp_bnd_f_bcinfo(n, flist, ffnode, static_cast<int>(nfpne), vl.data(), tl.data(), tv.data(), fp.data(),
                           fk.data(), ft.data(), ib.data());
    bool same_list = true, same_fnode = true, same_flag = true;
    for (size_t i = 0; i < nl; ++i) {
        same_list = same_list && vl[i] == vbc.list()(i) && tl[i] == tbc.list()(i) && tv[i] == tbc.val()(i);
    }
    for (size_t i = 0; i < nf; ++i) {
        same_fnode = same_fnode && fp[i] == vbc.fnode_p()(i) + 1 && fk[i] == vbc.fnode_ke()(i) + 1 &&
                     ft[i] == vbc.fnode_type()(i);
    }
    const auto flag = bnd.InquireBoundFlag(n);
    int nbound = 0;
    for (size_t i = 0; i < nfpne; ++i) {
        same_flag = same_flag && (ib[i] != 0) == flag[i];
        nbound += flag[i] ? 1 : 0;
    }
    Check(same_list, tag + "velocity and thermal boundary types and values");
    Check(same_fnode, tag + "face nodes with a velocity boundary condition (0-based + 1)");
    Check(same_flag, tag + "InquireBoundFlag (" + std::to_string(nbound) + " face nodes)");
}

template <typename Filter>
void RunCase(const Case& c)
{
    std::cout << "Case: " << c.name << "\n";
    const int NeGX = 4, NeGY = 2, NeGZ = 2;
    const Real xmax = 4000.0, ymax = 2000.0, zTop = 2000.0;

    const HexahedralElement elem(c.porder_h, c.porder_v, true);
    MeshCubeDom3D mesh(NeGX, NeGY, NeGZ, 0.0, xmax, 0.0, ymax, 0.0, zTop, true, false, false, elem, kNLocal, kNLocal,
                       1, 1, 0);
    int ok;
    felib_cmp_bnd_f_init(c.porder_h, c.porder_v, c.tensorprod ? 1 : 0, NeGX, NeGY, NeGZ, 0.0, xmax, 0.0, ymax, 0.0,
                         zTop, 1, 0, 0, kNLocal, kMFh.etac, kMFh.alpha, kMFh.order, kMFv.etac, kMFv.alpha,
                         kMFv.order, &ok);
    Check(ok == 1, "Fortran init (RP = double)");
    if (ok != 1) return;
    SetTopography(mesh, xmax, ymax, zTop);

    // --- boundary information -------------------------------------------------------
    const fd::AtmDynBnd bnd(TestConfParams(), mesh);
    for (int n = 0; n < kNLocal; ++n) CompareBCInfo(bnd, mesh, n);

    // --- ApplyBCPrgVars ---------------------------------------------------------------
    std::vector<MeshField3D> f;
    const char* names[] = {"DDENS", "MOMX", "MOMY", "MOMZ", "THERM", "DENS_hyd", "PRES_hyd"};
    const double range[][2] = {{-0.01, 0.01}, {-10.0, 10.0}, {-10.0, 10.0}, {-5.0, 5.0},
                               {-1.0, 1.0},   {0.9, 1.2},    {8.0e4, 1.0e5}};
    f.reserve(7);
    for (int i = 0; i < 7; ++i) {
        f.emplace_back(names[i], "1", mesh);
        FillRandom(f.back(), static_cast<unsigned>(i + 1), range[i][0], range[i][1]);
    }
    {
        std::vector<MeshField3D*> all;
        for (auto& x : f) all.push_back(&x);
        Exchange3D(mesh, all);
    }
    const int np = elem.Np();
    for (int n = 0; n < kNLocal; ++n) {
        const int nea = mesh.LocalMesh(n).NeA();
        std::vector<std::vector<Real>> fv;
        for (int i = 0; i < 7; ++i) fv.push_back(Copy(f[static_cast<size_t>(i)], n));
        const auto orig = fv;
        bnd.ApplyBCPrgVars(n, f[1].Local(n), f[2].Local(n), f[3].Local(n));
        for (int i = 1; i <= 3; ++i) f[static_cast<size_t>(i)].UpdateHost();
        felib_cmp_bnd_f_applybc(n, np, nea, fv[0].data(), fv[1].data(), fv[2].data(), fv[3].data(), fv[4].data(),
                                fv[5].data(), fv[6].data());
        size_t changed = 0;
        for (int i = 1; i <= 3; ++i) {
            const auto now = Copy(f[static_cast<size_t>(i)], n);
            Compare("lcdom " + std::to_string(n) + ": ApplyBCPrgVars " + names[i] + " (with halo)", now.data(),
                    fv[static_cast<size_t>(i)].data(), now.size());
            const auto& before = orig[static_cast<size_t>(i)];
            for (size_t k = 0; k < now.size(); ++k) changed += (now[k] != before[k]) ? 1 : 0;
        }
        Check(changed > 0, "lcdom " + std::to_string(n) + ": ApplyBCPrgVars changed " + std::to_string(changed) +
                               " halo values");
    }

    // --- modal filter -------------------------------------------------------------------
    const Filter filter(elem, kMFh, kMFv);
    fd::AtmDynModalFilter mf;
    for (int weight = 0; weight <= 1; ++weight) {
        std::vector<MeshField3D> q;
        q.reserve(5);
        for (int i = 0; i < 5; ++i) {
            q.emplace_back(names[i], "1", mesh);
            FillRandom(q.back(), static_cast<unsigned>(10 + i + 5 * weight), range[i][0], range[i][1]);
            q.back().UpdateDevice();
        }
        for (int n = 0; n < kNLocal; ++n) {
            const int nea = mesh.LocalMesh(n).NeA();
            std::vector<std::vector<Real>> fv;
            for (int i = 0; i < 5; ++i) fv.push_back(Copy(q[static_cast<size_t>(i)], n));
            mf.Apply(q[0].Local(n), q[1].Local(n), q[2].Local(n), q[3].Local(n), q[4].Local(n), filter, weight != 0);
            felib_cmp_bnd_f_modalfilter(n, np, nea, fv[0].data(), fv[1].data(), fv[2].data(), fv[3].data(),
                                        fv[4].data(), weight);
            for (int i = 0; i < 5; ++i) {
                q[static_cast<size_t>(i)].UpdateHost();
                const auto now = Copy(q[static_cast<size_t>(i)], n);
                Compare("lcdom " + std::to_string(n) + ": modal filter" + (weight ? " (Gsqrt weight) " : " ") +
                            names[i] + " (with halo)",
                        now.data(), fv[static_cast<size_t>(i)].data(), now.size());
            }
        }
    }
    felib_cmp_bnd_f_final();
}

}  // namespace

int main()
{
    FElib::common::ScaleSetup("compare_bnd_modalfilter", "test.conf");
    FElib::common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_bnd_modalfilter", [] {
        RunCase<FElib::element::ModalFilter3DTensorProd>({"tensor-product operator, p_h = p_v = 3", 3, 3, true});
        RunCase<FElib::element::ModalFilter3DGeneral>({"general operator, p_h = 3, p_v = 2", 3, 2, false});
    });
    FElib::common::ScaleFinalize();
    return ret;
}
