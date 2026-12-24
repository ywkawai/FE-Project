/*
 * @par Description
 * Comparison with the Fortran version of the HEVI tendencies of the regional
 * nonhydrostatic 3D dynamical core with the RHOT scheme
 * (fluid_dyn_solver::nonhydro3d::RhotHevi, GetEbndFluxHevi; Fortran
 * scale_atm_dyn_dgm_nonhydro3d_rhot_hevi[_numflux, _common_2]), with a C++ main
 * program. The same computation is called from Fortran (compare_hevi_tend_f.F90,
 * bind(C)) and from C++ on the same inputs (the meshes and the vertical coordinate are
 * compared in compare/heve_tend; here the C++ metrics are set to both meshes):
 *  1. the jump of the explicit numerical flux and the explicit tendencies (CalTend);
 *  2. the implicit tendencies (CalVi), with the calls of a time step: impl_fac = 0, then
 *     two stages with impl_fac > 0 from different states, without and with the reuse of the
 *     LU factors, and another step after Release().
 * The inputs are pseudo-random values around a plausible state in the interior
 * elements, with the halos filled by the halo exchange (fully periodic box, one
 * process; CalVi has walls at the bottom and top in any case).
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
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

extern "C" {
void felib_cmp_hevi_f_init(int porder_h, int porder_v, int lumped, int tensorprod, int NeGX, int NeGY, int NeGZ,
                           double xmin, double xmax, double ymin, double ymax, double zmin, double zmax, int perx,
                           int pery, int perz, int* Np, int* Ne, int* NeA, int* NfpTot, int* Np2D, int* NeA2D, int* ok);
void felib_cmp_hevi_f_final();
void felib_cmp_hevi_f_set_reuse(int reuse);
void felib_cmp_hevi_f_release();
void felib_cmp_hevi_f_cal_vi(int Np, int NeA, double* DENS_dt, double* MOMX_dt, double* MOMY_dt, double* MOMZ_dt,
                             double* RHOT_dt, const double* DDENS, const double* MOMX, const double* MOMY,
                             const double* MOMZ, const double* DRHOT, const double* DENS_hyd, const double* PRES_hyd,
                             const double* THERM_hyd, const double* DDENS0, const double* MOMX0, const double* MOMY0,
                             const double* MOMZ0, const double* DRHOT0, const double* Rtot, const double* CVtot,
                             const double* CPtot, double impl_fac, double dt);
void felib_cmp_hevi_f_set_vcoord(int Np, int NeA, const double* GsqrtV, const double* zlev, const double* G13,
                                 const double* G23);
void felib_cmp_hevi_f_numflux(int Np, int NeA, int NfpTot, int Ne, double* del_flux, const double* DDENS,
                              const double* MOMX, const double* MOMY, const double* MOMZ, const double* DRHOT,
                              const double* DPRES, const double* DENS_hyd, const double* PRES_hyd,
                              const double* THERM_hyd, const double* Rtot, const double* CVtot, const double* CPtot);
void felib_cmp_hevi_f_cal_tend(int Np, int NeA, int Np2D, int NeA2D, double* DENS_dt, double* MOMX_dt,
                               double* MOMY_dt, double* MOMZ_dt, double* RHOT_dt, const double* DDENS,
                               const double* MOMX, const double* MOMY, const double* MOMZ, const double* DRHOT,
                               const double* DPRES, const double* DENS_hyd, const double* PRES_hyd,
                               const double* PRES_hyd_ref, const double* THERM_hyd, const double* CORIOLIS,
                               const double* Rtot, const double* CVtot, const double* CPtot, const double* DPhydDx,
                               const double* DPhydDy, const double* DENS_tp, const double* MOMX_tp,
                               const double* MOMY_tp, const double* MOMZ_tp, const double* RHOT_tp,
                               const double* RHOH_p);
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-12;    //< relative to the largest |value| of the Fortran result
constexpr double kTolVi = 1.0e-11;  //< the same for the implicit part (solution of linear systems)

struct Case {
    std::string name;
    int porder_h, porder_v;
    bool tensorprod;
    bool topo;
};

//! max |a - b| / max(max |b|, tiny) over the n values, reported and checked.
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

//! Deterministic pseudo-random values in [lo, hi) in the interior of f.
void FillRandom(MeshField3D& f, unsigned seed, double lo, double hi)
{
    auto v = f.Local(0).val();
    const size_t ne = static_cast<size_t>(f.Local(0).Mesh().Ne());
    unsigned s = seed * 2654435761u + 12345u;
    for (size_t ke = 0; ke < ne; ++ke) {
        for (size_t p = 0; p < v.extent(0); ++p) {
            s = s * 1664525u + 1013904223u;
            v(p, ke) = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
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

const Real* H(const MeshField3D& f) { return f.Local(0).val().data(); }
const Real* H(const MeshField2D& f) { return f.Local(0).val().data(); }

void RunCase(const Case& c)
{
    std::cout << "Case: " << c.name << "\n";
    const int NeGX = 3, NeGY = 2, NeGZ = 2;
    const Real xmax = 3000.0, ymax = 2000.0, zTop = 2000.0;

    // --- meshes -------------------------------------------------------------------
    const HexahedralElement elem(c.porder_h, c.porder_v, true);
    MeshCubeDom3D mesh(NeGX, NeGY, NeGZ, 0.0, xmax, 0.0, ymax, 0.0, zTop, true, true, true, elem, 1, 1, 1, 1, 0);
    const auto& lc = mesh.LocalMesh(0);
    const auto& lc2 = *lc.LcMesh2D();
    int fnp, fne, fnea, fnfp, fnp2, fnea2, ok;
    felib_cmp_hevi_f_init(c.porder_h, c.porder_v, 1, c.tensorprod ? 1 : 0, NeGX, NeGY, NeGZ, 0.0, xmax, 0.0, ymax,
                          0.0, zTop, 1, 1, 1, &fnp, &fne, &fnea, &fnfp, &fnp2, &fnea2, &ok);
    Check(ok == 1, "Fortran init (RP = double)");
    if (ok != 1) return;
    const size_t np = static_cast<size_t>(elem.Np()), ne = static_cast<size_t>(lc.Ne()),
                 nea = static_cast<size_t>(lc.NeA()), nfp = static_cast<size_t>(elem.NfpTot()),
                 np2 = static_cast<size_t>(lc2.RefElem2D().Np()), nea2 = static_cast<size_t>(lc2.NeA());
    Check(static_cast<size_t>(fnp) == np && static_cast<size_t>(fne) == ne && static_cast<size_t>(fnea) == nea &&
              static_cast<size_t>(fnfp) == nfp && static_cast<size_t>(fnp2) == np2 &&
              static_cast<size_t>(fnea2) == nea2,
          "sizes Np, Ne, NeA, NfpTot, Np2D, NeA2D");

    // --- vertical coordinate --------------------------------------------------------
    MeshField2D topo("topo", "m", mesh.MeshRect2D());
    {
        const auto pos = lc2.pos_en();
        auto v = topo.Local(0).val();
        const Real pi = std::acos(-1.0);
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                // smooth part plus an offset per element, so that the metrics jump across the faces
                if (!c.topo) {
                    v(p, ke) = 0.0;
                    continue;
                }
                v(p, ke) = 150.0 + 200.0 * std::sin(2.0 * pi * pos(p, ke, 0) / xmax) *
                                       std::cos(2.0 * pi * pos(p, ke, 1) / ymax) +
                           20.0 * std::sin(1.7 * static_cast<Real>(ke) + 0.3);
            }
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
        comm.Put({&topo}, 0);
        comm.Exchange();
        comm.Get({&topo}, 0);
        topo.UpdateHost();
    }
    MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
    vc::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(), GsqrtV.Local(0).val(),
                  topo.Local(0).val(), zTop, vc::kTerrainFollowingID, lc, lc2);
    Exchange3D(mesh, {&G13, &G23, &zlev, &GsqrtV});
    mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(),
                                G23.Local(0).val());
    felib_cmp_hevi_f_set_vcoord(fnp, fnea, H(GsqrtV), H(zlev), H(G13), H(G23));

    // --- inputs ---------------------------------------------------------------------
    const auto& cst = FElib::common::Const();
    std::vector<MeshField3D> f;
    const char* names[] = {"DDENS",   "MOMX",    "MOMY",     "MOMZ",    "DRHOT",   "DPRES",   "DENS_hyd",
                           "PRES_hyd", "PRES_hyd_ref", "THERM_hyd", "Rtot",   "CVtot",   "CPtot",   "DPhydDx",
                           "DPhydDy", "DENS_tp", "MOMX_tp",  "MOMY_tp", "MOMZ_tp", "RHOT_tp", "RHOH_p"};
    const double range[][2] = {{-0.01, 0.01}, {-10.0, 10.0},  {-10.0, 10.0}, {-5.0, 5.0},   {-1.0, 1.0},
                               {-100.0, 100.0}, {0.9, 1.2},   {8.0e4, 1.0e5}, {8.0e4, 1.0e5}, {280.0, 340.0},
                               {cst.Rdry, cst.Rdry * 1.01}, {cst.CVdry, cst.CVdry * 1.01},
                               {cst.CPdry, cst.CPdry * 1.01}, {-0.1, 0.1}, {-0.1, 0.1}, {-1e-4, 1e-4},
                               {-1e-3, 1e-3}, {-1e-3, 1e-3}, {-1e-3, 1e-3}, {-1e-2, 1e-2}, {-1.0, 1.0}};
    constexpr int kNIn = 21;
    f.reserve(kNIn + 5);
    for (int i = 0; i < kNIn; ++i) {
        f.emplace_back(names[i], "1", mesh);
        FillRandom(f.back(), static_cast<unsigned>(i + 1), range[i][0], range[i][1]);
    }
    {
        std::vector<MeshField3D*> all;
        for (auto& x : f) all.push_back(&x);
        Exchange3D(mesh, all);
    }
    enum { DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd, Rtot, CVtot, CPtot,
           DPhydDx, DPhydDy, DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p };
    MeshField2D coriolis("CORIOLIS", "1/s", mesh.MeshRect2D());
    {
        auto v = coriolis.Local(0).val();
        for (size_t ke = 0; ke < v.extent(1); ++ke) {
            for (size_t p = 0; p < v.extent(0); ++p) v(p, ke) = 1.0e-4 * (1.0 + 0.1 * std::sin(0.7 * p + 1.3 * ke));
        }
        coriolis.UpdateDevice();
    }

    // --- numerical flux -------------------------------------------------------------
    {
        FElib::utility::DualArray<Real> dflux(nfp * 5 * ne);
        nh::GetEbndFluxHevi(dflux.DeviceView<3>(nfp, size_t{5}, ne), f[DDENS].Local(0), f[MOMX].Local(0),
                        f[MOMY].Local(0), f[MOMZ].Local(0), f[DRHOT].Local(0), f[DPRES].Local(0),
                        f[DENS_hyd].Local(0), f[PRES_hyd].Local(0), f[THERM_hyd].Local(0));
        FElib::utility::Fence();
        dflux.UpdateHost();
        std::vector<Real> fdflux(nfp * 5 * ne);
        felib_cmp_hevi_f_numflux(fnp, fnea, fnfp, fne, fdflux.data(), H(f[DDENS]), H(f[MOMX]), H(f[MOMY]),
                                 H(f[MOMZ]), H(f[DRHOT]), H(f[DPRES]), H(f[DENS_hyd]), H(f[PRES_hyd]),
                                 H(f[THERM_hyd]), H(f[Rtot]), H(f[CVtot]), H(f[CPtot]));
        const char* vname[] = {"DDENS", "DRHOT", "MOMZ", "MOMX", "MOMY"};
        for (size_t v = 0; v < 5; ++v) {
            std::vector<Real> a, b;
            for (size_t ke = 0; ke < ne; ++ke) {
                a.insert(a.end(), dflux.HostData() + nfp * (v + 5 * ke), dflux.HostData() + nfp * (v + 5 * ke + 1));
                b.insert(b.end(), fdflux.data() + nfp * (v + 5 * ke), fdflux.data() + nfp * (v + 5 * ke + 1));
            }
            Compare(std::string("numflux del_flux ") + vname[v], a.data(), b.data(), a.size());
        }
    }

    // --- tendencies -----------------------------------------------------------------
    std::vector<MeshField3D> dt;
    dt.reserve(5);
    for (const char* n : {"DENS_dt", "MOMX_dt", "MOMY_dt", "MOMZ_dt", "RHOT_dt"}) dt.emplace_back(n, "1", mesh);
    nh::RhotHevi solver(mesh);
    const auto L = [&](int i) -> const nh::LocalMeshField3D& { return f[static_cast<size_t>(i)].Local(0); };
    const nh::TendViews dtv{dt[0].Local(0).DeviceData().val, dt[1].Local(0).DeviceData().val,
                            dt[2].Local(0).DeviceData().val, dt[3].Local(0).DeviceData().val,
                            dt[4].Local(0).DeviceData().val};
    const auto call = [&](const auto& op) {
        solver.CalTend(dtv, L(DDENS),
                       L(MOMX), L(MOMY), L(MOMZ), L(DRHOT), L(DPRES), L(DENS_hyd), L(PRES_hyd), L(THERM_hyd),
                       coriolis.Local(0), L(Rtot), L(CPtot), L(DPhydDx), L(DPhydDy), L(DENS_tp), L(MOMX_tp),
                       L(MOMY_tp), L(MOMZ_tp), L(RHOT_tp), L(RHOH_p), op);
    };
    if (c.tensorprod) {
        call(FElib::element::ElementOperationTensorProd3D(elem));
    } else {
        call(FElib::element::ElementOperationGeneral(elem));
    }
    for (auto& x : dt) x.UpdateHost();

    std::vector<std::vector<Real>> fdt(5, std::vector<Real>(np * nea, 0.0));
    felib_cmp_hevi_f_cal_tend(fnp, fnea, fnp2, fnea2, fdt[0].data(), fdt[1].data(), fdt[2].data(), fdt[3].data(),
                              fdt[4].data(), H(f[DDENS]), H(f[MOMX]), H(f[MOMY]), H(f[MOMZ]), H(f[DRHOT]),
                              H(f[DPRES]), H(f[DENS_hyd]), H(f[PRES_hyd]), H(f[PRES_hyd_ref]), H(f[THERM_hyd]),
                              H(coriolis), H(f[Rtot]), H(f[CVtot]), H(f[CPtot]), H(f[DPhydDx]), H(f[DPhydDy]),
                              H(f[DENS_tp]), H(f[MOMX_tp]), H(f[MOMY_tp]), H(f[MOMZ_tp]), H(f[RHOT_tp]),
                              H(f[RHOH_p]));
    for (size_t v = 0; v < 5; ++v) {
        Compare("cal_tend " + std::string(dt[v].VarName()), H(dt[v]), fdt[v].data(), np * ne);
    }

    // --- implicit part ----------------------------------------------------------------
    // The states at the time level n of two steps, and the states before the stages
    std::vector<MeshField3D> s;
    s.reserve(25);
    for (int i = 0; i < 25; ++i) {
        const int v = i % 5;  // DDENS, MOMX, MOMY, MOMZ, DRHOT
        s.emplace_back(names[v], "1", mesh);
        FillRandom(s.back(), static_cast<unsigned>(100 + i), range[v][0], range[v][1]);
        s.back().UpdateDevice();
    }
    const Real dts = 0.5, fac = 0.3 * dts;
    struct Call {
        const char* name;
        int q0, qs;  // the states
        Real impl_fac;
        bool release;  // before the call
    };
    const Call calls[] = {{"stage 1 (impl_fac = 0)", 0, 0, 0.0, true},
                          {"stage 2", 0, 1, fac, false},
                          {"stage 3", 0, 2, fac, false},
                          {"another impl_fac", 0, 2, 0.7 * fac, false},
                          {"next step", 3, 4, fac, true}};
    std::vector<std::vector<Real>> keep;  // the results without the reuse
    for (const bool reuse : {false, true}) {
        // Fortran does not reuse the LU factors of (DENS, MOMZ, RHOT) if p_v /= p_h, and with the
        // topography the reuse changes the results (the matrix depends on MOMX and MOMY).
        if (reuse && c.topo && c.porder_h != c.porder_v) continue;
        nh::RhotHevi vi(mesh, reuse);
        felib_cmp_hevi_f_set_reuse(reuse ? 1 : 0);
        size_t ic = 0;
        for (const Call& k : calls) {
            if (k.release) {
                vi.Release();
                felib_cmp_hevi_f_release();
            }
            const auto S = [&](int st, int v) -> MeshField3D& { return s[static_cast<size_t>(5 * st + v)]; };
            const auto V = [&](int v) { return S(k.q0, v).Local(0).DeviceData().val; };
            vi.CalVi(dtv, S(k.qs, 0).Local(0), S(k.qs, 1).Local(0), S(k.qs, 2).Local(0), S(k.qs, 3).Local(0),
                     S(k.qs, 4).Local(0), L(DENS_hyd), L(PRES_hyd), L(THERM_hyd), {V(0), V(1), V(2), V(3), V(4)},
                     L(Rtot), L(CVtot), L(CPtot), k.impl_fac);
            for (auto& x : dt) x.UpdateHost();
            felib_cmp_hevi_f_cal_vi(fnp, fnea, fdt[0].data(), fdt[1].data(), fdt[2].data(), fdt[3].data(),
                                    fdt[4].data(), H(S(k.qs, 0)), H(S(k.qs, 1)), H(S(k.qs, 2)), H(S(k.qs, 3)),
                                    H(S(k.qs, 4)), H(f[DENS_hyd]), H(f[PRES_hyd]), H(f[THERM_hyd]), H(S(k.q0, 0)),
                                    H(S(k.q0, 1)), H(S(k.q0, 2)), H(S(k.q0, 3)), H(S(k.q0, 4)), H(f[Rtot]),
                                    H(f[CVtot]), H(f[CPtot]), k.impl_fac, dts);
            for (size_t v = 0; v < 5; ++v) {
                Compare(std::string("cal_vi ") + (reuse ? "(reuse) " : "") + k.name + " " +
                            std::string(dt[v].VarName()),
                        H(dt[v]), fdt[v].data(), np * ne, kTolVi);
                if (!reuse) {
                    keep.emplace_back(H(dt[v]), H(dt[v]) + np * ne);
                } else if (!c.topo) {
                    // Without the topography, the matrix depends only on q0 and impl_fac.
                    const auto& r = keep[5 * ic + v];
                    Check(std::equal(r.begin(), r.end(), H(dt[v])),
                          std::string("the same bits without and with the reuse: ") + k.name + " " +
                              std::string(dt[v].VarName()));
                }
            }
            ++ic;
        }
    }
    felib_cmp_hevi_f_final();
}

}  // namespace

int main()
{
    FElib::common::ScaleSetup("compare_hevi_tend");
    FElib::common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_hevi_tend", [] {
        RunCase({"tensor-product operator, p_h = p_v = 3, flat", 3, 3, true, false});
        RunCase({"tensor-product operator, p_h = p_v = 3, topography", 3, 3, true, true});
        RunCase({"tensor-product operator, p_h = p_v = 7, topography", 7, 7, true, true});
        RunCase({"general operator, p_h = 3, p_v = 2, flat", 3, 2, false, false});
        RunCase({"general operator, p_h = 3, p_v = 2, topography", 3, 2, false, true});
    });
    FElib::common::ScaleFinalize();
    return ret;
}
