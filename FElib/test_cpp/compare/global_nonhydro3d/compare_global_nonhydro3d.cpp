/*
 * @par Description
 * Comparison with the Fortran version of the global nonhydrostatic 3D dynamical core
 * with the RHOT schemes on the cubed sphere (nonhydro3d::GlobalRhotHeve, GlobalRhotHevi,
 * CalcDelFluxGlobal and AtmDynDGMDriverNonhydro3D on MeshCubedSphereDom3D; Fortran
 * scale_atm_dyn_dgm_globalnonhydro3d_rhot_{heve,hevi}, numflux_get_generalhvc and the
 * update of scale_atm_dyn_dgm_driver_nonhydro3d), with a C++ main program:
 *  1. pseudo-random fields and metrics of the vertical coordinate in all the elements with
 *     the halo, on each of the six panels: the jump of the numerical flux, the explicit
 *     tendencies, and the implicit ones of HEVI (impl_fac = 0 and > 0), and the tracer
 *     advection (trcadvect3d, Fortran scale_atm_dyn_dgm_trcadvect3d_heve);
 *  2. time steps from an isothermal atmosphere with a zonal flow and a warm bubble over a
 *     mountain (terrain-following coordinate), with the Coriolis force, the SLIP
 *     conditions and the modal filter, on 1 and 6 processes.
 * Both HEVE (ERK_SSP_4s3o) and HEVI (IMEX_ARK324), with the tensor-product operator
 * (p_h = p_v = 3) and the general one (p_h = 3, p_v = 2).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_globalnonhydro3d_rhot.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"

extern "C" {
void felib_cmp_gnh_f_init(int porder_h, int porder_v, int tensorprod, int NeG, int NeGZ, double RPlanet, double zmax,
                          int nlocal, int nproc, int myrank, int hevi, double dt, int filter, double etac,
                          double alpha, int ord, int* ok);
void felib_cmp_gnh_f_final();
void felib_cmp_gnh_f_info(int n, int* info);
void felib_cmp_gnh_f_vcoord(int n, int Np, int NeA, const double* GsqrtV, const double* zlev, const double* G13,
                            const double* G23);
void felib_cmp_gnh_f_set(int n, int id, int Np, int NeA, const double* v);
void felib_cmp_gnh_f_get(int n, int id, int Np, int NeA, double* v);
void felib_cmp_gnh_f_numflux(int n, int NfpTot, int Ne, double* del_flux);
void felib_cmp_gnh_f_cal_tend(int n);
void felib_cmp_gnh_f_cal_vi(int n, double impl_fac, double dt);
void felib_cmp_gnh_f_trc(int n, int mode, int Np, int NeA, int NfpTot, int Ne, double wh, double wv, double rk_c,
                         double dt, double* alph_M, double* alph_P, double* momflx_M, double* momflx_P,
                         double* numflux, double* fct_coef, double* QTRC_dt);
void felib_cmp_gnh_f_hydrostatic();
void felib_cmp_gnh_f_step(int nstep);
}

using namespace FElib::test;
using FElib::common::Const;
using FElib::common::ProcContext;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubedSphereDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
namespace trc = FElib::fluid_dyn_solver::trcadvect3d;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr int kNeG = 3, kNeGZ = 3;
constexpr Real kZTop = 10.0e3;
constexpr Real kReduce = 125.0;  //< the radius is divided by it, and the time steps are short

// The fields: the same IDs as in the Fortran side
// clang-format off
enum { DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd, Rtot, CVtot, CPtot,
       DPhydDx, DPhydDy, DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, PRES, Q0, DT = Q0 + 5,
       kNumField = DT + 5 };
// clang-format on
const char* const kPrgName[5] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT"};

struct Opt {
    std::string name;
    int ph, pv;
    bool tensorprod, hevi;
};

struct Case {
    Opt opt;
    ProcContext proc;
    Real radius;
    HexahedralElement elem;
    MeshCubedSphereDom3D mesh;
    ElementOperationTensorProd3D op_tp;
    ElementOperationGeneral op_g;
    std::vector<MeshField3D> f;
    int np;

    Case(const Opt& o, const ProcContext& p)
        : opt(o),
          proc(p),
          radius(Const().RADIUS / kReduce),
          elem(o.ph, o.pv, true),
          mesh(kNeG, kNeG, kNeGZ, radius, 0.0, kZTop, elem, 6 / p.nprocs, p.nprocs, p.myrank),
          op_tp(elem),
          op_g(elem),
          np(elem.Np())
    {
        for (int i = 0; i < kNumField; ++i) f.emplace_back("f" + std::to_string(i), "1", mesh);
    }
    fd::ElemOpRef Op() const
    {
        if (opt.tensorprod) return &op_tp;
        return &op_g;
    }
    template <typename Fn>
    void WithOp(Fn&& fn) const
    {
        opt.tensorprod ? fn(op_tp) : fn(op_g);
    }
    MeshField3D& F(int id) { return f[static_cast<size_t>(id)]; }
    int NeA(int n) const { return mesh.LocalMesh(n).NeA(); }
    size_t Len(int n) const { return static_cast<size_t>(np) * static_cast<size_t>(mesh.LocalMesh(n).Ne()); }

    bool InitFortran(Real dt, bool filter)
    {
        int ok = 0;
        felib_cmp_gnh_f_init(opt.ph, opt.pv, opt.tensorprod, kNeG, kNeGZ, radius, kZTop, mesh.LocalMeshNum(),
                             proc.nprocs, proc.myrank, opt.hevi, dt, filter, 2.0 / 3.0, 1.0, 16, &ok);
        for (int n = 0; ok && n < mesh.LocalMeshNum(); ++n) {
            int info[3];
            felib_cmp_gnh_f_info(n + 1, info);
            const auto& lc = mesh.LocalMesh(n);
            ok = info[0] == lc.Ne() && info[1] == lc.NeA() && info[2] == lc.PanelID() + 1;
        }
        Check(ok != 0, opt.name + ": Fortran init (RP = double, Ne, NeA and panelID)");
        return ok != 0;
    }
    //! Sets the metrics of the vertical coordinate on both sides.
    void SetVCoord(const MeshField3D& GsqrtV, const MeshField3D& zlev, const MeshField3D& G13, const MeshField3D& G23)
    {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto v = [&](const MeshField3D& x) { return x.Local(n).val(); };
            mesh.SetGeometricWithVCoord(n, v(GsqrtV), v(zlev), v(G13), v(G23));
            felib_cmp_gnh_f_vcoord(n + 1, np, NeA(n), v(GsqrtV).data(), v(zlev).data(), v(G13).data(), v(G23).data());
        }
    }
    void CopyToFortran(int is, int ie)
    {
        for (int id = is; id < ie; ++id) {
            for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
                felib_cmp_gnh_f_set(n + 1, id, np, NeA(n), F(id).Local(n).val().data());
            }
        }
    }
};

//! max |C++ - Fortran| / max |Fortran| over the processes; scale > 0: used instead of max |Fortran|.
struct Diff {
    double d = 0.0, m = 0.0;
    void Add(const double* a, const double* b, size_t n)
    {
        for (size_t i = 0; i < n; ++i) {
            const double e = std::abs(a[i] - b[i]);
            d = e <= d ? d : e;  // keeps NaN
            m = std::max(m, std::abs(b[i]));
        }
    }
    void CheckTol(const std::string& what, double tol, MPI_Comm comm)
    {
        double v[2] = {std::isfinite(d) ? d : 1.0e300, m};
        MPI_Allreduce(MPI_IN_PLACE, v, 2, MPI_DOUBLE, MPI_MAX, comm);
        std::ostringstream s;
        s << what << ": rel. diff " << (v[1] > 0.0 ? v[0] / v[1] : v[0]) << " (max |Fortran| " << v[1] << ")";
        Check(v[1] > 0.0 && v[0] <= tol * v[1], s.str());
    }
};

void CompareField(Case& c, int id, const std::string& what, double tol)
{
    Diff d;
    c.F(id).UpdateHost();
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        std::vector<double> b(static_cast<size_t>(c.np) * static_cast<size_t>(c.NeA(n)));
        felib_cmp_gnh_f_get(n + 1, id, c.np, c.NeA(n), b.data());
        d.Add(c.F(id).Local(n).val().data(), b.data(), c.Len(n));
    }
    d.CheckTol(c.opt.name + ": " + what, tol, c.proc.comm);
}

//! Deterministic pseudo-random values in [lo, hi) in all the elements with the halo.
void FillRandom(MeshField3D& f, unsigned seed, double lo, double hi)
{
    unsigned s = seed * 2654435761u + 12345u;
    for (int n = 0; n < f.Mesh().LocalMeshNum(); ++n) {
        const auto v = f.Local(n).val();
        for (size_t i = 0; i < v.size(); ++i) {
            s = s * 1664525u + 1013904223u;
            v.data()[i] = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
        }
    }
    f.UpdateDevice();
}

// ---------------------------------------------------------------------------

//! The tracer advection with the fields of c, which are set on both sides: the tracer Q0 + 4, DDENS0 = Q0.
void CompareTracer(Case& c)
{
    constexpr Real wh = 0.4, wv = 0.3, rk_c = 0.6;
    const Real dt = 2.0e-2;  // some elements are limited and others are not
    const size_t np = static_cast<size_t>(c.np), nfp = static_cast<size_t>(c.elem.NfpTot());
    trc::TrcAdvect3DHeve solver(c.mesh);
    MeshField3D mx("MFLX_x", "", c.mesh), my("MFLX_y", "", c.mesh), mz("MFLX_z", "", c.mesh), fct("FCT", "1", c.mesh);
    for (const int mode : {0, 1}) {  // with the dynamical core, by a prescribed flow
        FillRandom(fct, 301, 0.0, 1.0);  // for the halo
        size_t limited = 0, total = 0;
        for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
            const auto L = [&](int i) -> const trc::LocalMeshField3D& { return c.F(i).Local(n); };
            const size_t ne = static_cast<size_t>(c.mesh.LocalMesh(n).Ne()), nea = static_cast<size_t>(c.NeA(n));
            enum { alphM, alphP, mflxM, mflxP, nflx, JFs, sgn, alphVi, kNumFace };
            const char* const name[] = {"alph_dens_M", "alph_dens_P", "momflx_M", "momflx_P", "numflux"};
            std::vector<FElib::utility::DualArray<Real>> face, vol;
            for (int i = 0; i < kNumFace; ++i) face.emplace_back(nfp * ne);
            for (int i = 0; i < 4; ++i) vol.emplace_back(np * nea);
            const auto B = [&](int i) { return face[static_cast<size_t>(i)].DeviceView<2>(nfp, ne); };
            const auto V = [&](int i) { return vol[static_cast<size_t>(i)].DeviceView<2>(np, nea); };
            std::vector<std::vector<Real>> ff(5, std::vector<Real>(nfp * ne));
            std::vector<Real> ffct(fct.Local(n).val().data(), fct.Local(n).val().data() + np * nea), ftend(np * nea);

            if (mode == 0) {
                trc::SaveMassFlux({mx.Local(n), my.Local(n), mz.Local(n)}, {B(alphM), B(alphP)}, B(alphVi),
                                  {L(DDENS), L(MOMX), L(MOMY), L(MOMZ), L(DRHOT)},
                                  {L(DENS_hyd), L(PRES_hyd), L(THERM_hyd)}, L(DPRES), 0, wh, wv, c.opt.hevi);
            } else {
                trc::CalAlphDensAdvtest({B(alphM), B(alphP)}, L(DDENS), L(MOMX), L(MOMY), L(MOMZ), L(DENS_hyd));
            }
            const trc::MassFluxViews mflx{B(mflxM), B(mflxP), B(JFs), V(0), V(1), V(2)};
            trc::PrepMassFlux(mflx, L(MOMX), L(MOMY), L(MOMZ));
            solver.CalcFctCoef(fct.Local(n), {B(nflx), B(sgn)}, L(Q0 + 4), mflx, {B(alphM), B(alphP)}, L(DENS_tp),
                               {L(DENS_hyd), L(DDENS), L(Q0)}, rk_c, dt);
            c.WithOp([&](const auto& op) {
                solver.CalTend(V(3), L(Q0 + 4), mflx, {B(nflx), B(sgn)}, fct.Local(n), L(DENS_tp), op);
            });
            felib_cmp_gnh_f_trc(n + 1, mode, c.np, c.NeA(n), static_cast<int>(nfp), static_cast<int>(ne), wh, wv, rk_c,
                                dt, ff[0].data(), ff[1].data(), ff[2].data(), ff[3].data(), ff[4].data(), ffct.data(),
                                ftend.data());

            const std::string s = c.opt.name + (mode == 0 ? ": tracer " : ": tracer (prescribed flow) ");
            const std::string panel = " panel " + std::to_string(c.mesh.LocalMesh(n).PanelID());
            const auto cmp = [&](const std::string& what, const Real* a, const Real* b, size_t len) {
                Diff d;
                d.Add(a, b, len);
                d.CheckTol(s + what + panel, 1.0e-12, c.proc.comm);
            };
            for (size_t i = 0; i < 5; ++i) {
                face[i].UpdateHost();
                cmp(name[i], face[i].HostData(), ff[i].data(), nfp * ne);
            }
            fct.Local(n).UpdateHost();
            cmp("fct_coef", fct.Local(n).val().data(), ffct.data(), np * ne);
            vol[3].UpdateHost();
            cmp("tendency", vol[3].HostData(), ftend.data(), np * ne);
            for (size_t ke = 0; ke < ne; ++ke) limited += ffct[np * ke] < 1.0 ? 1 : 0;
            total += ne;
        }
        Check(limited > 0 && limited < total, c.opt.name + ": some elements are limited: " + std::to_string(limited) +
                                                  " of " + std::to_string(total));
    }
}

void CompareTendencies(const Opt& opt, const ProcContext& proc, Real dpres_max)
{
    Case c(opt, proc);
    if (!c.InitFortran(1.0, false)) return;
    const auto& k = Const();
    const Real mh = 20.0 / c.radius;
    const double range[Q0][2] = {{-0.01, 0.01}, {-mh, mh}, {-mh, mh}, {-5.0, 5.0}, {-1.0, 1.0},
                                 {-dpres_max, dpres_max}, {0.9, 1.2}, {8.0e4, 1.0e5}, {8.0e4, 1.0e5}, {280.0, 340.0},
                                 {k.Rdry, k.Rdry * 1.01}, {k.CVdry, k.CVdry * 1.01}, {k.CPdry, k.CPdry * 1.01},
                                 {-100.0, 100.0}, {-100.0, 100.0}, {-1e-4, 1e-4}, {-1e-7, 1e-7}, {-1e-7, 1e-7},
                                 {-1e-3, 1e-3}, {-1e-2, 1e-2}, {-1.0, 1.0}, {0.0, 1.0}};
    for (int i = 0; i < Q0; ++i) FillRandom(c.F(i), static_cast<unsigned>(i + 1), range[i][0], range[i][1]);
    for (int i = 0; i < 5; ++i) FillRandom(c.F(Q0 + i), static_cast<unsigned>(100 + i), range[i][0], range[i][1]);
    MeshField3D GsqrtV("GsqrtV", "1", c.mesh), zlev("zlev", "m", c.mesh), G13("G13", "1", c.mesh),
        G23("G23", "1", c.mesh);
    FillRandom(GsqrtV, 201, 0.8, 1.2);
    FillRandom(zlev, 202, 0.0, kZTop);
    // the slopes are up to 0.3
    FillRandom(G13, 203, -0.3 * c.radius, 0.3 * c.radius);
    FillRandom(G23, 204, -0.3 * c.radius, 0.3 * c.radius);
    c.SetVCoord(GsqrtV, zlev, G13, G23);
    c.CopyToFortran(0, DT);

    MeshField2D cor("CORIOLIS", "1/s", c.mesh.Mesh2D());  // not used
    nh::GlobalRhotHeve heve(c.mesh);
    nh::GlobalRhotHevi hevi(c.mesh);
    const size_t nfp = static_cast<size_t>(c.elem.NfpTot());
    const auto views = [&](int n) {
        const auto v = [&](int i) { return c.F(DT + i).Local(n).DeviceData().val; };
        return nh::TendViews{v(0), v(1), v(2), v(3), v(4)};
    };
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto L = [&](int i) -> const nh::LocalMeshField3D& { return c.F(i).Local(n); };
        const size_t ne = static_cast<size_t>(c.mesh.LocalMesh(n).Ne());
        FElib::utility::DualArray<Real> dflux(nfp * 5 * ne);
        const nh::PrgFields prg{L(DDENS), L(MOMX), L(MOMY), L(MOMZ), L(DRHOT)};
        const nh::HydroFields hyd{L(DENS_hyd), L(PRES_hyd), L(THERM_hyd)};
        const auto calc_del_flux = opt.hevi ? nh::CalcDelFluxGlobal<true> : nh::CalcDelFluxGlobal<false>;
        calc_del_flux(dflux.DeviceView<3>(nfp, size_t{5}, ne), prg, hyd, L(DPRES));;
        FElib::utility::Fence();
        dflux.UpdateHost();
        std::vector<Real> ff(nfp * 5 * ne);
        felib_cmp_gnh_f_numflux(n + 1, static_cast<int>(nfp), static_cast<int>(ne), ff.data());
        const std::string panel = " panel " + std::to_string(c.mesh.LocalMesh(n).PanelID());
        for (size_t v = 0; v < 5; ++v) {
            const char* const name[5] = {"DDENS", "DRHOT", "MOMZ", "MOMX", "MOMY"};  // kPrgVar*
            Diff d;
            for (size_t ke = 0; ke < ne; ++ke) {
                d.Add(dflux.HostData() + nfp * (v + 5 * ke), ff.data() + nfp * (v + 5 * ke), nfp);
            }
            d.CheckTol(opt.name + ": numflux " + name[v] + panel, 1.0e-13, c.proc.comm);
        }

        c.WithOp([&](const auto& op) {
            const auto call = [&](auto& scheme) {
                scheme.CalTend(views(n),
                               {prg, hyd, L(DPRES), L(DPhydDx), L(DPhydDy), L(Rtot), L(CPtot), cor.Local(n),
                                {L(DENS_tp), L(MOMX_tp), L(MOMY_tp), L(MOMZ_tp), L(RHOT_tp), L(RHOH_p)}},
                               op);
            };
            opt.hevi ? call(hevi) : call(heve);
        });
        felib_cmp_gnh_f_cal_tend(n + 1);
    }
    for (int i = 0; i < 5; ++i) CompareField(c, DT + i, std::string("cal_tend ") + kPrgName[i], 1.0e-12);

    for (const Real impl_fac : {0.0, 0.2}) {
        if (!opt.hevi) break;
        for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
            const auto L = [&](int i) -> const nh::LocalMeshField3D& { return c.F(i).Local(n); };
            const auto V = [&](int i) { return c.F(Q0 + i).Local(n).DeviceData().val; };
            hevi.Implicit().Release();
            hevi.Implicit().CalVi(views(n),
                                  {{L(DDENS), L(MOMX), L(MOMY), L(MOMZ), L(DRHOT)},
                                   {L(DENS_hyd), L(PRES_hyd), L(THERM_hyd)},
                                   {V(0), V(1), V(2), V(3), V(4)}, L(Rtot), L(CVtot), L(CPtot)},
                                  impl_fac);
            felib_cmp_gnh_f_cal_vi(n + 1, impl_fac, 1.0);
        }
        for (int i = 0; i < 5; ++i) {
            CompareField(c, DT + i, "cal_vi impl_fac = " + std::to_string(impl_fac) + " " + kPrgName[i], 1.0e-11);
        }
    }
    CompareTracer(c);
    felib_cmp_gnh_f_final();
}

// ---------------------------------------------------------------------------

//! The metrics of the terrain-following coordinate over a mountain.
void SetTopography(Case& c)
{
    const auto& mesh2 = c.mesh.MeshCubedSphere2D();
    MeshField2D topo("topo", "m", mesh2);
    for (int n = 0; n < mesh2.LocalMeshNum(); ++n) {
        const auto lon = mesh2.LocalMesh(n).lon(), lat = mesh2.LocalMesh(n).lat();
        const auto v = topo.Local(n).val();
        for (size_t ke = 0; ke < lon.extent(1); ++ke) {
            for (size_t p = 0; p < lon.extent(0); ++p) {
                v(p, ke) =
                    500.0 * std::exp(2.0 * (std::cos(lat(p, ke) - 0.6) * std::cos(0.5 * (lon(p, ke) - 0.9)) - 1.0));
            }
        }
    }
    topo.UpdateDevice();
    FElib::data::MeshFieldCommCubedSphereDom2D comm2(c.proc.comm, 1, 0, 0, mesh2);
    comm2.Put({&topo}, 0);
    comm2.Exchange();
    comm2.Get({&topo}, 0);
    topo.UpdateHost();
    MeshField3D GsqrtV("GsqrtV", "1", c.mesh), zlev("zlev", "m", c.mesh), G13("G13", "1", c.mesh),
        G23("G23", "1", c.mesh);
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        vc::GetMetric(G13.Local(n).val(), G23.Local(n).val(), zlev.Local(n).val(), GsqrtV.Local(n).val(),
                      topo.Local(n).val(), kZTop, vc::kTerrainFollowingID, c.mesh.LocalMesh(n), mesh2.LocalMesh(n));
    }
    // G13 and G23 in the halo of the lateral faces are not used by the dynamical core (nz = 0)
    FElib::data::MeshFieldCommCubedSphereDom3D comm3(c.proc.comm, 4, 0, 0, c.mesh);
    const std::vector<MeshField3D*> all = {&GsqrtV, &zlev, &G13, &G23};
    for (auto* x : all) x->UpdateDevice();
    comm3.Put({&GsqrtV, &zlev, &G13, &G23}, 0);
    comm3.Exchange();
    comm3.Get({&GsqrtV, &zlev, &G13, &G23}, 0);
    for (auto* x : all) x->UpdateHost();
    c.SetVCoord(GsqrtV, zlev, G13, G23);
}

void SetInitialState(Case& c)
{
    const auto& k = Const();
    const Real T0 = 300.0, H = k.Rdry * T0 / k.GRAV, u0 = 20.0;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto& lc = c.mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const auto h2d = c.elem.IndexH2Dto3D();
        const auto lon = lc.lon2D(), lat = lc.lat2D();
        const auto z = lc.zlev();
        const FElib::common::CubedSphereCoordCnv cnv(lc.PanelID());
        const auto V = [&](int id) { return c.F(id).Local(n).val(); };
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            const size_t ke2 = static_cast<size_t>(lc.EMap3Dto2D()(ke));
            for (size_t p = 0; p < static_cast<size_t>(c.np); ++p) {
                const size_t h = static_cast<size_t>(h2d(p));
                const Real phyd = k.PRE00 * std::exp(-z(p, ke) / H), dens = phyd / (k.Rdry * T0);
                V(PRES_hyd)(p, ke) = phyd;
                V(DENS_hyd)(p, ke) = dens;
                V(PRES_hyd_ref)(p, ke) = k.PRE00 * std::exp(-pos(p, ke, 2) / H);
                V(THERM_hyd)(p, ke) = k.PRE00 / k.Rdry * std::pow(phyd / k.PRE00, k.CVdry / k.CPdry);
                V(Rtot)(p, ke) = k.Rdry;
                V(CVtot)(p, ke) = k.CVdry;
                V(CPtot)(p, ke) = k.CPdry;
                const Real cc = std::cos(lat(h, ke2)) * std::cos(lon(h, ke2) - 0.8);
                V(DRHOT)(p, ke) = dens * 3.0 * std::exp(4.0 * (cc - 1.0)) * std::sin(3.14159 * pos(p, ke, 2) / kZTop);
                const auto uv =
                    cnv.LonLat2CSVec(pos(p, ke, 0), pos(p, ke, 1), 1.0,
                                     {u0 * std::cos(lat(h, ke2)), 5.0 * std::cos(lat(h, ke2))}, lat(h, ke2));
                // the conversion uses the radius of Const
                V(MOMX)(p, ke) = dens * uv.v1 * k.RADIUS / c.radius;
                V(MOMY)(p, ke) = dens * uv.v2 * k.RADIUS / c.radius;
            }
        }
    }
    for (auto& x : c.f) x.UpdateDevice();
}

void CompareSteps(const Opt& opt, const ProcContext& proc)
{
    Case c(opt, proc);
    fd::DriverNonhydro3DParams p;
    p.eqs_type = opt.hevi ? "GLOBALNONHYDRO3D_HEVI" : "GLOBALNONHYDRO3D_HEVE";
    p.tint_type = opt.hevi ? "IMEX_ARK324" : "ERK_SSP_4s3o";
    p.dt = opt.hevi ? 2.0 : 0.5;
    p.modal_filter_flag = true;
    // Fortran does not reuse the LU factors of (DENS, MOMZ, RHOT) if p_v /= p_h, and over a
    // topography the reuse changes the results (the matrix depends on MOMX and MOMY).
    p.vi_reuse_lu = opt.ph == opt.pv;
    p.mf_h = {2.0 / 3.0, 1.0, 16};
    p.mf_v = {2.0 / 3.0, 1.0, 16};
    for (const int b : {4, 5}) {  // bottom, top
        p.bnd.vel_bc[static_cast<size_t>(b)] = "SLIP";
        p.bnd.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
    }
    if (!c.InitFortran(p.dt, true)) return;
    SetTopography(c);
    SetInitialState(c);
    c.CopyToFortran(0, Q0);

    fd::AtmDynDGMDriverNonhydro3D drv(proc, c.mesh, c.Op(), p);
    fd::PrgVars prg{c.F(DDENS), c.F(MOMX), c.F(MOMY), c.F(MOMZ), c.F(DRHOT)};
    fd::AuxVars aux{c.F(PRES_hyd), c.F(DENS_hyd), c.F(THERM_hyd), c.F(PRES_hyd_ref),
                    c.F(PRES),     c.F(Rtot),     c.F(CVtot),     c.F(CPtot)};
    const fd::PhyTends tp{c.F(DENS_tp), c.F(MOMX_tp), c.F(MOMY_tp), c.F(MOMZ_tp), c.F(RHOT_tp), c.F(RHOH_p)};
    MeshField2D cor("CORIOLIS", "1/s", c.mesh.Mesh2D());
    drv.SetHydrostaticState(aux);
    felib_cmp_gnh_f_hydrostatic();
    for (const int id : {DPhydDx, DPhydDy}) {
        const MeshField3D& src = id == DPhydDx ? drv.DPhydDx() : drv.DPhydDy();
        for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
            const Real* const s = src.Local(n).DeviceData().val.data();
            Real* const d = c.F(id).Local(n).DeviceData().val.data();
            FElib::utility::ParallelFor(c.Len(n), [=](size_t i) { d[i] = s[i]; });
        }
        FElib::utility::Fence();
        CompareField(c, id, id == DPhydDx ? "DPhydDx" : "DPhydDy", 1.0e-10);
    }
    int done = 0;
    for (const int nstep : {1, 20}) {
        for (; done < nstep; ++done) {
            drv.Update(prg, aux, tp, cor);
            felib_cmp_gnh_f_step(1);
        }
        for (int i = 0; i < 5; ++i) {
            CompareField(c, i, "step " + std::to_string(nstep) + " " + kPrgName[i], 1.0e-10);
        }
        CompareField(c, PRES, "step " + std::to_string(nstep) + " PRES", 1.0e-13);
    }
    felib_cmp_gnh_f_final();
}

}  // namespace

int main()
{
    const ProcContext proc = FElib::common::ScaleSetup("compare_global_nonhydro3d", "test.conf");
    FElib::common::ConstSyncFromFortran();
    const int ret = FElib::common::RunScaleMain("compare_global_nonhydro3d", [&] {
        return RunTestMain("compare_global_nonhydro3d", [&] {
            if (6 % proc.nprocs != 0) {
                Check(false, "run with 1, 2, 3 or 6 processes");
                return;
            }
            for (const bool hevi : {false, true}) {
                const std::string s = hevi ? "HEVI" : "HEVE";
                for (const Opt& o :
                     {Opt{s + " tensor-product", 3, 3, true, hevi}, Opt{s + " general", 3, 2, false, hevi}}) {
                    if (proc.nprocs == 1) {
                        CompareTendencies(o, proc, 100.0);
                        // without the pressure terms, which are much larger than the others in MOMX and MOMY
                        Opt o2 = o;
                        o2.name += " (DPRES ~ 0)";
                        CompareTendencies(o2, proc, 1.0e-6);
                    }
                    CompareSteps(o, proc);
                }
            }
        });
    });
    FElib::common::ScaleFinalize();
    return ret;
}
