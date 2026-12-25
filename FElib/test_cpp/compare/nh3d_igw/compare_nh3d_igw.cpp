/*
 * @par Description
 * Comparison with the Fortran version of the driver of the regional
 * nonhydrostatic 3D dynamical core (fluid_dyn_solver::AtmDynDGMDriverNonhydro3D,
 * RHOT HEVE), on the inertia gravity wave of
 * model/atm_nonhydro3d/test/case/inertia_gravity_wave, with a C++ main program.
 * The Fortran side is a mini-driver assembled from the Fortran parts
 * (compare_nh3d_igw_f.F90, bind(C)), which follows AtmDynDGMDriver_nonhydro3d_update.
 * Two stages:
 *  1. the initial states made independently on each side (C++:
 *     hydrostatic::CalcBasicStateConstBVFreq, CalcThermPhyd, CalcPressure; Fortran:
 *     hydrostatic_calc_basicstate_constBVFreq, calc_therm_phyd, calc_pressure), with
 *     the potential temperature evaluated at the nodes on both sides;
 *  2. the dynamics from the same arrays: the C++ initial state is copied to the
 *     Fortran side, then DPhydDx, DPhydDy (SetHydrostaticState) and the prognostic
 *     variables and PRES after 1 and kNstep steps are compared.
 * The differences are max |C++ - Fortran| / max |Fortran| over the interior
 * elements (of all processes). With the environment variable CMP_VERBOSE set,
 * max |C++ - Fortran| and max |Fortran| are also printed.
 * The box is [-50, 50] km x [-50, 50] km x [0, 10] km, 4 x 4 x 4 elements, the
 * boundaries SLIP / ADIABATIC (test.conf; the configuration file of ScaleSetup, read
 * by the Fortran AtmDynBnd), dt = 0.25 s, ERK_SSP_4s3o, the Coriolis parameter
 * f0 + beta y. Cases (run on one process):
 *  a. tensor-product operator, p = 7, closed box, 2 x 2 local meshes, no filter;
 *  b. a with the modal filter;
 *  c. a, periodic in x and y;
 *  d. general operator, p_h = 5, p_v = 3, with the modal filter;
 *  f. d without the filter and with the sponge layer (strong damping of the three
 *     components of the momentum above 4 km);
 * and on four processes (2 x 2, one local mesh each):
 *  e. a.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

extern "C" {
void felib_cmp_igw_f_init(int porder_h, int porder_v, int tensorprod, int NeGX, int NeGY, int NeGZ, double xmin,
                          double xmax, double ymin, double ymax, double zmin, double zmax, int perx, int pery,
                          int nlocal, int nprcx, int nprcy, int nproc, int myrank, double dt, int filter, int sponge,
                          double etac_h, double alpha_h, int ord_h, double etac_v, double alpha_v, int ord_v,
                          int* ok);
void felib_cmp_igw_f_final();
void felib_cmp_igw_f_sizes(int lcdomID, int* Np, int* Ne, int* NeA, int* Np2D, int* Ne2D, int* NeA2D);
void felib_cmp_igw_f_mkinit(double bv_freq, double theta0, double dtheta, double x_c, double y_c, double r_x,
                            double r_y, double f0, double beta, double y0);
void felib_cmp_igw_f_get(int lcdomID, int id, int Np, int NeA, double* v);
void felib_cmp_igw_f_set(int lcdomID, int id, int Np, int NeA, const double* v);
void felib_cmp_igw_f_get2d(int lcdomID, int Np2D, int NeA2D, double* v);
void felib_cmp_igw_f_set2d(int lcdomID, int Np2D, int NeA2D, const double* v);
void felib_cmp_igw_f_set_hydrostatic();
void felib_cmp_igw_f_step(int nstep);
}

using namespace FElib::test;
using FElib::common::Const;
using FElib::common::ProcContext;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
using Real = double;
using std::size_t;

namespace {

// --- the experiment (inertia_gravity_wave: init.conf, run.conf) ---------------
constexpr Real kXmin = -50.0e3, kXmax = 50.0e3, kZmin = 0.0, kZmax = 10.0e3;
constexpr int kNeG[3] = {4, 4, 4};
constexpr Real kDt = 0.25;
constexpr int kNstep = 20;
constexpr Real kBVFreq = 1.0e-2, kTheta0 = 300.0, kDTheta = 0.01;
constexpr Real kXc = 0.0, kYc = 0.0, kRx = 5.0e3, kRy = 5.0e3;
constexpr Real kF0 = 1.0312445296824608e-4, kBeta = 1.6185982114610089e-11, kY0 = 0.0;
const fd::SpongeLayerParams kSponge{2.0, 4.0e3, -1, true};  // as test.conf
const FElib::element::ModalFilterParams kMFh{2.0 / 3.0, 36.0, 16}, kMFv{2.0 / 3.0, 36.0, 16};

// IDs of the fields: the same as in compare_nh3d_igw_f.F90
enum Prg { DDENS, MOMX, MOMY, MOMZ, DRHOT, kNumPrg };
enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd_ref, PRES, Rtot, CVtot, CPtot, kNumAux };
constexpr int kAuxID0 = kNumPrg;  // Fortran ID of aux[0]
constexpr int kDPRES_ID = 13, kDPhydDx_ID = 14, kDPhydDy_ID = 15;
const char* kPrgName[kNumPrg] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT"};
const char* kAuxName[kNumAux] = {"PRES_hyd", "DENS_hyd", "THERM_hyd", "PRES_hyd_ref",
                                 "PRES",     "Rtot",     "CVtot",     "CPtot"};

struct Spec {
    std::string name;
    int ph, pv;
    bool tensorprod, filter, periodic;
    int NprcX, NprcY, NLocal;  // the tiles: NLocal local meshes per process
    bool sponge = false;
};

// Tolerances of the differences (common to the cases). A difference is
// max |C++ - Fortran| / max |Fortran| over the interior, except for the fields that are
// zero up to rounding errors in the initial state, DPRES (divided by max |PRES|) and
// DPhydDx, DPhydDy (divided by max DENS_hyd * GRAV, the vertical gradient of PRES_hyd).
// The perturbation of the inertia gravity wave is small (DTHETA = 0.01 K): the rounding
// errors of the hydrostatic state (PRES ~ 1e5 Pa) enter the tendencies of the momentum as
// about 1e-14 kg/m2/s per step, which is 1e-10 - 1e-6 of the momentum in the first steps.
constexpr Real kTolInit = 1e-13;        //< the hydrostatic state, PRES, DPRES, DPhydDx, CORIOLIS
constexpr Real kTolInitDDENS = 1e-9;    //< DDENS = DENS - DENS_hyd (max |DDENS| ~ 2e-5 DENS_hyd)
// DDENS, MOMX, MOMY, MOMZ, DRHOT, PRES after 1 step and after kNstep steps
constexpr Real kTolStep1[6] = {1e-10, 1e-4, 1e-4, 1e-7, 1e-6, 1e-14};
constexpr Real kTolStepN[6] = {1e-9, 1e-7, 1e-7, 1e-8, 1e-8, 1e-14};

std::string Str(Real v)
{
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << v;
    return os.str();
}

//! The C++ side: the mesh and the fields of the dynamical core.
struct Case {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    std::vector<MeshField3D> prg, aux, tp;
    MeshField2D coriolis;
    MeshField3D dpres0;  //< DPRES of the initial state (the driver keeps its own DPRES)

    Case(const Spec& s, const ProcContext& proc)
        : elem(s.ph, s.pv, true),
          mesh(kNeG[0], kNeG[1], kNeG[2], kXmin, kXmax, kXmin, kXmax, kZmin, kZmax, s.periodic, s.periodic, false,
               elem, s.NLocal, s.NprcX, s.NprcY, proc.nprocs, proc.myrank),
          coriolis("CORIOLIS", "1/s", mesh.MeshRect2D()),
          dpres0("DPRES", "Pa", mesh)
    {
        for (int i = 0; i < kNumPrg; ++i) prg.emplace_back(kPrgName[i], "1", mesh);
        for (int i = 0; i < kNumAux; ++i) aux.emplace_back(kAuxName[i], "1", mesh);
        for (int i = 0; i < 6; ++i) tp.emplace_back("tp" + std::to_string(i), "1", mesh);
    }

    fd::PrgVars Prg() { return {prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[DRHOT]}; }
    fd::AuxVars AuxV()
    {
        return {aux[PRES_hyd], aux[DENS_hyd], aux[THERM_hyd], aux[PRES_hyd_ref], aux[PRES], aux[Rtot], aux[CVtot],
                aux[CPtot]};
    }
    fd::PhyTends Tp() const { return {tp[0], tp[1], tp[2], tp[3], tp[4], tp[5]}; }

    //! The initial state of the inertia gravity wave (as felib_cmp_igw_f_mkinit).
    void MkInit()
    {
        const auto& c = Const();
        fd::hydrostatic::CalcBasicStateConstBVFreq(aux[DENS_hyd], aux[PRES_hyd], kBVFreq, kTheta0, c.PRE00);
        aux[DENS_hyd].UpdateHost();
        aux[PRES_hyd].UpdateHost();
        const Real rovcp = c.Rdry / c.CPdry;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const size_t np = pos.extent(0), ne = static_cast<size_t>(lc.Ne());
            const auto ph = aux[PRES_hyd].Local(n).val(), rh = aux[DENS_hyd].Local(n).val();
            auto dd = prg[DDENS].Local(n).val();
            auto rt = aux[Rtot].Local(n).val(), cv = aux[CVtot].Local(n).val(), cp = aux[CPtot].Local(n).val();
            for (size_t ke = 0; ke < ne; ++ke) {
                for (size_t q = 0; q < np; ++q) {
                    const Real x = pos(q, ke, 0), y = pos(q, ke, 1), z = pos(q, ke, 2);
                    const Real pt = kTheta0 * std::exp(kBVFreq * kBVFreq / c.GRAV * z) +
                                    kDTheta * std::sin(c.PI * z / (kZmax - kZmin)) /
                                        (1.0 + ((x - kXc) / kRx) * ((x - kXc) / kRx) +
                                         ((y - kYc) / kRy) * ((y - kYc) / kRy));
                    const Real dens = ph(q, ke) / (c.Rdry * pt * std::pow(ph(q, ke) / c.PRE00, rovcp));
                    dd(q, ke) = dens - rh(q, ke);
                    rt(q, ke) = c.Rdry;
                    cv(q, ke) = c.CVdry;
                    cp(q, ke) = c.CPdry;
                }
            }
            const auto& lc2 = mesh.MeshRect2D().LocalMesh(n);
            const auto pos2 = lc2.pos_en();
            auto cor = coriolis.Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(lc2.Ne()); ++ke) {
                for (size_t q = 0; q < pos2.extent(0); ++q) cor(q, ke) = kF0 + kBeta * (pos2(q, ke, 1) - kY0);
            }
        }
        for (auto& f : prg) f.UpdateDevice();
        for (auto& f : aux) f.UpdateDevice();
        coriolis.UpdateDevice();
        nh::CalcThermPhyd(aux[THERM_hyd], aux[PRES_hyd], aux[DENS_hyd], false);
        nh::CalcPressure(aux[PRES], dpres0, prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[DRHOT],
                         aux[PRES_hyd], aux[DENS_hyd], aux[THERM_hyd], aux[Rtot], aux[CVtot], aux[CPtot], false);
    }

    void ToHost()
    {
        for (auto& f : prg) f.UpdateHost();
        for (auto& f : aux) f.UpdateHost();
        coriolis.UpdateHost();
        dpres0.UpdateHost();
    }
};

//! Sizes of a local mesh (Fortran side), checked against the C++ side.
struct Sizes {
    int np = 0, ne = 0, nea = 0, np2 = 0, ne2 = 0, nea2 = 0;
};

Sizes GetSizes(const Case& c, int n)
{
    Sizes s;
    felib_cmp_igw_f_sizes(n, &s.np, &s.ne, &s.nea, &s.np2, &s.ne2, &s.nea2);
    const auto& lc = c.mesh.LocalMesh(n);
    const auto& lc2 = c.mesh.MeshRect2D().LocalMesh(n);
    if (s.np != c.elem.Np() || s.ne != lc.Ne() || s.nea != lc.NeA() || s.ne2 != lc2.Ne() || s.nea2 != lc2.NeA()) {
        throw std::runtime_error("the sizes of the local meshes differ between C++ and Fortran");
    }
    return s;
}

//! Accumulates max |C++ - Fortran| and max |Fortran| over the interior of the local
//! meshes, then reduces them over the processes.
class Diff {
   public:
    void Add(const double* cpp, const double* ftn, size_t n)
    {
        for (size_t i = 0; i < n; ++i) {
            d_ = std::max(d_, std::abs(cpp[i] - ftn[i]));
            m_ = std::max(m_, std::abs(ftn[i]));
        }
    }
    //! max |diff| / max |Fortran| (max |diff| if the Fortran field is 0), over comm.
    Real Rel(MPI_Comm comm, Real scale = 0.0) const
    {
        double v[2] = {d_, m_};
        MPI_Allreduce(MPI_IN_PLACE, v, 2, MPI_DOUBLE, MPI_MAX, comm);
        if (std::getenv("CMP_VERBOSE")) std::cout << "    [max|diff| " << v[0] << ", max|F| " << v[1] << "]\n";
        if (scale > 0.0) return v[0] / scale;
        return v[1] > 0.0 ? v[0] / v[1] : v[0];
    }

   private:
    double d_ = 0.0, m_ = 0.0;
};

//! Compares a 3D field of the C++ side with the field id of the Fortran side (interior).
Real Compare3D(const Case& c, const MeshField3D& f, int id, MPI_Comm comm, Real scale = 0.0)
{
    Diff d;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const Sizes s = GetSizes(c, n);
        std::vector<double> ftn(static_cast<size_t>(s.np) * static_cast<size_t>(s.nea));
        felib_cmp_igw_f_get(n, id, s.np, s.nea, ftn.data());
        d.Add(f.Local(n).val().data(), ftn.data(), static_cast<size_t>(s.np) * static_cast<size_t>(s.ne));
    }
    return d.Rel(comm, scale);
}

Real CompareCoriolis(const Case& c, MPI_Comm comm)
{
    Diff d;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const Sizes s = GetSizes(c, n);
        std::vector<double> ftn(static_cast<size_t>(s.np2) * static_cast<size_t>(s.nea2));
        felib_cmp_igw_f_get2d(n, s.np2, s.nea2, ftn.data());
        d.Add(c.coriolis.Local(n).val().data(), ftn.data(), static_cast<size_t>(s.np2) * static_cast<size_t>(s.ne2));
    }
    return d.Rel(comm);
}

//! Copies the whole arrays (with the halos) of the C++ state to the Fortran side.
void CopyToFortran(const Case& c)
{
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const Sizes s = GetSizes(c, n);
        for (int i = 0; i < kNumPrg; ++i) {
            felib_cmp_igw_f_set(n, i, s.np, s.nea, c.prg[static_cast<size_t>(i)].Local(n).val().data());
        }
        for (int i = 0; i < kNumAux; ++i) {
            felib_cmp_igw_f_set(n, kAuxID0 + i, s.np, s.nea, c.aux[static_cast<size_t>(i)].Local(n).val().data());
        }
        felib_cmp_igw_f_set(n, kDPRES_ID, s.np, s.nea, c.dpres0.Local(n).val().data());
        felib_cmp_igw_f_set2d(n, s.np2, s.nea2, c.coriolis.Local(n).val().data());
    }
}

//! Compares the prognostic variables and PRES after the steps; returns the largest difference.
Real CompareState(const Case& c, const std::string& when, const Real (&tol)[6], MPI_Comm comm)
{
    Real dmax = 0.0;
    for (int i = 0; i <= kNumPrg; ++i) {
        const bool pres = (i == kNumPrg);
        const Real d = pres ? Compare3D(c, c.aux[PRES], kAuxID0 + PRES, comm)
                            : Compare3D(c, c.prg[static_cast<size_t>(i)], i, comm);
        Check(d <= tol[i], when + ": " + (pres ? "PRES" : kPrgName[i]) + " " + Str(d) + " (tol " + Str(tol[i]) + ")");
        dmax = std::max(dmax, d);
    }
    return dmax;
}

//! max |f| over the interior of all processes.
Real MaxAbs(const Case& c, const MeshField3D& f, MPI_Comm comm)
{
    double m = 0.0;
    for (int n = 0; n < c.mesh.LocalMeshNum(); ++n) {
        const auto v = f.Local(n).val();
        const size_t len = v.extent(0) * static_cast<size_t>(c.mesh.LocalMesh(n).Ne());
        for (size_t i = 0; i < len; ++i) m = std::max(m, std::abs(v.data()[i]));
    }
    MPI_Allreduce(MPI_IN_PLACE, &m, 1, MPI_DOUBLE, MPI_MAX, comm);
    return m;
}

template <typename Op>
void RunCase(const Spec& s, const ProcContext& proc)
{
    if (proc.ismaster) std::cout << "* " << s.name << "\n";
    const MPI_Comm comm = proc.comm;
    Case c(s, proc);

    int ok = 0;
    felib_cmp_igw_f_init(s.ph, s.pv, s.tensorprod ? 1 : 0, kNeG[0], kNeG[1], kNeG[2], kXmin, kXmax, kXmin, kXmax,
                         kZmin, kZmax, s.periodic ? 1 : 0, s.periodic ? 1 : 0, s.NLocal, s.NprcX, s.NprcY,
                         proc.nprocs, proc.myrank, kDt, s.filter ? 1 : 0, s.sponge ? 1 : 0, kMFh.etac,
                         kMFh.alpha, kMFh.order, kMFv.etac, kMFv.alpha, kMFv.order, &ok);
    Check(ok == 1, "Fortran mini-driver initialized");
    if (ok != 1) return;

    // 1. the initial states made on each side
    c.MkInit();
    c.ToHost();
    felib_cmp_igw_f_mkinit(kBVFreq, kTheta0, kDTheta, kXc, kYc, kRx, kRy, kF0, kBeta, kY0);
    {
        const int aux_ids[] = {PRES_hyd, DENS_hyd, THERM_hyd, PRES};
        for (const int i : aux_ids) {
            const Real d = Compare3D(c, c.aux[static_cast<size_t>(i)], kAuxID0 + i, comm);
            Check(d <= kTolInit, std::string("initial state: ") + kAuxName[i] + " " + Str(d));
        }
        const Real dd = Compare3D(c, c.prg[DDENS], DDENS, comm);
        Check(dd <= kTolInitDDENS, "initial state: DDENS " + Str(dd));
        const Real dp = Compare3D(c, c.dpres0, kDPRES_ID, comm, MaxAbs(c, c.aux[PRES], comm));
        Check(dp <= kTolInit, "initial state: DPRES (/ max |PRES|) " + Str(dp));
        const Real dc = CompareCoriolis(c, comm);
        Check(dc <= kTolInit, "initial state: CORIOLIS " + Str(dc));
    }

    // 2. the dynamics from the same arrays
    CopyToFortran(c);
    fd::DriverNonhydro3DParams params;
    params.dt = kDt;
    params.tint_type = "ERK_SSP_4s3o";
    params.modal_filter_flag = s.filter;
    params.sponge_layer_flag = s.sponge;
    params.sponge = kSponge;
    params.mf_h = kMFh;
    params.mf_v = kMFv;
    for (int b = 0; b < fd::kDomBndNum; ++b) {
        params.bnd.vel_bc[static_cast<size_t>(b)] = "SLIP";
        params.bnd.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
    }
    const Op op(c.elem);
    fd::AtmDynDGMDriverNonhydro3D drv(proc, c.mesh, &op, params);
    auto aux = c.AuxV();
    drv.SetHydrostaticState(aux);
    felib_cmp_igw_f_set_hydrostatic();
    {
        // the accessors are const (the driver owns the fields); only the host copies are refreshed
        auto& dx = const_cast<MeshField3D&>(drv.DPhydDx());
        auto& dy = const_cast<MeshField3D&>(drv.DPhydDy());
        dx.UpdateHost();
        dy.UpdateHost();
        const Real scale = MaxAbs(c, c.aux[DENS_hyd], comm) * Const().GRAV;
        const Real ddx = Compare3D(c, dx, kDPhydDx_ID, comm, scale);
        const Real ddy = Compare3D(c, dy, kDPhydDy_ID, comm, scale);
        Check(ddx <= kTolInit, "DPhydDx (/ max DENS_hyd * GRAV) " + Str(ddx));
        Check(ddy <= kTolInit, "DPhydDy (/ max DENS_hyd * GRAV) " + Str(ddy));
    }

    auto prg = c.Prg();
    const auto tp = c.Tp();
    drv.Update(prg, aux, tp, c.coriolis);
    felib_cmp_igw_f_step(1);
    c.ToHost();
    CompareState(c, "after 1 step", kTolStep1, comm);

    for (int i = 1; i < kNstep; ++i) drv.Update(prg, aux, tp, c.coriolis);
    felib_cmp_igw_f_step(kNstep - 1);
    c.ToHost();
    CompareState(c, "after " + std::to_string(kNstep) + " steps", kTolStepN, comm);

    felib_cmp_igw_f_final();
}

}  // namespace

int main()
{
    const ProcContext proc = FElib::common::ScaleSetup("compare_nh3d_igw", "test.conf");
    FElib::common::ConstSyncFromFortran();
    const int ret = FElib::common::RunScaleMain("compare_nh3d_igw", [&] {
        return RunTestMain("compare_nh3d_igw", [&] {
            if (proc.nprocs == 1) {
                RunCase<ElementOperationTensorProd3D>(
                    {"a. tensor-product, p = 7, closed box, 2 x 2 local meshes", 7, 7, true, false, false, 2, 2, 4},
                    proc);
                RunCase<ElementOperationTensorProd3D>(
                    {"b. a with the modal filter", 7, 7, true, true, false, 2, 2, 4}, proc);
                RunCase<ElementOperationTensorProd3D>(
                    {"c. a, periodic in x and y", 7, 7, true, false, true, 2, 2, 4}, proc);
                RunCase<ElementOperationGeneral>(
                    {"d. general, p_h = 5, p_v = 3, with the modal filter", 5, 3, false, true, false, 2, 2, 4},
                    proc);
                RunCase<ElementOperationGeneral>(
                    {"f. general, p_h = 5, p_v = 3, with the sponge layer", 5, 3, false, false, false, 2, 2, 4, true},
                    proc);
            } else if (proc.nprocs == 4) {
                RunCase<ElementOperationTensorProd3D>(
                    {"e. a over 4 processes (2 x 2)", 7, 7, true, false, false, 2, 2, 1}, proc);
            } else {
                Check(false, "run with 1 or 4 processes");
            }
        });
    });
    FElib::common::ScaleFinalize();
    return ret;
}
