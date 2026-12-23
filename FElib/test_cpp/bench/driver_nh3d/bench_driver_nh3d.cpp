/*
 * @par Description
 * Performance of the C++ driver of the regional nonhydrostatic 3D dynamical core
 * (fluid_dyn_solver::AtmDynDGMDriverNonhydro3D, RHOT HEVE) on the inertia gravity
 * wave, for the comparison with the Fortran model scale-dg
 * (model/atm_nonhydro3d/test/case/inertia_gravity_wave) by the PROF items of
 * SCALE (S4d). A small C++ main until the model framework is ported (S5).
 *
 * The configuration follows run.conf of the test case: ERK_SSP_4s3o, dt = 0.25 s,
 * SLIP / ADIABATIC on all the boundaries, the Coriolis parameter f0 + beta y, the
 * initial state of mod_user.F90 (the potential temperature at the nodes). The size of
 * an element is that of the test case (100 km / 12 horizontally, 10 km / 4
 * vertically), and the domain grows with the number of elements, centered at x = y = 0.
 * As in the model, NeX and NeY are numbers of elements per process (one local mesh
 * per process), and the domain is not periodic.
 *
 * The PROF items (written to the LOG file at the end, PROF_rap_level of the
 * configuration file) are those of the driver (level 2) and
 *   ATM_DYN_update   one step of the driver (level 1, as in mod_atmos_dyn.F90)
 *   BENCH_setup      the mesh, the initial state and the driver (level 1)
 * With PROF_rap_level = 1, the driver does not wait for the device at its items.
 *
 * Usage: bench_driver_nh3d [options] (mpiexec -n NprcX*NprcY)
 *   --nex N --ney N --nez N   elements per process in x, y and the elements in z (6 6 4)
 *   --nprcx N --nprcy N       processes in x and y (1 1)
 *   --ph N --pv N             polynomial orders (7 7)
 *   --op tensorprod|general   element operation (tensorprod)
 *   --filter                  modal filter (2/3, 36, 16 in both directions)
 *   --nstep N                 number of steps (100)
 *   --conf FILE               configuration file of ScaleSetup (bench.conf)
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "common/scale_proc_context.hpp"
#include "common/scale_prof.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

namespace cm = FElib::common;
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

const char* kWhere = "bench_driver_nh3d";

// the experiment (inertia_gravity_wave: init.conf, run.conf)
constexpr Real kDxElem = 100.0e3 / 12.0, kDzElem = 10.0e3 / 4.0;
constexpr Real kDt = 0.25;
constexpr Real kBVFreq = 1.0e-2, kTheta0 = 300.0, kDTheta = 0.01;
constexpr Real kXc = 0.0, kYc = 0.0, kRx = 5.0e3, kRy = 5.0e3;
constexpr Real kF0 = 1.0312445296824608e-4, kBeta = 1.6185982114610089e-11, kY0 = 0.0;

struct Options {
    int nex = 6, ney = 6, nez = 4, nprcx = 1, nprcy = 1, ph = 7, pv = 7, nstep = 100;
    bool tensorprod = true, filter = false;
    std::string conf = "bench.conf";
};

Options Parse(int argc, char** argv)
{
    Options o;
    auto next = [&](int& i) -> std::string {
        if (i + 1 >= argc) throw std::invalid_argument(std::string("missing value of ") + argv[i]);
        return argv[++i];
    };
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--nex") o.nex = std::stoi(next(i));
        else if (a == "--ney") o.ney = std::stoi(next(i));
        else if (a == "--nez") o.nez = std::stoi(next(i));
        else if (a == "--nprcx") o.nprcx = std::stoi(next(i));
        else if (a == "--nprcy") o.nprcy = std::stoi(next(i));
        else if (a == "--ph") o.ph = std::stoi(next(i));
        else if (a == "--pv") o.pv = std::stoi(next(i));
        else if (a == "--nstep") o.nstep = std::stoi(next(i));
        else if (a == "--filter") o.filter = true;
        else if (a == "--conf") o.conf = next(i);
        else if (a == "--op") {
            const std::string v = next(i);
            if (v != "tensorprod" && v != "general") throw std::invalid_argument("--op: tensorprod or general");
            o.tensorprod = (v == "tensorprod");
        } else {
            throw std::invalid_argument("unknown option " + a);
        }
    }
    return o;
}

//! The conf file name is needed before ScaleSetup (the other options are parsed later).
std::string ConfName(int argc, char** argv)
{
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--conf") return argv[i + 1];
    }
    return "bench.conf";
}

enum Prg { DDENS, MOMX, MOMY, MOMZ, DRHOT, kNumPrg };
enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd_ref, PRES, Rtot, CVtot, CPtot, kNumAux };

struct State {
    std::vector<MeshField3D> prg, aux, tp;
    MeshField2D coriolis;
    MeshField3D dpres0;

    explicit State(const MeshCubeDom3D& mesh) : coriolis("CORIOLIS", "1/s", mesh.MeshRect2D()), dpres0("DPRES", "Pa", mesh)
    {
        const char* pn[kNumPrg] = {"DDENS", "MOMX", "MOMY", "MOMZ", "DRHOT"};
        const char* an[kNumAux] = {"PRES_hyd", "DENS_hyd", "THERM_hyd", "PRES_hyd_ref", "PRES", "Rtot", "CVtot", "CPtot"};
        for (int i = 0; i < kNumPrg; ++i) prg.emplace_back(pn[i], "1", mesh);
        for (int i = 0; i < kNumAux; ++i) aux.emplace_back(an[i], "1", mesh);
        for (int i = 0; i < 6; ++i) tp.emplace_back("tp" + std::to_string(i), "1", mesh);
    }

    //! The initial state of the inertia gravity wave (as compare_nh3d_igw).
    void MkInit(const MeshCubeDom3D& mesh, Real zmax)
    {
        const auto& c = cm::Const();
        fd::hydrostatic::CalcBasicStateConstBVFreq(aux[DENS_hyd], aux[PRES_hyd], kBVFreq, kTheta0, c.PRE00);
        aux[DENS_hyd].UpdateHost();
        aux[PRES_hyd].UpdateHost();
        const Real rovcp = c.Rdry / c.CPdry;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const auto pos = lc.pos_en();
            const auto ph = aux[PRES_hyd].Local(n).val(), rh = aux[DENS_hyd].Local(n).val();
            auto dd = prg[DDENS].Local(n).val();
            auto rt = aux[Rtot].Local(n).val(), cv = aux[CVtot].Local(n).val(), cp = aux[CPtot].Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t q = 0; q < pos.extent(0); ++q) {
                    const Real x = pos(q, ke, 0), y = pos(q, ke, 1), z = pos(q, ke, 2);
                    const Real pt = kTheta0 * std::exp(kBVFreq * kBVFreq / c.GRAV * z) +
                                    kDTheta * std::sin(c.PI * z / zmax) /
                                        (1.0 + ((x - kXc) / kRx) * ((x - kXc) / kRx) +
                                         ((y - kYc) / kRy) * ((y - kYc) / kRy));
                    dd(q, ke) = ph(q, ke) / (c.Rdry * pt * std::pow(ph(q, ke) / c.PRE00, rovcp)) - rh(q, ke);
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
        nh::CalcPressure(aux[PRES], dpres0, prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[DRHOT], aux[PRES_hyd],
                         aux[DENS_hyd], aux[THERM_hyd], aux[Rtot], aux[CVtot], aux[CPtot], false);
    }

    fd::PrgVars Prg() { return {prg[DDENS], prg[MOMX], prg[MOMY], prg[MOMZ], prg[DRHOT]}; }
    fd::AuxVars AuxV()
    {
        return {aux[PRES_hyd], aux[DENS_hyd], aux[THERM_hyd], aux[PRES_hyd_ref], aux[PRES], aux[Rtot], aux[CVtot],
                aux[CPtot]};
    }
    fd::PhyTends Tp() const { return {tp[0], tp[1], tp[2], tp[3], tp[4], tp[5]}; }
};

//! max |f| over the interior of all processes (NaN is propagated).
Real MaxAbs(const MeshCubeDom3D& mesh, const MeshField3D& f, MPI_Comm comm)
{
    double m = 0.0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto v = f.Local(n).val();
        const size_t len = v.extent(0) * static_cast<size_t>(mesh.LocalMesh(n).Ne());
        for (size_t i = 0; i < len; ++i) {
            const double a = std::abs(v.data()[i]);
            if (!(a <= m)) m = a;  // NaN wins
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &m, 1, MPI_DOUBLE, MPI_MAX, comm);
    return m;
}

template <typename Op>
void Run(const Options& o, const cm::ProcContext& proc)
{
    std::unique_ptr<HexahedralElement> elem;
    std::unique_ptr<MeshCubeDom3D> mesh;
    std::unique_ptr<State> st;
    std::unique_ptr<Op> op;
    std::unique_ptr<fd::AtmDynDGMDriverNonhydro3D> drv;
    const Real lx = kDxElem * o.nex * o.nprcx, ly = kDxElem * o.ney * o.nprcy, zmax = kDzElem * o.nez;
    {
        cm::ProfScope prof("BENCH_setup", 1);
        elem = std::make_unique<HexahedralElement>(o.ph, o.pv, true);
        mesh = std::make_unique<MeshCubeDom3D>(o.nex * o.nprcx, o.ney * o.nprcy, o.nez, -0.5 * lx, 0.5 * lx, -0.5 * ly,
                                               0.5 * ly, 0.0, zmax, false, false, false, *elem, 1, o.nprcx, o.nprcy,
                                               proc.nprocs, proc.myrank);
        st = std::make_unique<State>(*mesh);
        st->MkInit(*mesh, zmax);
        fd::DriverNonhydro3DParams params;
        params.dt = kDt;
        params.tint_type = "ERK_SSP_4s3o";
        params.modal_filter_flag = o.filter;
        params.mf_h = {2.0 / 3.0, 36.0, 16};
        params.mf_v = {2.0 / 3.0, 36.0, 16};
        for (int b = 0; b < fd::kDomBndNum; ++b) {
            params.bnd.vel_bc[static_cast<size_t>(b)] = "SLIP";
            params.bnd.thermal_bc[static_cast<size_t>(b)] = "ADIABATIC";
        }
        op = std::make_unique<Op>(*elem);
        drv = std::make_unique<fd::AtmDynDGMDriverNonhydro3D>(proc, *mesh, op.get(), params);
        auto aux = st->AuxV();
        drv->SetHydrostaticState(aux);
    }

    auto prg = st->Prg();
    auto aux = st->AuxV();
    const auto tp = st->Tp();
    const double t0 = MPI_Wtime();
    for (int i = 0; i < o.nstep; ++i) {
        cm::ProfScope prof("ATM_DYN_update", 1);
        drv->Update(prg, aux, tp, st->coriolis);
    }
    FElib::utility::FenceAll();
    const double elapsed = MPI_Wtime() - t0;

    for (auto& f : st->prg) f.UpdateHost();
    const Real wmax = MaxAbs(*mesh, st->prg[MOMZ], proc.comm);
    std::ostringstream os;
    os << "nstep = " << o.nstep << ", elapsed = " << elapsed << " s (" << elapsed / o.nstep * 1e3
       << " ms/step), max |MOMZ| = " << wmax;
    cm::LogInfo(kWhere, os.str());
    if (proc.ismaster) std::cout << os.str() << "\n";
    if (!std::isfinite(wmax)) throw std::runtime_error("the state is not finite");
}

}  // namespace

int main(int argc, char** argv)
{
    const cm::ProcContext proc = cm::ScaleSetup(kWhere, ConfName(argc, argv));
    cm::ConstSyncFromFortran();
    const int ret = cm::RunScaleMain(kWhere, [&] {
        const Options o = Parse(argc, argv);
        if (o.nprcx * o.nprcy != proc.nprocs) {
            throw std::invalid_argument("nprcx * nprcy must be the number of processes");
        }
        std::ostringstream os;
        os << "NeX = " << o.nex << ", NeY = " << o.ney << " (per process), NeZ = " << o.nez << ", NprcX = " << o.nprcx
           << ", NprcY = " << o.nprcy << ", p_h = " << o.ph << ", p_v = " << o.pv
           << ", op = " << (o.tensorprod ? "TensorProd3D" : "General") << ", filter = " << o.filter
           << ", PROF_rap_level = " << cm::ProfRapLevel();
        cm::LogInfo(kWhere, os.str());
        if (proc.ismaster) std::cout << os.str() << "\n";
        if (o.tensorprod) {
            Run<ElementOperationTensorProd3D>(o, proc);
        } else {
            Run<ElementOperationGeneral>(o, proc);
        }
        cm::ProfReport();
    });
    cm::ScaleFinalize();
    return ret;
}
