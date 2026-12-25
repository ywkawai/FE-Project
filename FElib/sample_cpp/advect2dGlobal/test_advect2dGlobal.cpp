/*
 * @par Description
 * 2D linear advection on the sphere with the DG method (C++ version of
 * sample/advect2dGlobal/test_advect2dGlobal.f90).
 *
 *   dq/dt + [ d(Gsqrt q U)/dalpha + d(Gsqrt q V)/dbeta ] / Gsqrt = 0
 *   (equiangular gnomonic cubed-sphere projection), the flow given by VelTypeName (rigid-body-rot)
 *
 * Usage: mpiexec -n N ./test_advect2dGlobal test.conf   (N * NLocalMeshPerPrc = 6 n^2)
 *
 * The configuration file is the same as that of the Fortran version:
 *   PARAM_TEST        read by this program (common/scale_namelist)
 *   PARAM_TIME        read by the time manager of FElib (Fortran, C binding)
 *   PARAM_FILE_HISTORY, HISTORY_ITEM   read by the SCALE library
 *
 * Differences from the Fortran version:
 *  - InitCond_GalerkinProjFlag = .true. stops the program (Fortran: ignored).
 *  - The numerical errors are evaluated in neither version: PolyOrderErrorCheck and
 *    nstep_eval_error are read, but not used, and qexact is the initial q.
 *  - The unit of lon and lat in the history files is rad (Fortran: s-1).
 *  - NLocalMeshPerPrc is 6 / nprocs (at least 1) if it is not given (Fortran: not set).
 *
 * Note: as in the Fortran version, the velocity is converted from its (lon, lat)
 * components, which are not defined at the poles: it becomes 0 at a node at a pole. It is
 * correct for the flows that vanish there, but not for rigid-body-rot with a tilted axis
 * (VelTypeParams(2) /= 0) on a mesh with nodes at the poles (NeGX and NeGY even, or
 * PolyOrder even): the tracer accumulates at these nodes.
 *
 * @author Yuta Kawai, Team SCALE
 */

#include <algorithm>
#include <array>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/mesh_2d.hpp"
#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"

#include "advect2dGlobal_kernel.hpp"
#include "auxiliary/fieldutil.hpp"

namespace {

using namespace FElib;
using namespace FElib::common;
namespace fu = FElibSample::fieldutil;

constexpr const char* kAppName = "test_advect2dGlobal";  // H_SOURCE of the history files, as in Fortran

using file::FileHistoryMeshField;

std::size_t Sz(int n) { return static_cast<std::size_t>(n); }

//! Parameters of PARAM_TEST (the defaults are those of the Fortran version).
struct Params {
    int NeGX = 2;
    int NeGY = 2;
    int NLocalMeshPerPrc = 0;  //!< max(6 / nprocs, 1) if not given
    int PolyOrder = 1;
    std::string TINTEG_SCHEME_TYPE = "ERK_SSP_3s3o";
    std::string InitShapeName = "sin";
    std::array<double, 4> InitShapeParams = {1.0, 1.0, 0.0, 0.0};
    bool InitCond_GalerkinProjFlag = false;
    std::string VelTypeName = "const";
    std::array<double, 4> VelTypeParams = {1.0, 1.0, 0.0, 0.0};
    int PolyOrderErrorCheck = 6;  //!< not used
    int nstep_eval_error = 5;     //!< not used
};

Params ReadParams(const std::string& conf, int nprocs)
{
    Params p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_TEST",
                 {NML(NeGX), NML(NeGY), NML(NLocalMeshPerPrc), NML(PolyOrder), NML(TINTEG_SCHEME_TYPE),
                  NML(InitShapeName), NML(InitShapeParams), NML(InitCond_GalerkinProjFlag), NML(VelTypeName),
                  NML(VelTypeParams), NML(PolyOrderErrorCheck), NML(nstep_eval_error)},
                 "init");
#undef NML
    if (p.InitCond_GalerkinProjFlag) {
        throw std::invalid_argument("PARAM_TEST: InitCond_GalerkinProjFlag is not supported on the sphere");
    }
    if (p.NLocalMeshPerPrc <= 0) p.NLocalMeshPerPrc = std::max(6 / nprocs, 1);
    return p;
}

class Advect2DGlobal {
public:
    Advect2DGlobal(const ProcContext& proc, const Params& prm)
        : prm_(prm),
          cst_{Const().PI, Const().RADIUS, Const().PRE00, Const().GRAV, Const().Rdry},
          shape_(fu::GetProfile2DGlobalId(prm.InitShapeName)),
          flow_(fu::GetFlow2DGlobalId(prm.VelTypeName)),
          refElem_(prm.PolyOrder, false),
          Dx_(refElem_.Dx1(), std::nullopt, StorageFormat::ELL),
          Dy_(refElem_.Dx2(), std::nullopt, StorageFormat::ELL),
          Lift_(refElem_.Lift(), std::nullopt, StorageFormat::ELL),
          mesh_(prm.NeGX, prm.NeGY, cst_.RPlanet, refElem_, prm.NLocalMeshPerPrc, proc.nprocs, proc.myrank),
          q_("q", "1", mesh_),
          qexact_("qexact", "1", mesh_),
          U_("U", "s-1", mesh_),
          V_("V", "s-1", mesh_),
          lon_("lon", "rad", mesh_),
          lat_("lat", "rad", mesh_),
          Gsqrt_("Gsqrt", "", mesh_),
          prgvars_comm_(proc.comm, 1, 0, 0, mesh_),
          auxvars_comm_(proc.comm, 0, 1, 0, mesh_),
          hist_(mesh_)
    {
        for (const data::MeshField2D* f : {&q_, &qexact_, &U_, &V_, &lon_, &lat_, &Gsqrt_}) {
            hst_.push_back({FileHistoryMeshField::Reg(f->VarName(), f->VarName(), f->Unit(), "XY"), f});
        }
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            tinteg_.push_back(std::make_unique<TimeIntRK<2>>(
                prm.TINTEG_SCHEME_TYPE, TimeManagerState().dtsec, 1,
                std::array<std::size_t, 2>{Sz(refElem_.Np()), Sz(lc.NeA())}));
            kernel_.push_back(std::make_unique<FElibSample::advect2dGlobal::Advect2DGlobalKernel>(lc));
        }
    }

    //! Set the initial state (the profile at the nodes), and the velocity with its halo.
    void SetInitCond()
    {
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            const auto lon = lc.lon(), lat = lc.lat(), Gsqrt = lc.Gsqrt();
            const auto q = q_.Local(n).val(), qexact = qexact_.Local(n).val();
            const auto lon_o = lon_.Local(n).val(), lat_o = lat_.Local(n).val(), Gsqrt_o = Gsqrt_.Local(n).val();
            for (std::size_t ke = 0; ke < Sz(lc.Ne()); ++ke) {
                for (std::size_t p = 0; p < Sz(refElem_.Np()); ++p) {
                    qexact(p, ke) = fu::GetProfileGlobalTracer(shape_, lon(p, ke), lat(p, ke), 0.0,
                                                               prm_.InitShapeParams.data(), cst_);
                    q(p, ke) = qexact(p, ke);
                    lon_o(p, ke) = lon(p, ke);
                    lat_o(p, ke) = lat(p, ke);
                    Gsqrt_o(p, ke) = Gsqrt(p, ke);
                }
            }
            for (data::MeshField2D* f : {&q_, &qexact_, &lon_, &lat_, &Gsqrt_}) f->Local(n).UpdateDevice();
        }
        SetVelocity(0.0);

        // The halo of the velocity is exchanged only here (as in Fortran): the flow must be steady
        auxvars_comm_.Put({&U_, &V_}, 0);
        auxvars_comm_.Exchange();
        auxvars_comm_.Get({&U_, &V_}, 0);
    }

    //! One time step. The velocity is that at the beginning of the step in every stage.
    void Step()
    {
        for (int s = 0; s < tinteg_[0]->Nstage(); ++s) {
            {
                ProfScope prof("exchange_halo", 1);
                prgvars_comm_.Put({&q_}, 0);
                prgvars_comm_.Exchange();
                prgvars_comm_.Get({&q_}, 0);
            }
            {
                ProfScope prof("set_velocity", 1);
                SetVelocity(tsec_);
            }
            for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
                CalTend(n, s);
                UpdateVar(n, s);
            }
        }
        utility::Fence();
        const auto st = TimeManagerState();
        tsec_ = st.dtsec * (st.nowstep - 1);
    }

    //! The output of the fields (those to be output at this step).
    void Output()
    {
        for (const auto& h : hst_) hist_.Put(h.first, *h.second);
        FileHistoryMeshField::Write();
    }

private:
    //! The contravariant components of the velocity at time tsec on the interior
    //! elements (Fortran set_velocity_lc).
    void SetVelocity(double tsec)
    {
        std::array<double, 4> params = prm_.VelTypeParams;
        params[3] = tsec;
        const fu::GlobalFlow flow(flow_, params.data(), cst_);
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto m = mesh_.LocalMesh(n).DeviceData();
            const CubedSphereCoordCnv cnv(mesh_.LocalMesh(n).PanelID());
            const auto U = U_.Local(n).DeviceData().val;
            const auto V = V_.Local(n).DeviceData().val;
            utility::ParallelFor(U.extent(0), m.Ne, [=](std::size_t p, std::size_t ke) {
                double vel_lon = 0.0, vel_lat = 0.0, w = 0.0;
                flow.Get(m.lon(p, ke), m.lat(p, ke), 0.0, vel_lon, vel_lat, w);
                const Vec2 v = cnv.LonLat2CSVec(m.pos_en(p, ke, 0), m.pos_en(p, ke, 1), 1.0, {vel_lon, vel_lat});
                U(p, ke) = v.v1;
                V(p, ke) = v.v2;
            });
        }
    }

    //! The tendency of q at RK stage s, in the tendency buffer of the time integrator.
    void CalTend(int n, int s)
    {
        ProfScope prof("cal_dyn_tend", 1);
        auto& tint = *tinteg_[Sz(n)];
        kernel_[Sz(n)]->CalTend(tint.TendBufEx(0, tint.TendBufIndex(s)), q_.Local(n), U_.Local(n), V_.Local(n), Dx_,
                                Dy_, Lift_);
    }

    void UpdateVar(int n, int s)
    {
        ProfScope prof("update_var", 1);
        tinteg_[Sz(n)]->Advance(s, q_.Local(n).DeviceData().val, 0,
                                BoxRange<2>{{0, 0}, {Sz(refElem_.Np()), Sz(mesh_.LocalMesh(n).Ne())}});
    }

    Params prm_;
    fu::GlobalConst cst_;
    fu::ProfileGlobal shape_;
    fu::FlowGlobal flow_;
    element::QuadrilateralElement refElem_;
    SparseMat Dx_, Dy_, Lift_;
    mesh::MeshCubedSphereDom2D mesh_;
    data::MeshField2D q_, qexact_, U_, V_;
    data::MeshField2D lon_, lat_, Gsqrt_;
    data::MeshFieldCommCubedSphereDom2D prgvars_comm_, auxvars_comm_;
    FileHistoryMeshField hist_;
    std::vector<std::pair<int, const data::MeshField2D*>> hst_;  //< history ID and field
    double tsec_ = 0.0;
    std::vector<std::unique_ptr<TimeIntRK<2>>> tinteg_;
    std::vector<std::unique_ptr<FElibSample::advect2dGlobal::Advect2DGlobalKernel>> kernel_;
};

}  // namespace

int main(int argc, char** argv)
{
    // The configuration file is the first argument, as IO_ARG_getfname of the Fortran version.
    const std::string conf = (argc > 1) ? argv[1] : "";
    const ProcContext proc = ScaleSetup(kAppName, conf);
    ConstSyncFromFortran();

    const int ret = RunScaleMain(kAppName, [&] {
        ProfScope prof_total("total", 0);
        std::unique_ptr<Advect2DGlobal> model;
        {
            ProfScope prof("init", 1);
            const Params prm = ReadParams(conf, proc.nprocs);
            CalendarSetup();
            TimeManagerInit();
            model = std::make_unique<Advect2DGlobal>(proc, prm);
            TimeManagerReportIntervals();
        }

        while (true) {
            TimeManagerCheckState();
            if (TimeManagerState().doresume) {
                model->SetInitCond();
                model->Output();
            }

            TimeManagerAdvance();
            FileHistoryMeshField::SetNowDate();

            model->Step();
            model->Output();

            if (TimeManagerState().doend) break;
        }

        ProfScope prof("final", 1);
        FileHistoryMeshField::Finalize();
        TimeManagerFinal();
        return 0;
    });
    ProfReport();
    ScaleFinalize();
    return ret;
}
