/*
 * @par Description
 * 2D linear advection with the DG method (C++ version of
 * sample/advect2d/test_advect2d.f90).
 *
 *   dq/dt + d(qu)/dx + d(qv)/dy = 0,  0 <= x, y <= 1 (periodic),
 *   (u, v) given by VelTypeName (constant, rigid-body-rot, swirling)
 *
 * Usage: mpiexec -n 1 ./test_advect2d test.conf
 *
 * The configuration file is the same as that of the Fortran version:
 *   PARAM_TEST        read by this program (common/scale_namelist)
 *   PARAM_ADVECT2D_NUMERROR   read by this program if Do_NumErrorAnalysis
 *   PARAM_TIME        read by the time manager of FElib (Fortran, C binding)
 *   PARAM_FILE_HISTORY, HISTORY_ITEM   read by the SCALE library
 *
 * With Do_NumErrorAnalysis, the numerical errors are written to LOG_NUMERROR.peall
 * (advect2d_numerror.hpp, the C++ version of mod_advect2d_numerror).
 *
 * Differences from the Fortran version:
 *  - The default of InitGPMatPolyOrder is PolyOrder as read from PARAM_TEST
 *    (Fortran: the default of PolyOrder, 1, since it is set before the namelist is read).
 *  - It runs with more than one process: the domain is split into NprcX x NprcY
 *    tiles (PARAM_TEST, by default nprocs x 1; Fortran: 1 x 1 only). Each process
 *    writes its part of the domain into its own history file.
 *
 * @author Yuta Kawai, Team SCALE
 */

#include <algorithm>
#include <array>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/mesh_2d.hpp"
#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"

#include "advect2d_kernel.hpp"
#include "advect2d_numerror.hpp"
#include "auxiliary/fieldutil.hpp"

namespace {

using namespace FElib;
using namespace FElib::common;
namespace fu = FElibSample::fieldutil;

constexpr const char* kAppName = "test_advect2d";  // H_SOURCE of the history files, as in Fortran
constexpr double kDomXmin = 0.0;
constexpr double kDomXmax = 1.0;
constexpr double kDomYmin = 0.0;
constexpr double kDomYmax = 1.0;

using linalgebra::MatMul;
using file::FileHistoryMeshField;
using CView2 = utility::HostView<const double, 2>;

std::size_t Sz(int n) { return static_cast<std::size_t>(n); }

//! Parameters of PARAM_TEST (the defaults are those of the Fortran version).
struct Params {
    int NeGX = 2;
    int NeGY = 2;
    int PolyOrder = 1;
    std::string TINTEG_SCHEME_TYPE = "ERK_SSP_3s3o";
    std::string InitShapeName = "sin";
    std::array<double, 4> InitShapeParams = {1.0, 1.0, 0.0, 0.0};
    int InitGPMatPolyOrder = -1;  //!< PolyOrder if not given
    std::string VelTypeName = "const";
    std::array<double, 4> VelTypeParams = {1.0, 1.0, 0.0, 0.0};
    bool Do_NumErrorAnalysis = false;
    int NprcX = 0;  //!< C++ only: nprocs if not given
    int NprcY = 0;  //!< C++ only: 1 if not given
};

Params ReadParams(const std::string& conf, int nprocs)
{
    Params p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_TEST",
                 {NML(NeGX), NML(NeGY), NML(PolyOrder), NML(TINTEG_SCHEME_TYPE), NML(InitShapeName),
                  NML(InitShapeParams), NML(InitGPMatPolyOrder), NML(VelTypeName), NML(VelTypeParams),
                  NML(Do_NumErrorAnalysis), NML(NprcX), NML(NprcY)},
                 "init");
#undef NML
    if (p.InitGPMatPolyOrder < 0) p.InitGPMatPolyOrder = p.PolyOrder;
    if (p.InitGPMatPolyOrder < p.PolyOrder) {
        throw std::invalid_argument("PARAM_TEST: InitGPMatPolyOrder must be >= PolyOrder");
    }
    if (p.NprcX <= 0) p.NprcX = (p.NprcY > 0) ? nprocs / p.NprcY : nprocs;
    if (p.NprcY <= 0) p.NprcY = nprocs / p.NprcX;
    return p;
}

//! The matrix of the Galerkin projection from the nodes of intrpElem to those of elem (Np x Npi):
//! GPMat = V * invV_intrp(modes of elem, :) (Fortran set_initcond), with V
//! padded by zero columns: column p1 + p2*Nfp of V goes to the mode p1 + p2*Nfp_intrp.
std::vector<double> BuildGPMat(const element::QuadrilateralElement& elem,
                               const element::QuadrilateralElement& intrpElem)
{
    const std::size_t np = Sz(elem.Np()), npi = Sz(intrpElem.Np());
    const std::size_t nfp = Sz(elem.Nfp()), nfpi = Sz(intrpElem.Nfp());
    const auto V = elem.V();
    std::vector<double> Vpad(np * npi, 0.0);
    for (std::size_t p2 = 0; p2 < nfp; ++p2) {
        for (std::size_t p1 = 0; p1 < nfp; ++p1) {
            const std::size_t p = p1 + p2 * nfp, p_ = p1 + p2 * nfpi;
            for (std::size_t i = 0; i < np; ++i) Vpad[i + p_ * np] = V(i, p);
        }
    }
    return MatMul(CView2(Vpad.data(), np, npi), intrpElem.InvV());
}

class Advect2D {
public:
    Advect2D(const ProcContext& proc, const Params& prm, const std::string& conf)
        : prm_(prm),
          shape_(fu::GetProfile2DId(prm.InitShapeName)),
          flow_(fu::GetFlow2DId(prm.VelTypeName)),
          refElem_(prm.PolyOrder, false),
          Dx_(refElem_.Dx1(), std::nullopt, StorageFormat::ELL),
          Dy_(refElem_.Dx2(), std::nullopt, StorageFormat::ELL),
          Lift_(refElem_.Lift(), std::nullopt, StorageFormat::ELL),
          mesh_(prm.NeGX, prm.NeGY, kDomXmin, kDomXmax, kDomYmin, kDomYmax, true, true, refElem_, 1, prm.NprcX,
                prm.NprcY, proc.nprocs, proc.myrank),
          q_("q", "1", mesh_),
          qexact_("qexact", "1", mesh_),
          u_("u", "m/s", mesh_),
          v_("v", "m/s", mesh_),
          comm_(proc.comm, 3, 0, 0, mesh_),
          hist_(mesh_)
    {
        hst_q_ = FileHistoryMeshField::Reg(q_.VarName(), "q", q_.Unit(), "XY");
        hst_qexact_ = FileHistoryMeshField::Reg(qexact_.VarName(), "qexact", q_.Unit(), "XY");

        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            tinteg_.push_back(std::make_unique<TimeIntRK<2>>(
                prm.TINTEG_SCHEME_TYPE, TimeManagerState().dtsec, 1,
                std::array<std::size_t, 2>{Sz(refElem_.Np()), Sz(lc.NeA())}));
            kernel_.push_back(std::make_unique<FElibSample::advect2d::Advect2DKernel>(lc));
        }
        if (prm.Do_NumErrorAnalysis) {
            fu::CheckUpwindPos2D(flow_, prm.VelTypeName);
            const FElibSample::advect2d::ExactSol exact{
                shape_,   prm.InitShapeParams, flow_,    prm.VelTypeParams, mesh_.xmin_gl(), mesh_.xmax_gl(),
                mesh_.ymin_gl(), mesh_.ymax_gl(), Const().PI};
            numerror_ = std::make_unique<FElibSample::advect2d::Advect2DNumerror>(conf, proc.comm, mesh_, refElem_,
                                                                                  exact, TimeManagerState().nstep);
        }
    }

    //! Set the initial state with the Galerkin projection of the profile from
    //! the nodes of an element of order InitGPMatPolyOrder, and the velocity.
    void SetInitCond()
    {
        const element::QuadrilateralElement intrpElem(prm_.InitGPMatPolyOrder, false);
        const std::size_t np = Sz(refElem_.Np()), npi = Sz(intrpElem.Np());
        const auto xi = intrpElem.x1();
        const auto yi = intrpElem.x2();
        const auto GPMat = BuildGPMat(refElem_, intrpElem);
        const double pi = Const().PI;

        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            const std::size_t ne = Sz(lc.Ne());
            const auto pos_ev = lc.pos_ev();
            const auto EToV = lc.EToV();

            // The profile at the interpolation nodes of each element, then q = GPMat * q_intrp
            std::vector<double> q_intrp(npi * ne);
            for (std::size_t ke = 0; ke < ne; ++ke) {
                const double vx0 = pos_ev(Sz(EToV(ke, 0)), 0), vx1 = pos_ev(Sz(EToV(ke, 1)), 0);
                const double vy0 = pos_ev(Sz(EToV(ke, 0)), 1), vy2 = pos_ev(Sz(EToV(ke, 2)), 1);
                for (std::size_t j = 0; j < npi; ++j) {
                    const double x = vx0 + 0.5 * (xi(j) + 1.0) * (vx1 - vx0);
                    const double y = vy0 + 0.5 * (yi(j) + 1.0) * (vy2 - vy0);
                    q_intrp[j + ke * npi] = fu::GetProfile2DTracer(shape_, x, y, prm_.InitShapeParams.data(), pi);
                }
            }
            MatMul(CView2(GPMat.data(), np, npi), CView2(q_intrp.data(), npi, ne),
                   utility::HostView<double, 2>(q_.Local(n).val().data(), np, ne));
            q_.Local(n).UpdateDevice();
        }
        SetVelocity(0.0);
    }

    //! One time step. The velocity is that at the beginning of the step, in
    //! every stage (as in Fortran).
    void Step()
    {
        for (int s = 0; s < tinteg_[0]->Nstage(); ++s) {
            {
                ProfScope prof("set_velocity", 1);
                SetVelocity(tsec_);
            }
            ExchangeHalo();
            for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
                CalTend(n, s);
                UpdateVar(n, s);
            }
        }
        utility::Fence();
        const auto st = TimeManagerState();
        tsec_ = st.dtsec * (st.nowstep - 1);
    }

    //! The analysis of the numerical errors (which sets qexact at its steps) and
    //! the output of q and qexact (if they are to be output at this step), at the
    //! time of the initial state before TimeManagerAdvance, the end of the step after it.
    void Output()
    {
        const auto st = TimeManagerState();
        if (numerror_) numerror_->Eval(qexact_, q_, st.nowstep, st.dtsec * (st.nowstep - 1));
        hist_.Put(hst_q_, q_);
        hist_.Put(hst_qexact_, qexact_);
        FileHistoryMeshField::Write();
    }

private:
    //! The velocity at time tsec on the interior elements (Fortran set_velocity).
    //! The kind of the flow is a constant of each kernel (the switch of
    //! GetProfile2DFlow is resolved at compile time, so that the loop is vectorized).
    void SetVelocity(double tsec)
    {
        switch (flow_) {
        case fu::Flow2D::kConstant:
            return SetVelocity<fu::Flow2D::kConstant>(tsec);
        case fu::Flow2D::kRigidBodyRot:
            return SetVelocity<fu::Flow2D::kRigidBodyRot>(tsec);
        case fu::Flow2D::kSwirling:
            return SetVelocity<fu::Flow2D::kSwirling>(tsec);
        }
    }

    template <fu::Flow2D Flow>
    void SetVelocity(double tsec)
    {
        std::array<double, 4> params = prm_.VelTypeParams;
        params[3] = tsec;
        const double pi = Const().PI;
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto m = mesh_.LocalMesh(n).DeviceData();
            const auto u = u_.Local(n).DeviceData().val;
            const auto v = v_.Local(n).DeviceData().val;
            utility::ParallelFor(u.extent(0), m.Ne, [=](std::size_t p, std::size_t ke) {
                double up = 0.0, vp = 0.0;
                fu::GetProfile2DFlow(Flow, m.pos_en(p, ke, 0), m.pos_en(p, ke, 1), params.data(), pi, up, vp);
                u(p, ke) = up;
                v(p, ke) = vp;
            });
        }
    }

    void ExchangeHalo()
    {
        ProfScope prof("exchange_halo", 1);
        comm_.Put({&q_, &u_, &v_}, 0);
        comm_.Exchange();
        comm_.Get({&q_, &u_, &v_}, 0);
    }

    //! The tendency of q at RK stage s, in the tendency buffer of the time integrator.
    void CalTend(int n, int s)
    {
        ProfScope prof("cal_tend", 1);
        auto& tint = *tinteg_[Sz(n)];
        kernel_[Sz(n)]->CalTend(tint.TendBufEx(0, tint.TendBufIndex(s)), q_.Local(n), u_.Local(n), v_.Local(n), Dx_,
                                Dy_, Lift_);
    }

    void UpdateVar(int n, int s)
    {
        ProfScope prof("update_var", 1);
        tinteg_[Sz(n)]->Advance(s, q_.Local(n).DeviceData().val, 0,
                                BoxRange<2>{{0, 0}, {Sz(refElem_.Np()), Sz(mesh_.LocalMesh(n).Ne())}});
    }

    Params prm_;
    fu::Profile2D shape_;
    fu::Flow2D flow_;
    element::QuadrilateralElement refElem_;
    SparseMat Dx_, Dy_, Lift_;
    mesh::MeshRectDom2D mesh_;
    data::MeshField2D q_, qexact_, u_, v_;
    data::MeshFieldCommRectDom2D comm_;
    FileHistoryMeshField hist_;
    int hst_q_ = -1, hst_qexact_ = -1;
    double tsec_ = 0.0;
    std::vector<std::unique_ptr<TimeIntRK<2>>> tinteg_;
    std::vector<std::unique_ptr<FElibSample::advect2d::Advect2DKernel>> kernel_;
    std::unique_ptr<FElibSample::advect2d::Advect2DNumerror> numerror_;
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
        std::unique_ptr<Advect2D> model;
        {
            ProfScope prof("init", 1);
            const Params prm = ReadParams(conf, proc.nprocs);
            CalendarSetup();
            TimeManagerInit();
            model = std::make_unique<Advect2D>(proc, prm, conf);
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
