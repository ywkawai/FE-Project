/*
 * @par Description
 * 1D linear advection with the DG method (C++ version of
 * sample/advect1d/test_advect1d.f90).
 *
 *   dq/dt + d(qu)/dx = 0,  0 <= x <= 1 (periodic),  u = ADV_VEL (constant)
 *
 * Usage: mpiexec -n 1 ./test_advect1d test.conf
 *
 * The configuration file is the same as that of the Fortran version:
 *   PARAM_TEST        read by this program (common/scale_namelist)
 *   PARAM_TIME        read by the time manager of FElib (Fortran, C binding)
 *   PARAM_FILE_HISTORY, HISTORY_ITEM   read by the SCALE library
 *
 * Differences from the Fortran version:
 *  - The analysis of the numerical errors (Do_NumErrorAnalysis, mod_advect1d_numerror
 *    and PARAM_ADVECT1D_NUMERROR) is not ported yet: with Do_NumErrorAnalysis,
 *    only the exact solution qexact is computed, at the steps when it is output
 *    (Fortran: at the steps of the error analysis, every LOG_STEP_INTERVAL steps).
 *  - The default of InitGPMatPolyOrder is PolyOrder as read from PARAM_TEST
 *    (Fortran: the default of PolyOrder, 1, since it is set before the namelist is read).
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
#include "felib/mesh_1d.hpp"
#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"

#include "advect1d_kernel.hpp"
#include "auxiliary/fieldutil.hpp"

namespace {

using namespace FElib;
using namespace FElib::common;
namespace fu = FElibSample::fieldutil;

constexpr const char* kAppName = "test_advect1d";  // H_SOURCE of the history files, as in Fortran
constexpr double kDomXmin = 0.0;
constexpr double kDomXmax = 1.0;

using linalgebra::MatMul;
using file::FileHistoryMeshField;
using CView2 = utility::HostView<const double, 2>;

std::size_t Sz(int n) { return static_cast<std::size_t>(n); }

//! Parameters of PARAM_TEST (the defaults are those of the Fortran version).
struct Params {
    int NeGX = 2;
    int PolyOrder = 1;
    std::string TINTEG_SCHEME_TYPE = "ERK_SSP_3s3o";
    std::string InitShapeName = "sin";
    std::array<double, 2> InitShapeParams = {1.0, 0.0};
    int InitGPMatPolyOrder = -1;  //!< PolyOrder if not given
    double ADV_VEL = 1.0;
    bool Do_NumErrorAnalysis = false;
};

Params ReadParams(const std::string& conf)
{
    Params p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_TEST",
                 {NML(NeGX), NML(PolyOrder), NML(TINTEG_SCHEME_TYPE), NML(InitShapeName), NML(InitShapeParams),
                  NML(InitGPMatPolyOrder), NML(ADV_VEL), NML(Do_NumErrorAnalysis)},
                 "init");
#undef NML
    if (p.InitGPMatPolyOrder < 0) p.InitGPMatPolyOrder = p.PolyOrder;
    if (p.InitGPMatPolyOrder < p.PolyOrder) {
        throw std::invalid_argument("PARAM_TEST: InitGPMatPolyOrder must be >= PolyOrder");
    }
    return p;
}

//! The matrix of the Galerkin projection from the nodes of intrpElem to those of elem (Np x Npi):
//! GPMat = V * invV_intrp(1:Np,:), with V padded by zero columns to Np x Npi.
std::vector<double> BuildGPMat(const element::LineElement& elem, const element::LineElement& intrpElem)
{
    const std::size_t np = Sz(elem.Np()), npi = Sz(intrpElem.Np());
    std::vector<double> Vpad(np * npi, 0.0);
    std::copy_n(elem.V().data(), np * np, Vpad.begin());
    return MatMul(CView2(Vpad.data(), np, npi), intrpElem.InvV());
}

class Advect1D {
public:
    Advect1D(const ProcContext& proc, const Params& prm)
        : prm_(prm),
          shape_(fu::GetProfile1DId(prm.InitShapeName)),
          refElem_(prm.PolyOrder, false),
          Dx_(refElem_.Dx1(), std::nullopt, StorageFormat::ELL),
          Lift_(refElem_.Lift(), std::nullopt, StorageFormat::ELL),
          mesh_(prm.NeGX, kDomXmin, kDomXmax, refElem_, 1, proc.nprocs, proc.myrank),
          q_("q", "1", mesh_),
          u_("u", "m/s", mesh_),
          qexact_("qexact", "1", mesh_),
          comm_(proc.comm, 2, 0, mesh_),
          hist_(mesh_)
    {
        hst_q_ = FileHistoryMeshField::Reg(q_.VarName(), "q", q_.Unit(), "X");
        hst_qexact_ = FileHistoryMeshField::Reg(qexact_.VarName(), "qexact", q_.Unit(), "X");

        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            tinteg_.push_back(std::make_unique<TimeIntRK<2>>(
                prm.TINTEG_SCHEME_TYPE, TimeManagerState().dtsec, 1,
                std::array<std::size_t, 2>{Sz(refElem_.Np()), Sz(mesh_.LocalMesh(n).NeA())}));
        }
        if (prm.Do_NumErrorAnalysis) {
            LogWarn("init", "The analysis of numerical errors is not supported yet: only qexact is computed.");
        }
    }

    //! Set the initial state with the Galerkin projection of the profile from
    //! the nodes of an element of order InitGPMatPolyOrder.
    void SetInitCond()
    {
        const element::LineElement intrpElem(prm_.InitGPMatPolyOrder, false);
        const std::size_t np = Sz(refElem_.Np()), npi = Sz(intrpElem.Np());
        const auto xi = intrpElem.x1();
        const auto GPMat = BuildGPMat(refElem_, intrpElem);

        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            const std::size_t ne = Sz(lc.Ne());
            const auto pos_ev = lc.pos_ev();
            const auto EToV = lc.EToV();

            // The profile at the interpolation nodes of each element, then q = GPMat * q_intrp
            std::vector<double> q_intrp(npi * ne);
            for (std::size_t ke = 0; ke < ne; ++ke) {
                const double vx0 = pos_ev(Sz(EToV(ke, 0)), 0), vx1 = pos_ev(Sz(EToV(ke, 1)), 0);
                for (std::size_t j = 0; j < npi; ++j) {
                    const double x = vx0 + 0.5 * (xi(j) + 1.0) * (vx1 - vx0);
                    q_intrp[j + ke * npi] = Profile(x);
                }
            }
            MatMul(CView2(GPMat.data(), np, npi), CView2(q_intrp.data(), npi, ne),
                   utility::HostView<double, 2>(q_.Local(n).val().data(), np, ne));
            std::fill_n(u_.Local(n).val().data(), np * ne, prm_.ADV_VEL);

            q_.Local(n).UpdateDevice();
            u_.Local(n).UpdateDevice();
        }
    }

    //! One time step.
    void Step()
    {
        for (int s = 0; s < tinteg_[0]->Nstage(); ++s) {
            ExchangeHalo();
            for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
                CalTend(n, s);
                UpdateVar(n, s);
            }
        }
        utility::Fence();
    }

    //! Output q and qexact at the current time (if they are to be output at this step):
    //! the time of the initial state before TimeManagerAdvance, the end of the step after it.
    void Output()
    {
        const auto st = TimeManagerState();
        const double tsec = st.dtsec * (st.nowstep - 1);
        if (prm_.Do_NumErrorAnalysis && FileHistoryMeshField::Query(hst_qexact_)) SetExact(tsec);
        hist_.Put(hst_q_, q_);
        hist_.Put(hst_qexact_, qexact_);
        FileHistoryMeshField::Write();
    }

private:
    void ExchangeHalo()
    {
        ProfScope prof("exchange_halo", 1);
        comm_.Put({&q_, &u_}, 0);
        comm_.Exchange();
        comm_.Get({&q_, &u_}, 0);
    }

    //! The tendency of q at RK stage s, in the tendency buffer of the time integrator.
    void CalTend(int n, int s)
    {
        ProfScope prof("cal_tend", 1);
        auto& tint = *tinteg_[Sz(n)];
        FElibSample::advect1d::CalTend(tint.TendBufEx(0, tint.TendBufIndex(s)), q_.Local(n), u_.Local(n), Dx_, Lift_,
                                       mesh_.LocalMesh(n));
    }

    void UpdateVar(int n, int s)
    {
        ProfScope prof("update_var", 1);
        tinteg_[Sz(n)]->Advance(s, q_.Local(n).DeviceData().val, 0,
                                BoxRange<2>{{0, 0}, {Sz(refElem_.Np()), Sz(mesh_.LocalMesh(n).Ne())}});
    }

    //! The initial profile of q at x.
    double Profile(double x) const
    {
        return fu::GetProfile1DTracer(shape_, x, prm_.InitShapeParams.data(), Const().PI);
    }

    //! qexact: the initial profile at the upwind positions of the nodes.
    void SetExact(double tsec)
    {
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            const auto pos = lc.pos_en();
            auto qe = qexact_.Local(n).val();
            for (std::size_t ke = 0; ke < Sz(lc.Ne()); ++ke) {
                for (std::size_t p = 0; p < Sz(refElem_.Np()); ++p) {
                    qe(p, ke) = Profile(fu::GetUpwindPos1D(pos(p, ke, 0), prm_.ADV_VEL, tsec, kDomXmin, kDomXmax));
                }
            }
            qexact_.Local(n).UpdateDevice();
        }
    }

    Params prm_;
    fu::Profile1D shape_;
    element::LineElement refElem_;
    SparseMat Dx_, Lift_;
    mesh::MeshLineDom1D mesh_;
    data::MeshField1D q_, u_, qexact_;
    data::MeshFieldComm1D comm_;
    FileHistoryMeshField hist_;
    int hst_q_ = -1, hst_qexact_ = -1;
    std::vector<std::unique_ptr<TimeIntRK<2>>> tinteg_;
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
        std::unique_ptr<Advect1D> model;
        {
            ProfScope prof("init", 1);
            const Params prm = ReadParams(conf);
            CalendarSetup();
            TimeManagerInit();
            model = std::make_unique<Advect1D>(proc, prm);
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
