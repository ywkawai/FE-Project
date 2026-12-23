/*
 * @par Description
 * 3D linear advection with the DG method (C++ version of
 * sample/advect3d/test_advect3d.f90).
 *
 *   dq/dt + d(qu)/dx + d(qv)/dy + d(qw)/dz = 0,  0 <= x, y, z <= 1 (periodic),
 *   (u, v, w) given by VelTypeName (constant)
 *
 * Usage: mpiexec -n NprcX*NprcY ./test_advect3d test.conf
 *
 * The configuration file is the same as that of the Fortran version:
 *   PARAM_TEST        read by this program (common/scale_namelist)
 *   PARAM_ADVECT3D_NUMERROR   read by this program if Do_NumErrorAnalysis
 *   PARAM_TIME        read by the time manager of FElib (Fortran, C binding)
 *   PARAM_FILE_HISTORY, HISTORY_ITEM   read by the SCALE library
 *
 * The domain is split into NprcX x NprcY tiles (one per process), of NeX x NeY
 * x NeGZ elements each. With Do_NumErrorAnalysis, the numerical errors are
 * written to LOG_NUMERROR.peall (advect3d_numerror.hpp, the C++ version of
 * mod_advect3d_numerror).
 *
 * Differences from the Fortran version:
 *  - The default of InitGPMatPolyOrder is max(PolyOrder_h, PolyOrder_v) as
 *    read from PARAM_TEST (Fortran: that of the defaults, 1, since it is set
 *    before the namelist is read).
 *  - NprcX and NprcY are nprocs x 1 if they are not given (Fortran: not set).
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
#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"
#include "felib/meshfield_comm.hpp"

#include "advect3d_kernel.hpp"
#include "advect3d_numerror.hpp"
#include "auxiliary/fieldutil.hpp"

namespace {

using namespace FElib;
using namespace FElib::common;
namespace fu = FElibSample::fieldutil;

constexpr const char* kAppName = "test_advect3d";  // H_SOURCE of the history files, as in Fortran
constexpr double kDomXmin = 0.0;
constexpr double kDomXmax = 1.0;
constexpr double kDomYmin = 0.0;
constexpr double kDomYmax = 1.0;
constexpr double kDomZmin = 0.0;
constexpr double kDomZmax = 1.0;

using linalgebra::MatMul;
using file::FileHistoryMeshField;
using CView2 = utility::HostView<const double, 2>;

std::size_t Sz(int n) { return static_cast<std::size_t>(n); }

//! Parameters of PARAM_TEST (the defaults are those of the Fortran version).
struct Params {
    int NprcX = 0;  //!< nprocs if not given
    int NeX = 2;
    int NprcY = 0;  //!< nprocs / NprcX if not given
    int NeY = 2;
    int NeGZ = 2;
    int PolyOrder_h = 1;
    int PolyOrder_v = 1;
    std::string TINTEG_SCHEME_TYPE = "ERK_SSP_3s3o";
    std::string InitShapeName = "sin";
    std::array<double, 6> InitShapeParams = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
    int InitGPMatPolyOrder = -1;  //!< max(PolyOrder_h, PolyOrder_v) if not given
    std::string VelTypeName = "const";
    std::array<double, 6> VelTypeParams = {1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
    bool Do_NumErrorAnalysis = false;
};

Params ReadParams(const std::string& conf, int nprocs)
{
    Params p;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_TEST",
                 {NML(NprcX), NML(NeX), NML(NprcY), NML(NeY), NML(NeGZ), NML(PolyOrder_h), NML(PolyOrder_v),
                  NML(TINTEG_SCHEME_TYPE), NML(InitShapeName), NML(InitShapeParams), NML(InitGPMatPolyOrder),
                  NML(VelTypeName), NML(VelTypeParams), NML(Do_NumErrorAnalysis)},
                 "init");
#undef NML
    const int pmax = std::max(p.PolyOrder_h, p.PolyOrder_v);
    if (p.InitGPMatPolyOrder < 0) p.InitGPMatPolyOrder = pmax;
    if (p.InitGPMatPolyOrder < pmax) {
        throw std::invalid_argument("PARAM_TEST: InitGPMatPolyOrder must be >= PolyOrder_h and PolyOrder_v");
    }
    if (p.NprcX <= 0) p.NprcX = (p.NprcY > 0) ? nprocs / p.NprcY : nprocs;
    if (p.NprcY <= 0) p.NprcY = nprocs / p.NprcX;
    return p;
}

//! The matrix of the Galerkin projection from the nodes of intrpElem to those of elem (Np x Npi):
//! GPMat = V * invV_intrp(modes of elem, :) (Fortran set_initcond), with V padded
//! by zero columns: column p1 + p2*Nh + p3*Nh^2 of V goes to the mode
//! p1 + p2*Nh_intrp + p3*Nh_intrp^2 (Nh: Nnode_h1D).
std::vector<double> BuildGPMat(const element::HexahedralElement& elem, const element::HexahedralElement& intrpElem)
{
    const std::size_t np = Sz(elem.Np()), npi = Sz(intrpElem.Np());
    const std::size_t nh = Sz(elem.Nnode_h1D()), nv = Sz(elem.Nnode_v());
    const std::size_t nhi = Sz(intrpElem.Nnode_h1D());
    const auto V = elem.V();
    std::vector<double> Vpad(np * npi, 0.0);
    for (std::size_t p3 = 0; p3 < nv; ++p3) {
        for (std::size_t p2 = 0; p2 < nh; ++p2) {
            for (std::size_t p1 = 0; p1 < nh; ++p1) {
                const std::size_t p = p1 + p2 * nh + p3 * nh * nh, p_ = p1 + p2 * nhi + p3 * nhi * nhi;
                for (std::size_t i = 0; i < np; ++i) Vpad[i + p_ * np] = V(i, p);
            }
        }
    }
    return MatMul(CView2(Vpad.data(), np, npi), intrpElem.InvV());
}

class Advect3D {
public:
    Advect3D(const ProcContext& proc, const Params& prm, const std::string& conf)
        : prm_(prm),
          shape_(fu::GetProfile3DId(prm.InitShapeName)),
          flow_(fu::GetFlow3DId(prm.VelTypeName)),
          refElem_(prm.PolyOrder_h, prm.PolyOrder_v, false),
          Dx_(refElem_.Dx1(), std::nullopt, StorageFormat::ELL),
          Dy_(refElem_.Dx2(), std::nullopt, StorageFormat::ELL),
          Dz_(refElem_.Dx3(), std::nullopt, StorageFormat::ELL),
          Lift_(refElem_.Lift(), std::nullopt, StorageFormat::ELL),
          mesh_(prm.NeX * prm.NprcX, prm.NeY * prm.NprcY, prm.NeGZ, kDomXmin, kDomXmax, kDomYmin, kDomYmax,
                kDomZmin, kDomZmax, true, true, true, refElem_, 1, prm.NprcX, prm.NprcY, proc.nprocs, proc.myrank),
          q_("q", "1", mesh_),
          qexact_("qexact", "1", mesh_),
          u_("u", "m/s", mesh_),
          v_("v", "m/s", mesh_),
          w_("w", "m/s", mesh_),
          comm_(proc.comm, 4, 0, 0, mesh_),
          hist_(mesh_)
    {
        hst_q_ = FileHistoryMeshField::Reg(q_.VarName(), "q", q_.Unit(), "XYZ");
        hst_qexact_ = FileHistoryMeshField::Reg(qexact_.VarName(), "qexact", q_.Unit(), "XYZ");

        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            tinteg_.push_back(std::make_unique<TimeIntRK<2>>(
                prm.TINTEG_SCHEME_TYPE, TimeManagerState().dtsec, 1,
                std::array<std::size_t, 2>{Sz(refElem_.Np()), Sz(lc.NeA())}));
            kernel_.push_back(std::make_unique<FElibSample::advect3d::Advect3DKernel>(lc));
        }
        if (prm.Do_NumErrorAnalysis) {
            const FElibSample::advect3d::ExactSol exact{
                shape_,          prm.InitShapeParams, flow_,           prm.VelTypeParams, mesh_.xmin_gl(),
                mesh_.xmax_gl(), mesh_.ymin_gl(),     mesh_.ymax_gl(), mesh_.zmin_gl(),   mesh_.zmax_gl(),
                Const().PI};
            numerror_ = std::make_unique<FElibSample::advect3d::Advect3DNumerror>(conf, proc.comm, mesh_, refElem_,
                                                                                  exact, TimeManagerState().nstep);
        }
    }

    //! Set the initial state with the Galerkin projection of the profile from
    //! the nodes of an element of order InitGPMatPolyOrder, and the velocity.
    void SetInitCond()
    {
        const element::HexahedralElement intrpElem(prm_.InitGPMatPolyOrder, prm_.InitGPMatPolyOrder, false);
        const std::size_t np = Sz(refElem_.Np()), npi = Sz(intrpElem.Np());
        const auto xi = intrpElem.x1();
        const auto yi = intrpElem.x2();
        const auto zi = intrpElem.x3();
        const auto GPMat = BuildGPMat(refElem_, intrpElem);
        const double pi = Const().PI;

        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto& lc = mesh_.LocalMesh(n);
            const std::size_t ne = Sz(lc.Ne());
            const auto pos_ev = lc.pos_ev();
            const auto EToV = lc.EToV();

            // The profile at the interpolation nodes of each element (mapped with
            // the vertices 0, 1, 2 and 4: Fortran EToV(ke,1), (ke,2), (ke,3), (ke,5)),
            // then q = GPMat * q_intrp
            std::vector<double> q_intrp(npi * ne);
            for (std::size_t ke = 0; ke < ne; ++ke) {
                const double vx0 = pos_ev(Sz(EToV(ke, 0)), 0), vx1 = pos_ev(Sz(EToV(ke, 1)), 0);
                const double vy0 = pos_ev(Sz(EToV(ke, 0)), 1), vy2 = pos_ev(Sz(EToV(ke, 2)), 1);
                const double vz0 = pos_ev(Sz(EToV(ke, 0)), 2), vz4 = pos_ev(Sz(EToV(ke, 4)), 2);
                for (std::size_t j = 0; j < npi; ++j) {
                    const double x = vx0 + 0.5 * (xi(j) + 1.0) * (vx1 - vx0);
                    const double y = vy0 + 0.5 * (yi(j) + 1.0) * (vy2 - vy0);
                    const double z = vz0 + 0.5 * (zi(j) + 1.0) * (vz4 - vz0);
                    q_intrp[j + ke * npi] = fu::GetProfile3DTracer(shape_, x, y, z, prm_.InitShapeParams.data(), pi);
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
    //! The velocity on the interior elements (Fortran set_velocity; only the
    //! constant flow, which does not depend on the time).
    void SetVelocity(double /*tsec*/)
    {
        const std::array<double, 6> params = prm_.VelTypeParams;
        const fu::Flow3D flow = flow_;
        for (int n = 0; n < mesh_.LocalMeshNum(); ++n) {
            const auto m = mesh_.LocalMesh(n).DeviceData();
            const auto u = u_.Local(n).DeviceData().val;
            const auto v = v_.Local(n).DeviceData().val;
            const auto w = w_.Local(n).DeviceData().val;
            utility::ParallelFor(u.extent(0), m.Ne, [=](std::size_t p, std::size_t ke) {
                double up = 0.0, vp = 0.0, wp = 0.0;
                fu::GetProfile3DFlow(flow, params.data(), up, vp, wp);
                u(p, ke) = up;
                v(p, ke) = vp;
                w(p, ke) = wp;
            });
        }
    }

    void ExchangeHalo()
    {
        ProfScope prof("exchange_halo", 1);
        comm_.Put({&q_, &u_, &v_, &w_}, 0);
        comm_.Exchange();
        comm_.Get({&q_, &u_, &v_, &w_}, 0);
    }

    //! The tendency of q at RK stage s, in the tendency buffer of the time integrator.
    void CalTend(int n, int s)
    {
        ProfScope prof("cal_dyn_tend", 1);
        auto& tint = *tinteg_[Sz(n)];
        kernel_[Sz(n)]->CalTend(tint.TendBufEx(0, tint.TendBufIndex(s)), q_.Local(n), u_.Local(n), v_.Local(n),
                                w_.Local(n), Dx_, Dy_, Dz_, Lift_);
    }

    void UpdateVar(int n, int s)
    {
        ProfScope prof("update_var", 1);
        tinteg_[Sz(n)]->Advance(s, q_.Local(n).DeviceData().val, 0,
                                BoxRange<2>{{0, 0}, {Sz(refElem_.Np()), Sz(mesh_.LocalMesh(n).Ne())}});
    }

    Params prm_;
    fu::Profile3D shape_;
    fu::Flow3D flow_;
    element::HexahedralElement refElem_;
    SparseMat Dx_, Dy_, Dz_, Lift_;
    mesh::MeshCubeDom3D mesh_;
    data::MeshField3D q_, qexact_, u_, v_, w_;
    data::MeshFieldCommCubeDom3D comm_;
    FileHistoryMeshField hist_;
    int hst_q_ = -1, hst_qexact_ = -1;
    double tsec_ = 0.0;
    std::vector<std::unique_ptr<TimeIntRK<2>>> tinteg_;
    std::vector<std::unique_ptr<FElibSample::advect3d::Advect3DKernel>> kernel_;
    std::unique_ptr<FElibSample::advect3d::Advect3DNumerror> numerror_;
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
        std::unique_ptr<Advect3D> model;
        {
            ProfScope prof("init", 1);
            const Params prm = ReadParams(conf, proc.nprocs);
            CalendarSetup();
            TimeManagerInit();
            model = std::make_unique<Advect3D>(proc, prm, conf);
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
