/*
 * @par Description
 * The analysis of the numerical errors of sample_cpp/advect2d (C++ version of
 * sample/advect2d/mod_advect2d_numerror.f90): reads PARAM_ADVECT2D_NUMERROR
 * and gives the numerical and exact solutions to the analysis of FElib
 * (data/scale_meshfield_analysis_numerror), which writes LOG_NUMERROR.peall.
 *
 * Usage, as the Fortran version:
 *   Advect2DNumerror numerror(conf, comm, mesh, refElem, exact, nstep);   // Init
 *   numerror.Eval(qexact, q, nowstep, tsec);   // every step; sets qexact at the steps of the analysis
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <array>
#include <cstddef>
#include <string>

#include "auxiliary/fieldutil.hpp"
#include "felib/common.hpp"
#include "felib/mesh_2d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect2d {

//! The exact solution: the initial profile at the upwind position
//! (trivially copyable: called in the kernels). The parameters of the flow are
//! those at the initialization (Fortran: copied by advect2d_numerror_Init).
struct ExactSol {
    fieldutil::Profile2D shape;
    std::array<double, 4> shape_params;
    fieldutil::Flow2D flow;
    std::array<double, 4> flow_params;
    double xmin, xmax, ymin, ymax;
    double pi;
    double operator()(double x, double y, double tsec) const
    {
        double ux = 0.0, uy = 0.0;
        fieldutil::GetUpwindPos2D(flow, x, y, flow_params.data(), tsec, pi, xmin, xmax, ymin, ymax, ux, uy);
        return fieldutil::GetProfile2DTracer(shape, ux, uy, shape_params.data(), pi);
    }
};

class Advect2DNumerror {
public:
    //! Reads PARAM_ADVECT2D_NUMERROR of conf and opens the log (Fortran advect2d_numerror_Init).
    //! @param mesh, refElem must outlive this object.
    //! @param nstep number of time steps (TIME_NSTEP).
    Advect2DNumerror(const std::string& conf, MPI_Comm comm, const FElib::mesh::MeshBase2D& mesh,
                     const FElib::element::QuadrilateralElement& refElem, const ExactSol& exact, int nstep)
        : exact_(exact), analysis_(MakeAnalysis(conf, comm, mesh, refElem, nstep))
    {
        analysis_.Regist("q", "1");
    }

    //! Analyzes the errors of q if istep is a step of the analysis, and then
    //! sets qexact (Fortran advect2d_numerror_eval). Call it every step.
    void Eval(FElib::data::MeshField2D& qexact, const FElib::data::MeshField2D& q, int istep, double tsec)
    {
        qexact_ = &qexact;
        q_ = &q;
        analysis_.Evaluate(istep, tsec);
    }

private:
    struct Params {
        int PolyOrderErrorCheck = 6;
        std::string LOG_OUT_BASENAME = "LOG_NUMERROR";
        int LOG_STEP_INTERVAL = 5;
    };

    FElib::data::MeshFieldAnalysisNumerror2D MakeAnalysis(const std::string& conf, MPI_Comm comm,
                                                          const FElib::mesh::MeshBase2D& mesh,
                                                          const FElib::element::QuadrilateralElement& refElem,
                                                          int nstep)
    {
        Params p;
        FElib::common::LogInfo("advect2d_numerror_init", "Setup");
#define NML(v) {#v, p.v}
        FElib::common::ReadNamelist(conf, "PARAM_ADVECT2D_NUMERROR",
                                    {NML(PolyOrderErrorCheck), NML(LOG_OUT_BASENAME), NML(LOG_STEP_INTERVAL)},
                                    "advect2d_numerror_init");
#undef NML
        return FElib::data::MeshFieldAnalysisNumerror2D(
            comm, mesh, refElem, p.PolyOrderErrorCheck, p.LOG_OUT_BASENAME, p.LOG_STEP_INTERVAL, nstep,
            [this](int n, const FElib::mesh::LocalMesh2D& lc, double tsec, const FElib::data::NumerrorData& d) {
                SetData(n, lc, tsec, d);
            });
    }

    //! The numerical and exact solutions at the nodes and the exact solution at
    //! the integration points of local mesh n; qexact is set too (Fortran set_data_lc).
    void SetData(int n, const FElib::mesh::LocalMesh2D& lc, double tsec, const FElib::data::NumerrorData& d)
    {
        using FElib::utility::ParallelFor;
        const auto m = lc.DeviceData();
        const auto q = q_->Local(n).DeviceData().val;
        const auto qexact = qexact_->Local(n).DeviceData().val;
        const auto dq = d.q, dqe = d.qexact, dqei = d.qexact_intrp;
        const auto epos = d.intrp_epos;
        const ExactSol ex = exact_;
        ParallelFor(q.extent(0), m.Ne, [=](std::size_t p, std::size_t ke) {
            const double v = ex(m.pos_en(p, ke, 0), m.pos_en(p, ke, 1), tsec);
            qexact(p, ke) = v;
            dqe(p, ke, 0) = v;
            dq(p, ke, 0) = q(p, ke);
        });
        ParallelFor(epos.extent(0), m.Ne, [=](std::size_t i, std::size_t ke) {
            const double vx0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 0);
            const double vx1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 1)), 0);
            const double vy0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 1);
            const double vy2 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 2)), 1);
            dqei(i, ke, 0) = ex(vx0 + 0.5 * (epos(i, 0) + 1.0) * (vx1 - vx0),
                                vy0 + 0.5 * (epos(i, 1) + 1.0) * (vy2 - vy0), tsec);
        });
    }

    ExactSol exact_;
    FElib::data::MeshFieldAnalysisNumerror2D analysis_;
    FElib::data::MeshField2D* qexact_ = nullptr;
    const FElib::data::MeshField2D* q_ = nullptr;
};

}  // namespace advect2d
}  // namespace FElibSample
