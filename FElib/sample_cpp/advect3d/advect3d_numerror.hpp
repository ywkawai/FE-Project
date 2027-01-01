/*
 * @par Description
 * The analysis of the numerical errors of sample_cpp/advect3d (C++ version of
 * sample/advect3d/mod_advect3d_numerror.f90): reads PARAM_ADVECT3D_NUMERROR
 * and gives the numerical and exact solutions to the analysis of FElib
 * (data/scale_meshfield_analysis_numerror), which writes LOG_NUMERROR.peall.
 *
 * Usage, as the Fortran version:
 *   Advect3DNumerror numerror(conf, comm, mesh, refElem, exact, nstep);   // Init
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
#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"

namespace FElibSample {
namespace advect3d {

//! The exact solution: the initial profile at the upwind position
//! (trivially copyable: called in the kernels). The parameters of the flow are
//! those at the initialization (Fortran: copied by advect3d_numerror_Init).
struct ExactSol {
    fieldutil::Profile3D shape;
    std::array<double, 6> shape_params;
    fieldutil::Flow3D flow;
    std::array<double, 6> flow_params;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double pi;
    double operator()(double x, double y, double z, double tsec) const
    {
        double ux = 0.0, uy = 0.0, uz = 0.0;
        fieldutil::GetUpwindPos3D(flow, x, y, z, flow_params.data(), tsec, xmin, xmax, ymin, ymax, zmin, zmax, ux, uy,
                                  uz);
        return fieldutil::GetProfile3DTracer(shape, ux, uy, uz, shape_params.data(), pi);
    }
};

class Advect3DNumerror {
public:
    //! Reads PARAM_ADVECT3D_NUMERROR of conf and opens the log (Fortran advect3d_numerror_Init).
    //! @param mesh, refElem must outlive this object.
    //! @param nstep number of time steps (TIME_NSTEP).
    Advect3DNumerror(const std::string& conf, MPI_Comm comm, const FElib::mesh::MeshBase3D& mesh,
                     const FElib::element::HexahedralElement& refElem, const ExactSol& exact, int nstep)
        : exact_(exact), analysis_(MakeAnalysis(conf, comm, mesh, refElem, nstep))
    {
        analysis_.Regist("q", "1");
    }

    //! Analyzes the errors of q if istep is a step of the analysis, and then
    //! sets qexact (Fortran advect3d_numerror_eval). Call it every step.
    void Eval(FElib::data::MeshField3D& qexact, const FElib::data::MeshField3D& q, int istep, double tsec)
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

    FElib::data::MeshFieldAnalysisNumerror3D MakeAnalysis(const std::string& conf, MPI_Comm comm,
                                                          const FElib::mesh::MeshBase3D& mesh,
                                                          const FElib::element::HexahedralElement& refElem,
                                                          int nstep)
    {
        Params p;
        FElib::common::LogInfo("advect3d_numerror_init", "Setup");
#define NML(v) {#v, p.v}
        FElib::common::ReadNamelist(conf, "PARAM_ADVECT3D_NUMERROR",
                                    {NML(PolyOrderErrorCheck), NML(LOG_OUT_BASENAME), NML(LOG_STEP_INTERVAL)},
                                    "advect3d_numerror_init");
#undef NML
        return FElib::data::MeshFieldAnalysisNumerror3D(
            comm, mesh, refElem, p.PolyOrderErrorCheck, p.LOG_OUT_BASENAME, p.LOG_STEP_INTERVAL, nstep,
            [this](int n, const FElib::mesh::LocalMesh3D& lc, double tsec, const FElib::data::NumerrorData& d) {
                SetData(n, lc, tsec, d);
            });
    }

    //! The numerical and exact solutions at the nodes and the exact solution at
    //! the integration points of local mesh n; qexact is set too (Fortran set_data_lc).
    //! The integration points are mapped with the vertices 0, 1, 2 and 4 of the
    //! element (Fortran EToV(ke,1), (ke,2), (ke,3), (ke,5)).
    void SetData(int n, const FElib::mesh::LocalMesh3D& lc, double tsec, const FElib::data::NumerrorData& d)
    {
        using FElib::utility::ParallelFor;
        const auto m = lc.DeviceData();
        const auto q = q_->Local(n).DeviceData().val;
        const auto qexact = qexact_->Local(n).DeviceData().val;
        const auto dq = d.q, dqe = d.qexact, dqei = d.qexact_intrp;
        const auto epos = d.intrp_epos;
        const ExactSol ex = exact_;
        ParallelFor(q.extent(0), m.Ne, [=](std::size_t p, std::size_t ke) {
            const double v = ex(m.pos_en(p, ke, 0), m.pos_en(p, ke, 1), m.pos_en(p, ke, 2), tsec);
            qexact(p, ke) = v;
            dqe(p, ke, 0) = v;
            dq(p, ke, 0) = q(p, ke);
        });
        ParallelFor(epos.extent(0), m.Ne, [=](std::size_t i, std::size_t ke) {
            const double vx0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 0);
            const double vx1 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 1)), 0);
            const double vy0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 1);
            const double vy2 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 2)), 1);
            const double vz0 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 0)), 2);
            const double vz4 = m.pos_ev(static_cast<std::size_t>(m.EToV(ke, 4)), 2);
            dqei(i, ke, 0) = ex(vx0 + 0.5 * (epos(i, 0) + 1.0) * (vx1 - vx0), vy0 + 0.5 * (epos(i, 1) + 1.0) * (vy2 - vy0),
                                vz0 + 0.5 * (epos(i, 2) + 1.0) * (vz4 - vz0), tsec);
        });
    }

    ExactSol exact_;
    FElib::data::MeshFieldAnalysisNumerror3D analysis_;
    FElib::data::MeshField3D* qexact_ = nullptr;
    const FElib::data::MeshField3D* q_ = nullptr;
};

}  // namespace advect3d
}  // namespace FElibSample
