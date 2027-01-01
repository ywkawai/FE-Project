/*
 * @par Description
 * Analysis of the numerical errors of mesh fields against exact solutions.
 * Ported from FElib/src/data/scale_meshfield_analysis_numerror_base.F90 and
 * scale_meshfield_analysis_numerror.F90 (1D, 2D and 3D).
 * The 1D, 2D and 3D classes are one template, MeshFieldAnalysisNumerror<NDim>.
 *
 * At the steps of the analysis (the first step, every log_step_interval steps,
 * and after the last step), the L1, L2 and Linf errors, and the dissipation and
 * dispersion errors (Ediss, Edisp) of every registered variable are written to
 * <log_basename>.peall by the master process, in the format of the Fortran version:
 *            L1_error   (q)           L2_error   (q)  ...
 *   tsec=    0.00000000E+00     2.00025933E-05 ...
 * The L1/L2 errors and the means are integrated at the Gauss-Legendre points
 * of order PolyOrderErrorCheck; the Linf error is taken at the nodes.
 *
 * The program gives the numerical and exact solutions with a callback, called
 * on the host once per local mesh at the steps of the analysis. The callback
 * receives device views and fills them with kernels (ParallelFor). Unlike the
 * Fortran version (a procedure pointer and an object of a type extending
 * MeshFieldAnalysisNumerrorInfoBase), the data the callback needs are captured
 * by the callback (a lambda).
 *
 * The errors are computed on the device: one thread per element writes the
 * partial sums of its element, which are summed on the host in the order of
 * the elements (as the serial Fortran loop) and over the processes (MPI_Allreduce).
 *
 * Usage:
 *   data::MeshFieldAnalysisNumerror1D numerror(comm, mesh, refElem, 6, "LOG_NUMERROR", 10, nstep,
 *       [&](int n, const mesh::LocalMesh1D& lc, Real tsec, const data::NumerrorData& d) { ... });
 *   const int vid = numerror.Regist("q", "1");
 *   numerror.Evaluate(nowstep, tsec);   // every step; it decides whether to analyze
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_line.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "mesh/scale_mesh_base1d.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace data {

using Real = double;

//! Dimension-independent part (Fortran MeshFieldAnalysisNumerrorBase).
class MeshFieldAnalysisNumerrorBase {
public:
    virtual ~MeshFieldAnalysisNumerrorBase();
    MeshFieldAnalysisNumerrorBase(const MeshFieldAnalysisNumerrorBase&) = delete;
    MeshFieldAnalysisNumerrorBase& operator=(const MeshFieldAnalysisNumerrorBase&) = delete;

    //! Registers a variable (its columns are added to the header of the log).
    //! @return its ID (0-based): the index of the last dimension of the views of the callback.
    //! @throws std::logic_error after the first Evaluate.
    int Regist(const std::string& varname, const std::string& unit);

    int VarNum() const noexcept { return var_num_; }
    int PolyOrderErrorCheck() const noexcept { return porder_error_check_; }
    int IntrpNp() const noexcept { return intrp_np_; }

    //! Fortran ES18.8 (e.g. "    2.00025933E-05"), used for the log.
    static std::string FormatES18_8(Real v);

protected:
    //! Partial sums of a process, per variable.
    struct ErrorSums {
        std::vector<Real> l1, l2, linf, numsol, exactsol;
    };
    struct Covariances {
        std::vector<Real> numsol_numsol, numsol_exactsol, exactsol_exactsol;
    };

    //! @param log_basename the log is <log_basename>.peall, opened by the master process (rank 0 of comm).
    //! @param nstep number of time steps (Fortran TIME_NSTEP): steps after it are always analyzed.
    //! @throws std::invalid_argument for porder_error_check < 1 or log_step_interval < 1.
    //! @throws std::runtime_error if the log cannot be opened.
    MeshFieldAnalysisNumerrorBase(MPI_Comm comm, int porder_error_check, int intrp_np,
                                  const std::string& log_basename, int log_step_interval, int nstep);

    //! Fortran meshfield_analysis_numerror_base_evaluate: error(tsec) returns the partial sums of
    //! this process; covariance(tsec, numsol_mean, exactsol_mean) the partial covariances.
    void EvaluateBase(int tstep, Real tsec, Real dom_vol, const std::function<ErrorSums(Real)>& error,
                      const std::function<Covariances(Real, const std::vector<Real>&, const std::vector<Real>&)>&
                          covariance);

    MPI_Comm comm_ = MPI_COMM_NULL;
    bool ismaster_ = false;
    int var_num_ = 0;
    int porder_error_check_ = 0;
    int intrp_np_ = 0;
    bool evaluated_ = false;

private:
    bool DoStep(int tstep);
    std::vector<Real> AllReduce(const std::vector<Real>& lc, MPI_Op op) const;

    int log_step_interval_ = 0;
    int log_rstep_ = 0;
    int nstep_ = 0;
    bool output_error_first_ = true;
    std::ofstream log_;
};

//! Device buffers of one local mesh, filled by the callback (Fortran set_data_lc).
struct NumerrorData {
    utility::View<Real, 3, utility::DeviceSpace> q;             //!< (Np, Ne, VarNum): numerical solution
    utility::View<Real, 3, utility::DeviceSpace> qexact;        //!< (Np, Ne, VarNum): exact solution at the nodes
    utility::View<Real, 3, utility::DeviceSpace> qexact_intrp;  //!< (IntrpNp, Ne, VarNum): at the Gauss-Legendre points
    //! (IntrpNp, NDim): the coordinates of the points in [-1, 1] (Fortran epos_intrp).
    utility::View<const Real, 2, utility::DeviceSpace> intrp_epos;
};
using NumerrorData1D = NumerrorData;
using NumerrorData2D = NumerrorData;
using NumerrorData3D = NumerrorData;

namespace detail {
template <int NDim>
struct NumerrorTypes;
template <>
struct NumerrorTypes<1> {
    using Mesh = mesh::MeshBase1D;
    using LocalMesh = mesh::LocalMesh1D;
    using Elem = element::LineElement;
};
template <>
struct NumerrorTypes<2> {
    using Mesh = mesh::MeshBase2D;
    using LocalMesh = mesh::LocalMesh2D;
    using Elem = element::QuadrilateralElement;
};
template <>
struct NumerrorTypes<3> {
    using Mesh = mesh::MeshBase3D;
    using LocalMesh = mesh::LocalMesh3D;
    using Elem = element::HexahedralElement;
};
}  // namespace detail

//! Numerical errors of NDim-dimensional fields (Fortran MeshFieldAnalysisNumerror1D/2D/3D).
template <int NDim>
class MeshFieldAnalysisNumerror final : public MeshFieldAnalysisNumerrorBase {
public:
    using Mesh = typename detail::NumerrorTypes<NDim>::Mesh;
    using LocalMesh = typename detail::NumerrorTypes<NDim>::LocalMesh;
    using Elem = typename detail::NumerrorTypes<NDim>::Elem;

    //! Called on the host for each local mesh n at the steps of the analysis; fills d on the device.
    using SetData = std::function<void(int n, const LocalMesh& lcmesh, Real tsec, const NumerrorData& d)>;

    //! @param mesh, refElem must outlive this object.
    //! @param porder_error_check number of Gauss-Legendre points of the integration in each
    //!        direction of an element (IntrpNp = porder_error_check^NDim).
    //! See MeshFieldAnalysisNumerrorBase for the other parameters and the exceptions.
    MeshFieldAnalysisNumerror(MPI_Comm comm, const Mesh& mesh, const Elem& refElem, int porder_error_check,
                              const std::string& log_basename, int log_step_interval, int nstep,
                              SetData set_data);
    ~MeshFieldAnalysisNumerror() override;

    //! Analyzes the errors if tstep is a step of the analysis (call it every step).
    void Evaluate(int tstep, Real tsec);

private:
    struct LocalBuffers;
    void PrepareBuffers();
    //! The buffers of local mesh n as given to the callback.
    NumerrorData Data(int n) const;
    //! Adds the partial sums of local mesh n (Fortran meshfield_analysis_numerror_base_evaluate_error_lc).
    void EvaluateErrorLocal(int n, ErrorSums& sums);
    //! Adds the partial covariances of local mesh n (Fortran ..._evaluate_covariance_lc).
    void EvaluateCovarianceLocal(int n, const std::vector<Real>& numsol_mean, const std::vector<Real>& exactsol_mean,
                                 Covariances& sums);

    const Mesh* mesh_;
    const Elem* refElem_;
    SetData set_data_;
    utility::DualArray<Real> intrp_mat_;   //!< (IntrpNp, Np)
    utility::DualArray<Real> intw_intrp_;  //!< (IntrpNp)
    utility::DualArray<Real> epos_intrp_;  //!< (IntrpNp, NDim)
    std::vector<std::unique_ptr<LocalBuffers>> buf_;
};

using MeshFieldAnalysisNumerror1D = MeshFieldAnalysisNumerror<1>;
using MeshFieldAnalysisNumerror2D = MeshFieldAnalysisNumerror<2>;
using MeshFieldAnalysisNumerror3D = MeshFieldAnalysisNumerror<3>;
extern template class MeshFieldAnalysisNumerror<1>;
extern template class MeshFieldAnalysisNumerror<2>;
extern template class MeshFieldAnalysisNumerror<3>;

}  // namespace data
}  // namespace FElib
