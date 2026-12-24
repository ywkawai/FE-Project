/*
 * @par Description
 * Explicit numerical diffusion for the atmospheric dynamical core: the prognostic variables (and
 * the tracers) are advanced with a tendency
 *   (-1)^(N+1) div( rho nu grad( lap^(N-1) q ) ),   N = laplacian_num,
 * where q is the specific quantity (var / rho; DDENS: var itself, without rho in the flux). The
 * horizontal and the vertical parts have separate coefficients and separate Laplacians. The
 * discretization is the local DGM (e.g. Cockburn and Shu, 1998): one-sided values at the faces,
 * from opposite sides for the gradient and for the divergence.
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_numdiff.F90
 * (AtmDyn_Nonhydro3D_Numdiff: Init, setup_targets, setup_bndinfo, Apply, Final).
 *
 * Usage, after the step of the dynamical core and that of the tracer advection:
 *   AtmDynNumdiff numdiff(proc, mesh, &op, dyn.BoundaryCond(), params, tracers);
 *   numdiff.Apply(prg, aux, qtrc);
 *
 * One call of Apply, for each of nsubstep substeps (forward Euler with dt / nsubstep):
 *   exchange the halos of the prognostic variables
 *   for each batch of (up to batch_size) quantities, whose halos are exchanged together:
 *     the work fields of the scalars that are not prognostic variables (PT - PT_hyd, tracers)
 *     grad q; then (N - 1) times: Laplacian, its gradient
 *     the divergence of the flux and the update, DDENS last
 *
 * As in Fortran:
 *  - The derivatives are those along the computational coordinates: the metrics of the
 *    terrain-following coordinate (Gsqrt, G13, G23) are not taken into account.
 *  - The pressure is not updated.
 *  - For N > 1, the conditions at the walls are applied to the horizontal Laplacian but not to the
 *    vertical one. So with coef_v /= 0, the vertical part is not consistent at the top and the bottom
 *    for the momentum with NOSLIP and for MOMZ with SLIP (the other variables are not affected).
 *
 * Differences from the Fortran version:
 *  - The parameters are given by NumdiffParams instead of the namelist PARAM_ATMOS_DYN_NUMDIFF, and
 *    the tracers to the constructor (Fortran sets up the list of the quantities at the first call).
 *  - The wall flags is_bound are kept as factors (0 at a wall, 1 elsewhere) and rho is included by
 *    factors, so that the loops over the face nodes have no branch and are vectorized on the host.
 *  - The gradient and the divergence are computed with element::FusedGrad and FusedDiv; FusedDiv
 *    divides by Gsqrt, so its result is multiplied by Gsqrt (the difference is a rounding error).
 *    The update is done in the loop of the divergence.
 *  - The fields of the Laplacians are allocated only if N > 1.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "common/scale_proc_context.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace fluid_dyn_solver {

//! Parameters of the numerical diffusion (the Fortran namelist PARAM_ATMOS_DYN_NUMDIFF).
struct NumdiffParams {
    int laplacian_num = 1;            //< ND_LAPLACIAN_NUM (N >= 1): 1: Laplacian, 2: biharmonic
    Real coef_h = 0.0, coef_v = 0.0;  //< ND_COEF_h, ND_COEF_v [m^(2N)/s]
    bool diffuse_dens = true;         //< ND_DIFFUSE_DENS: DDENS is diffused
    bool diffuse_qtrc = false;        //< ND_DIFFUSE_QTRC: the advected tracers are diffused
    std::string therm_type = "DRHOT";  //< ND_THERM_TYPE: DRHOT (DRHOT / DENS) or PT (PT - PT_hyd)
    int nsubstep = 1;                 //< ND_NSUBSTEP: substeps in a step (stable for dt / nsubstep < 2 / lambda_max)
    int batch_size = -1;              //< ND_BATCH_SIZE: quantities whose halos are exchanged at once (<= 0: all)
    Real dt = 0.0;                    //< the step of the dynamical core [s] (> 0)
};

class AtmDynNumdiff {
public:
    //! Collective over proc.comm.
    //! @param proc communicator of the processes of mesh (its size and rank must equal the mesh's).
    //! @param mesh mesh; must outlive this object.
    //! @param op element operation for the element of mesh; must outlive this object.
    //! @param bnd boundary conditions on mesh, those of the dynamical core; must outlive this object.
    //! @param tracers all the tracers, in the order of the fields given to Apply.
    //! @throws std::invalid_argument for an invalid parameter or an op that does not match the element.
    AtmDynNumdiff(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh, ElemOpRef op,
                  const AtmDynBnd& bnd, const NumdiffParams& params, const std::vector<TracerSpec>& tracers = {});
    ~AtmDynNumdiff();

    AtmDynNumdiff(const AtmDynNumdiff&) = delete;
    AtmDynNumdiff& operator=(const AtmDynNumdiff&) = delete;

    //! Advances prg and, with diffuse_qtrc, the advected tracers qtrc (mixing ratios) by dt.
    //! @param aux only DENS_hyd (its halo must be filled) and THERM_hyd are read.
    //! @throws std::invalid_argument if the number of qtrc is not that of the tracers (with
    //!         diffuse_qtrc), or a field is not on the mesh.
    void Apply(PrgVars& prg, AuxVars& aux, const std::vector<MeshField3D*>& qtrc = {});

    const NumdiffParams& Params() const noexcept { return params_; }
    //! The number of the diffused quantities.
    int TargetNum() const noexcept { return static_cast<int>(targets_.size()); }

private:
    //! A diffused quantity (Fortran NumdiffTarget).
    struct Target {
        enum Kind { kProg, kPT, kQtrc } kind;
        int id;            //< kPrgVar* (kProg, kPT) or the index of the tracer
        int bc_id;         //< the variable for the boundary conditions (kPrgVar*)
        bool divide_dens;  //< q = var / DENS
        bool wall_copy;    //< the values at the walls are copied from the inner side (zero normal gradient)
        bool mul_dens;     //< the flux is multiplied by DENS
    };
    //! The work fields of a quantity in a batch.
    struct Work {
        MeshField3D *gx, *gy, *gz, *lap_h, *lap_v;
    };

    template <typename ElemOp>
    void ApplyBatch(const ElemOp& op, std::size_t is, std::size_t ie, PrgVars& prg, AuxVars& aux,
                    const std::vector<MeshField3D*>& qtrc);
    //! g = grad(varh; varv in the vertical), of var / DENS if divide_dens.
    template <typename ElemOp>
    void CalGrad(const ElemOp& op, int n, Work& w, const MeshField3D& varh, const MeshField3D& varv,
                 const MeshField3D& DDENS, const MeshField3D& DENS_hyd, bool divide_dens);
    template <typename ElemOp>
    void CalLaplacian(const ElemOp& op, int n, Work& w);
    //! upd += dt * tendency (/ DENS for a tracer).
    template <typename ElemOp>
    void UpdateVar(const ElemOp& op, int n, const Work& w, const Target& t, MeshField3D& upd,
                   const MeshField3D& DDENS, const MeshField3D& DENS_hyd);
    void Exchange(data::MeshFieldCommCubeDom3D& comm, const std::vector<MeshField3D*>& f);
    void CheckOnMesh(const MeshField3D* f) const;
    element::DivMetric Metric(int n) const;

    common::ProcContext proc_;
    const mesh::MeshCubeDom3D* mesh_ = nullptr;
    ElemOpRef op_;
    const AtmDynBnd* bnd_ = nullptr;
    NumdiffParams params_;
    std::size_t tracer_num_ = 0;
    bool calc_v_ = false;           //< coef_v != 0
    std::vector<Target> targets_;   //< in the order of the update
    std::size_t batch_ = 0;

    std::vector<MeshField3D> flux_, lap_, scalar_;  //< flux and Laplacians of a batch, PT - PT_hyd and tracers
    std::unique_ptr<MeshField3D> zero_;              //< the vertical components if coef_v = 0
    std::vector<Work> work_;                         //< [batch_]
    //! (NfpTot, Ne) of each local mesh: 0 at the walls (is_bound_even, is_bound_odd), 1 elsewhere
    std::vector<utility::DualArray<Real>> inner_even_, inner_odd_;
    utility::DualArray<Real> face_, node_;  //< work of the kernels

    std::unique_ptr<data::MeshFieldCommCubeDom3D> comm_prg_, comm_flux_, comm_lap_, comm_scalar_;
};

}  // namespace fluid_dyn_solver
}  // namespace FElib
