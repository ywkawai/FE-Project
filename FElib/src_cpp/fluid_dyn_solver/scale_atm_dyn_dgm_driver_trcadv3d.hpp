/*
 * @par Description
 * Driver of the tracer advection (DGM): advances the tracers (mixing ratios) by one
 * time step with an explicit RK scheme, the halo exchange, the boundary conditions, the
 * limiter and the modal filter.
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.F90
 * (AtmDynDGMDriver_trcadv3d: Init, update, setup_trcbuf, Final).
 *
 * Usage in a step coupled with the dynamical core:
 *   auto mflx = trc.MassFlux();
 *   dyn.Update(prg, aux, tp, coriolis, &mflx);   // the averaged mass flux
 *   trc.Update(qtrc, rhoq_tp, prg, aux);
 * With only_traceradv, dyn.Update is not called, and the tracers are advected by the flow
 * (MOMX, MOMY, MOMZ) and the density of prg, which are not changed.
 *
 * The mesh is MeshCubeDom3D or MeshCubedSphereDom3D. The horizontal mass flux is exchanged as a
 * vector (on the cubed sphere, its components are converted at the edges of the panels).
 *
 * One step (Update), as in Fortran update:
 *   exchange the halos of the mass flux, apply its boundary conditions, and compute the
 *   quantities common to all the tracers and stages     (PROF ATM_DYN_trc_update_pre)
 *   for each RK stage, for all the advected tracers together   (ATM_DYN_trc_update)
 *     exchange the halos of the tracers; numerical flux and FCT coefficients (CalcFctCoef)
 *     exchange the halos of the FCT coefficients; tendencies (CalTend) and the stage update
 *     (TimeIntRK::AdvanceTracerVar)
 *     after the last stage: the modal filter (or the adjustment to the modal filter of the density), if
 *     enabled, and TMAR, if the limiter is enabled
 *   convert the tracers to the mixing ratios to the final density (after the modal filter of
 *   the dynamical core)
 *   the tracers that are not advected: only the tendencies RHOQ_tp are applied
 *   with tracers that have mass (or a gas constant or specific heats): the specific heats and the pressure of
 *   the new state and, if the limiter is enabled, the negative fixer    (ATM_DYN_trc_negative_fixer)
 *
 * Differences from the Fortran version:
 *  - If all the tracers are passive, the negative values that remain in an element are removed with TMAR also
 *    when the tracers are coupled with the dynamical core, and the specific heats, the pressure and the
 *    prognostic variables are not changed. Fortran uses TMAR only with ONLY_TRACERADV_FLAG and otherwise
 *    always the negative fixer (cloud::NegativeFixer). The two agree for the tracers, but the fixer computes
 *    DRHOT again from the pressure, which changes it by a rounding error.
 *  - With only_traceradv, the coefficients of the stabilization term are computed from the copy of
 *    the flow in the mass flux after its exchange. Fortran exchanges the prognostic variables for it.
 *  - The list of the tracers is given to the constructor, so the tracers must be registered
 *    before (Fortran reads scale_tracer at the first call of update). The model passes that of the
 *    SCALE library (common::TracerGet); this driver does not depend on it.
 *  - With the limiter, a scheme that is not in the Shu-Osher form (e.g. ERK_RK4) throws (Fortran
 *    divides by 0).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <variant>
#include <vector>

#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"
#include "common/scale_proc_context.hpp"
#include "common/scale_timeint_rk.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_base.hpp"
#include "element/scale_element_modalfilter.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_base.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_trcadvect3d_heve.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

namespace FElib {
namespace fluid_dyn_solver {

//! Parameters of the driver (the Fortran namelists PARAM_ATMOS_DYN and
//! PARAM_ATMOS_DYN_TRACER_MODALFILTER).
struct DriverTrcAdv3DParams {
    std::string tint_type = "ERK_SSP_3s3o";  //!< TINTEG_TYPE_TRACER (an explicit scheme)
    Real dt = 0.0;                           //!< TIME_DT [s] (> 0): the step of the dynamical core
    bool only_traceradv = false;             //!< ONLY_TRACERADV_FLAG
    bool disable_limiter = false;            //!< TRACERADV_DISABLE_LIMITER: neither FCT nor TMAR
    bool modal_filter_flag = false;          //!< TRACERADV_MODALFILTER_FLAG
    element::ModalFilterParams mf_h{2.0 / 3.0, 36.0, 16}, mf_v{2.0 / 3.0, 36.0, 16};
    //! MODALFILTER_FLAG of the dynamical core. If only the density is filtered, the tracers are adjusted so that a
    //! uniform tracer stays uniform (not used with only_traceradv).
    bool dyn_modal_filter_flag = false;
};

//! What the driver needs to know about a tracer.
struct TracerSpec {
    std::string name;
    bool advc = true;   //!< TRACER_ADVC: advected
    atmosphere::TracerThermo thermo = {};  //!< the mass and the specific heats; passive by default
};

class AtmDynDGMDriverTrcAdv3D {
public:
    //! Collective over proc.comm.
    //! @param proc communicator of the processes of mesh (its size and rank must equal the mesh's).
    //! @param mesh mesh; must outlive the driver.
    //! @param op element operation for the element of mesh; must outlive the driver.
    //! @param bnd boundary conditions on mesh, those of the dynamical core; must outlive the driver.
    //! @param tracers all the tracers, in the order of the fields given to Update.
    //! @throws std::invalid_argument for an unsupported setting or tracer, a non-positive dt,
    //!         an op that does not match the element, or proc that does not match mesh.
    AtmDynDGMDriverTrcAdv3D(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh, ElemOpRef op,
                            const AtmDynBnd& bnd, const DriverTrcAdv3DParams& params,
                            const std::vector<TracerSpec>& tracers);
    //! The same on the cubed sphere.
    AtmDynDGMDriverTrcAdv3D(const common::ProcContext& proc, const mesh::MeshCubedSphereDom3D& mesh, ElemOpRef op,
                            const AtmDynBnd& bnd, const DriverTrcAdv3DParams& params,
                            const std::vector<TracerSpec>& tracers);
    ~AtmDynDGMDriverTrcAdv3D();

    AtmDynDGMDriverTrcAdv3D(const AtmDynDGMDriverTrcAdv3D&) = delete;
    AtmDynDGMDriverTrcAdv3D& operator=(const AtmDynDGMDriverTrcAdv3D&) = delete;

    //! The fields that AtmDynDGMDriverNonhydro3D::Update fills for the next Update (not used with
    //! only_traceradv).
    TracerMassFlux MassFlux();

    //! Advances the tracers by one time step dt.
    //! @param qtrc the mixing ratios of the tracers (in/out)
    //! @param rhoq_tp the tendencies of rho q by physical processes
    //! @param prg the state after the step of the dynamical core. DDENS and THERM are changed by the negative
    //!        fixer (Moist(), with the limiter and without only_traceradv), otherwise prg is only read.
    //! @param aux DENS_hyd is read; with only_traceradv its halo must be filled
    //!        (AtmDynDGMDriverNonhydro3D::SetHydrostaticState). With Moist(), Rtot, CVtot, CPtot and PRES are
    //!        set to those of the new state (interior), and THERM_hyd is also read.
    //! @throws std::invalid_argument if the numbers of the fields are not that of the tracers, or a
    //!         field is not on the mesh of the driver.
    void Update(const std::vector<MeshField3D*>& qtrc, const std::vector<const MeshField3D*>& rhoq_tp, PrgVars& prg,
                AuxVars& aux);

    const DriverTrcAdv3DParams& Params() const noexcept { return params_; }
    int TracerNum() const noexcept { return static_cast<int>(tracers_.size()); }
    int AdvectedTracerNum() const noexcept { return static_cast<int>(advected_.size()); }
    //! Whether the specific heats of the air depend on the tracers.
    bool Moist() const noexcept { return moist_.has_value(); }

private:
    //! Makes the halo exchange of (scalars, horizontal vectors) on the mesh.
    using CommFactory = std::function<std::unique_ptr<data::MeshFieldCommBase>(int, int)>;

    AtmDynDGMDriverTrcAdv3D(const common::ProcContext& proc, const mesh::MeshBase3D& mesh, ElemOpRef op,
                            const AtmDynBnd& bnd, const DriverTrcAdv3DParams& params,
                            const std::vector<TracerSpec>& tracers, const CommFactory& make_comm);

    //! The arguments of Update.
    struct StepFields {
        const std::vector<MeshField3D*>& qtrc;
        const std::vector<const MeshField3D*>& rhoq_tp;
        PrgVars& prg;
        AuxVars& aux;
    };
    //! An advected tracer and its work fields.
    struct AdvectedTracer {
        int iq;  //!< the index in all the tracers
        MeshField3D QTRC, FCT_coef;
        MeshField3D bnd_numflux, bnd_upw_sign;  //!< kNodesFaceVal
    };
    // The parts of a step. n is the index of a local mesh, and iq that of a tracer.
    void PrepareMassFlux(const StepFields& f);
    template <typename ElemOp>
    void UpdateAdvectedTracers(const ElemOp& elem_op, const StepFields& f);
    template <typename ElemOp>
    void UpdateOtherTracers(const StepFields& f);
    void UpdatePressureSpecificHeat(const StepFields& f);
    void FixNegativeVal(const StepFields& f);

    void ExchangeAdvectedTracers(data::MeshFieldCommBase& comm, MeshField3D AdvectedTracer::*field);
    void CalcFctCoef(AdvectedTracer& trc, const StepFields& f, int n, int rkstage);
    void AdvanceTracer(MeshField3D& QTRC, const StepFields& f, int iq, int n, int rkstage);
    template <typename ElemOp>
    void ApplyModalFilter(MeshField3D& QTRC, const StepFields& f, int n);
    void ConvertToFinalDensity(MeshField3D& QTRC, const MeshField3D& QTRC_tmp, const StepFields& f, int n);

    trcadvect3d::MassFluxViews GetMassFluxViews(int n) const;
    trcadvect3d::AlphDensViews GetAlphDensViews(int n) const;
    void CheckTimeIntScheme() const;
    void CheckOnMesh(const MeshField3D* f) const;

    common::ProcContext proc_;
    const mesh::MeshBase3D* mesh_ = nullptr;
    ElemOpRef op_;
    const AtmDynBnd* bnd_ = nullptr;
    DriverTrcAdv3DParams params_;
    std::vector<TracerSpec> tracers_;

    trcadvect3d::TrcAdvect3DHeve scheme_;
    std::vector<common::TimeIntRK<2>> tint_;  //!< one per local mesh
    AtmDynModalFilter filter_apply_;
    ModalFilterVariant filter_;  //!< empty without modal_filter_flag

    MeshField3D DDENS_TRC_, DDENS0_TRC_, MFLX_x_tavg_, MFLX_y_tavg_, MFLX_z_tavg_;
    MeshField3D alphaDensM_, alphaDensP_, bnd_momflx_M_, bnd_momflx_P_, bnd_JFscale_;  //!< kNodesFaceVal
    MeshField3D CFLX_x_, CFLX_y_, CFLX_z_;
    MeshField3D QTRC_tmp_;  //!< work of the tracers that are not advected
    std::vector<AdvectedTracer> advected_;

    std::unique_ptr<data::MeshFieldCommBase> comm_mflx_;             //!< (DDENS_TRC,) MFLX_z, MFLX_x/y (h-vector)
    std::unique_ptr<data::MeshFieldCommBase> comm_qtrc_, comm_fct_;  //!< all the advected tracers
    bool dyn_mflx_given_ = false;  //!< MassFlux() has been called

    //! For the tracers that are not passive.
    struct MoistWork {
        std::vector<atmosphere::TracerThermo> thermo;
        MeshField3D QDRY, DPRES;
        cloud::NegativeFixer negative_fixer;
    };
    std::optional<MoistWork> moist_;  //!< empty if all the tracers are passive
};

}  // namespace fluid_dyn_solver
}  // namespace FElib
