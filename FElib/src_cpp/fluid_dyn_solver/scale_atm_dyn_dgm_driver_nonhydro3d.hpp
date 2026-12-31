/*
 * @par Description
 * Driver of the regional and global atmospheric nonhydrostatic 3D dynamical core (DGM):
 * advances the prognostic variables by one time step with the explicit or IMEX RK
 * scheme, the halo exchange, the boundary conditions and the modal filter.
 * Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_driver_nonhydro3d.F90
 * (AtmDynDGMDriver_nonhydro3d: Init, update, update_phyd_hgrad, Final), for the
 * RHOT HEVE and HEVI schemes without the hiding of the halo exchange.
 *
 * One step (Update), as in Fortran update:
 *   HEVI: keep the state at the time level n           (PROF ATM_DYN_update_pre)
 *   for each RK stage:
 *     HEVI: for each local mesh: implicit tendencies    (ATM_DYN_cal_vi)
 *                          (RhotHevi::CalVi) and the update with them (ATM_DYN_store_impl)
 *     exchange the halos of the prognostic variables  (ATM_DYN_exchange_prgv)
 *     PRES, DPRES (CalcPressure)                       (ATM_DYN_cal_pres)
 *     exchange the halo of DPRES                       (ATM_DYN_exchange_prgv)
 *     for each local mesh: boundary conditions         (ATM_DYN_applyBC_prgv)
 *     for each local mesh: tendencies into the tendency buffers of the RK scheme
 *                          (CalTend of the scheme)     (ATM_DYN_update_caltend_ex)
 *                          the sponge layer, if enabled (ATM_DYN_caltend_sponge)
 *                          the mass flux for the tracers, if given (ATM_DYN_tavg_mflx)
 *                          and the stage update        (ATM_DYN_update_advance)
 *   HEVI: release the LU factors kept within the step
 *   modal filter, if enabled                           (ATM_DYN_update_modalfilter)
 *   PRES, DPRES of the new state                       (ATM_DYN_update_post)
 * The items are measured with common::ProfStart/ProfEnd (level 2), with the
 * same names as Fortran, so that the reports can be compared; they need the
 * profiler of the SCALE library (scale_cbind_scalelib), i.e. a program using
 * this driver links the Fortran FElib and the SCALE library.
 *
 * The element operation is chosen at run time (ElemOpRef, as the Fortran
 * Element_Operation_Type): Update dispatches once (std::visit) to the code of
 * the element operation, whose kernels are the same as with a compile-time type.
 *
 * Data: the fields stay on the device (DeviceData().val; the host arrays without
 * OpenACC). The caller owns the prognostic, auxiliary and physical-tendency
 * fields (PrgVars, AuxVars, PhyTends; to be revisited with the variable managers
 * in S5); the driver owns the auxiliary variables of the dynamical core (DPRES,
 * DPhydDx, DPhydDy), the halo exchange, the RK schemes of the local meshes, the
 * scheme, the boundary conditions and the modal filter.
 *
 * Differences from the Fortran version:
 *  - Only the RHOT schemes: HEVE (EQS_TYPE NONHYDRO3D_HEVE / NONHYDRO3D_RHOT_HEVE)
 *    with an explicit RK scheme, and HEVI (NONHYDRO3D_HEVI / NONHYDRO3D_RHOT_HEVI) with
 *    an IMEX one, on MeshCubeDom3D; the same names with the prefix GLOBAL on
 *    MeshCubedSphereDom3D (shallow atmosphere). NONE on both meshes: only the tendencies of the physical
 *    processes (NoDynamics), with an explicit RK scheme. No hiding of the halo exchange.
 *    Other settings and combinations throw std::invalid_argument (Fortran does
 *    not check the combinations of EQS_TYPE with TINTEG_TYPE and the mesh).
 *  - The parameters are given (DriverParams) instead of read from the namelists.
 *  - The halos of the hydrostatic fields are exchanged by SetHydrostaticState
 *    (in Fortran, by the variable managers of the model), which also computes
 *    DPhydDx and DPhydDy (Fortran update_phyd_hgrad).
 *  - The communicator is given (common::ProcContext) instead of PRC_LOCAL_COMM_WORLD.
 *    The driver holds halo-exchange objects: destroy it before MPI_Finalize.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <functional>
#include <initializer_list>
#include <memory>
#include <optional>
#include <string>
#include <variant>
#include <vector>

#include "common/scale_proc_context.hpp"
#include "common/scale_timeint_rk.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_base.hpp"
#include "element/scale_element_modalfilter.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_globalnonhydro3d_rhot.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_modalfilter.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_none.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_spongelayer.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using data::MeshField2D;
using data::MeshField3D;

//! The element operation, chosen at run time (not owned; must outlive the driver).
using ElemOpRef = std::variant<const element::ElementOperationTensorProd3D*, const element::ElementOperationGeneral*>;

//! Parameters of the driver (the Fortran namelists PARAM_ATMOS_DYN,
//! PARAM_ATMOS_DYN_MODALFILTER, PARAM_ATMOS_DYN_SPONGELAYER, PARAM_ATMOS_DYN_BND and
//! PARAM_ATMOS_DYN_HEVI_VI_SOLVER).
struct DriverNonhydro3DParams {
    std::string eqs_type = "NONHYDRO3D_HEVE";  //< EQS_TYPE (the RHOT HEVE or HEVI scheme, or NONE)
    std::string tint_type = "ERK_SSP_4s3o";    //< TINTEG_TYPE (HEVE, NONE: explicit, HEVI: IMEX schemes)
    Real dt = 0.0;                             //< TIME_DT [s] (> 0)
    bool modal_filter_flag = false;            //< MODALFILTER_FLAG
    //! MF_ETAC_h, MF_ALPHA_h, MF_ORDER_h and the vertical ones (defaults as in Fortran).
    element::ModalFilterParams mf_h{2.0 / 3.0, 36.0, 16}, mf_v{2.0 / 3.0, 36.0, 16};
    bool sponge_layer_flag = false;  //< SPONGELAYER_FLAG
    SpongeLayerParams sponge;        //< used with sponge_layer_flag
    AtmDynBndParams bnd;      //< boundary conditions
    bool vi_reuse_lu = true;  //< VI_reuse_lu_flag (HEVI): see RhotHevi::RhotHevi
};

//! The prognostic variables (kNodesVal fields on the mesh of the driver).
struct PrgVars {
    MeshField3D& DDENS;
    MeshField3D& MOMX;
    MeshField3D& MOMY;
    MeshField3D& MOMZ;
    MeshField3D& THERM;  //< DRHOT
};

//! The auxiliary variables of the model (Fortran AUX_VARS) used by the dynamical core.
struct AuxVars {
    MeshField3D& PRES_hyd;
    MeshField3D& DENS_hyd;
    MeshField3D& THERM_hyd;
    MeshField3D& PRES_hyd_ref;  //< reference for DPhydDx/DPhydDy (continuous across the elements)
    MeshField3D& PRES;          //< output: the pressure
    MeshField3D& Rtot;
    MeshField3D& CVtot;
    MeshField3D& CPtot;
};

//! What the tracer advection needs from a step of the dynamical core (output of Update; Fortran
//! DENS_TRC, DENS0_TRC, MFLX_*_tavg and ALPH_DENS_*_tavg; see scale_atm_dyn_dgm_trcadvect3d_heve.hpp).
//! The driver of the tracer advection (AtmDynDGMDriverTrcAdv3D) owns the fields.
struct TracerMassFlux {
    MeshField3D& DDENS_TRC;         //< DDENS after the step, before the modal filter
    MeshField3D& DDENS0_TRC;        //< DDENS before the step
    MeshField3D& MFLX_x_tavg;       //< mass flux averaged over the RK stages
    MeshField3D& MFLX_y_tavg;
    MeshField3D& MFLX_z_tavg;
    MeshField3D& alph_dens_M_tavg;  //< coefficients of the stabilization term (kNodesFaceVal fields)
    MeshField3D& alph_dens_P_tavg;
};

//! The tendencies of physical processes (Fortran PHYTENDS).
struct PhyTends {
    const MeshField3D& DENS_tp;
    const MeshField3D& MOMX_tp;
    const MeshField3D& MOMY_tp;
    const MeshField3D& MOMZ_tp;
    const MeshField3D& RHOT_tp;
    const MeshField3D& RHOH_p;
};

class AtmDynDGMDriverNonhydro3D {
public:
    //! Fortran Init: the RK schemes of the local meshes, the auxiliary variables of
    //! the dynamical core, the halo exchange (collective over proc.comm), the
    //! boundary conditions and the modal filter.
    //! @param proc communicator of the processes of mesh (its size and rank must equal the mesh's).
    //! @param mesh mesh; must outlive the driver.
    //! @param op element operation for the element of mesh; must outlive the driver.
    //! @throws std::invalid_argument for an unsupported setting, a non-positive dt,
    //!         an op that does not match the element, or proc that does not match mesh.
    AtmDynDGMDriverNonhydro3D(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh, ElemOpRef op,
                              const DriverNonhydro3DParams& params);
    //! The same for the global domain. coriolis of Update is not used: see GlobalRhotTend.
    AtmDynDGMDriverNonhydro3D(const common::ProcContext& proc, const mesh::MeshCubedSphereDom3D& mesh, ElemOpRef op,
                              const DriverNonhydro3DParams& params);
    ~AtmDynDGMDriverNonhydro3D();

    AtmDynDGMDriverNonhydro3D(const AtmDynDGMDriverNonhydro3D&) = delete;
    AtmDynDGMDriverNonhydro3D& operator=(const AtmDynDGMDriverNonhydro3D&) = delete;

    //! Exchanges the halos of PRES_hyd, DENS_hyd, THERM_hyd and PRES_hyd_ref (read
    //! through VMapP) and computes DPhydDx and DPhydDy (Fortran update_phyd_hgrad).
    //! Call it after setting the hydrostatic state and whenever it changes, before Update.
    //! @throws std::invalid_argument if a field is not on the mesh of the driver.
    void SetHydrostaticState(AuxVars& aux);

    //! Advances prg by one time step dt (Fortran update); also sets aux.PRES and
    //! DPRES() of the new state. Rtot, CVtot and CPtot are read in the interior only.
    //! @param trc_mflx if not nullptr, the mass flux for the tracer advection is also computed; it
    //!        does not change the other results (Fortran: if QA > 0). With NONE, MFLX_*_tavg and alph_dens_*_tavg
    //!        are not changed: they stay 0, the initial values of the fields.
    //! @throws std::invalid_argument if a field is not on the mesh of the driver;
    //!         std::logic_error if SetHydrostaticState has not been called.
    void Update(PrgVars& prg, AuxVars& aux, const PhyTends& tp, const MeshField2D& coriolis,
                TracerMassFlux* trc_mflx = nullptr);

    Real Dt() const noexcept { return params_.dt; }
    int Nstage() const;
    const DriverNonhydro3DParams& Params() const noexcept { return params_; }
    const AtmDynBnd& BoundaryCond() const noexcept { return bnd_; }
    const MeshField3D& DPRES() const noexcept { return DPRES_; }
    const MeshField3D& DPhydDx() const noexcept { return DPhydDx_; }
    const MeshField3D& DPhydDy() const noexcept { return DPhydDy_; }

private:
    using Scheme = std::variant<nonhydro3d::RhotHeve, nonhydro3d::RhotHevi, nonhydro3d::GlobalRhotHeve,
                                nonhydro3d::GlobalRhotHevi, nonhydro3d::NoDynamics>;
    //! Makes a halo exchange of (sfield_num, hvfield_num) fields for the mesh.
    using CommFactory = std::function<std::unique_ptr<data::MeshFieldCommBase>(int, int)>;

    AtmDynDGMDriverNonhydro3D(const common::ProcContext& proc, const mesh::MeshBase3D& mesh, ElemOpRef op,
                              const DriverNonhydro3DParams& params, Scheme&& scheme, const CommFactory& make_comm);
    static Scheme MakeScheme(const DriverNonhydro3DParams& p, const mesh::MeshCubeDom3D& mesh);
    static Scheme MakeScheme(const DriverNonhydro3DParams& p, const mesh::MeshCubedSphereDom3D& mesh);
    //! The implicit part of the scheme; nullptr for HEVE and NONE.
    nonhydro3d::RhotHevi* ImplicitScheme() noexcept;

    template <typename ElemOp, typename Filter>
    void UpdateImpl(const ElemOp& op, const Filter* filter, PrgVars& prg, AuxVars& aux, const PhyTends& tp,
                    const MeshField2D& coriolis, TracerMassFlux* trc_mflx);
    void CheckOnMesh(const char* who, std::initializer_list<const data::MeshFieldBase*> fields) const;
    void CheckOnMesh2D(const char* who, const MeshField2D& f) const;

    common::ProcContext proc_;
    const mesh::MeshBase3D* mesh_ = nullptr;
    ElemOpRef op_;
    DriverNonhydro3DParams params_;

    MeshField3D DPRES_, DPhydDx_, DPhydDy_;
    std::optional<MeshField3D> alph_vi_;      //< work of trcadvect3d::SaveMassFlux with HEVI (kNodesFaceVal)
    std::vector<common::TimeIntRK<2>> tint_;  //< one per local mesh
    Scheme scheme_;                           //< EQS_TYPE
    AtmDynBnd bnd_;
    std::optional<AtmDynSpongeLayer> sponge_;  //< empty without sponge_layer_flag
    AtmDynModalFilter filter_apply_;
    //! The modal filter (matching the element operation), if enabled.
    std::variant<std::monostate, element::ModalFilter3DTensorProd, element::ModalFilter3DGeneral> filter_;

    std::unique_ptr<data::MeshFieldCommBase> comm_prg_;    //< DDENS, THERM, MOMZ (scalars), MOMX/MOMY (h-vector)
    std::unique_ptr<data::MeshFieldCommBase> comm_dpres_;  //< DPRES
    std::unique_ptr<data::MeshFieldCommBase> comm_hyd_;    //< PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd_ref
    bool hyd_set_ = false;
};

}  // namespace fluid_dyn_solver
}  // namespace FElib
