/*
 * @par Description
 * The variables of the atmosphere (mod_atmos_vars and mod_atmos_vars_container of
 * model/atm_nonhydro3d, for a dry atmosphere and the RHOT dynamical core):
 * the prognostic and auxiliary variables, the tracers, the tendencies of the
 * physics, the restart data, the diagnostic variables, the history, the monitor and the range
 * check.
 *
 * The names, descriptions and units of the variables, the order of their
 * registration and that of the restart variables are those of the Fortran model,
 * so that the files can be compared.
 *
 * Differences from the Fortran version:
 *  - The range check (CHECK_RANGE) does not write the statistics of U, V, W to
 *    the log. CHECK_TOTAL and PARAM_ATMOS_VARS_RESTART (a restart file of the
 *    atmosphere of its own) are not supported (std::invalid_argument).
 *  - Only passive tracers are supported: a tracer with mass, specific heats, a gas
 *    constant or an internal energy offset throws std::invalid_argument.
 *  - The halos and PT are updated only if a process of the physics uses them (SetupPhysics;
 *    Fortran: always). The halos of the specific heats, which do not change in the dry
 *    atmosphere, are exchanged only after the restart data are read.
 *  - The history items RH, RAIN, SNOW, PREC and PREC_ENGI and the
 *    monitor item QTOT are not supported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "atmos/atmos_mesh.hpp"
#include "felib/file.hpp"
#include "felib/meshfield.hpp"
#include "felib/model_framework.hpp"

namespace ScaleDG {

class AtmosVars {
public:
    //! Prognostic variables, in the order of the Fortran IDs (PRGVAR_*_ID).
    enum Prg { DDENS, THERM, MOMZ, MOMX, MOMY, kPrgNum };
    //! Auxiliary variables (AUXVAR_*_ID).
    enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES, PT, Rtot, CVtot, CPtot, Qdry, PRES_hyd_REF, kAuxNum };
    //! Tendencies of the physics (PHYTEND_*_ID).
    enum PhyTend { DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, kPhyTendNum };

    //! Reads PARAM_ATMOS_VARS and makes the variables (zero). The tracers are those
    //! registered to the SCALE library (common::TracerRegist) before.
    //! @param mesh mesh; must outlive the variables.
    //! @param restart the main restart file, to which the component ATMOS is added; must outlive the variables.
    AtmosVars(const AtmosMesh& mesh, const std::string& conf, FElib::file::FileRestartMeshField& restart);
    AtmosVars(const AtmosVars&) = delete;
    AtmosVars& operator=(const AtmosVars&) = delete;

    FElib::model_framework::VarSet3D& PrgVars() noexcept { return prg_; }
    FElib::model_framework::VarSet3D& AuxVars() noexcept { return aux_; }
    FElib::model_framework::VarSet3D& PhyTends() noexcept { return tp_; }
    //! The mixing ratios of the tracers; the index is that of common::TracerInqId.
    FElib::model_framework::VarSet3D& Tracers() noexcept { return trc_; }
    //! The tendencies of rho q by the physics, one for each tracer.
    FElib::model_framework::VarSet3D& TracerTends() noexcept { return trc_tp_; }

    //! The variables as the arguments of the dynamical core.
    FElib::fluid_dyn_solver::PrgVars DynPrg();
    FElib::fluid_dyn_solver::AuxVars DynAux();
    FElib::fluid_dyn_solver::PhyTends DynTends() const;

    //! The specific heats of the dry air (Fortran Calc_SpecificHeat without
    //! tracers that have mass; MKINIT): Rtot = Rdry, CVtot = CVdry, CPtot = CPdry, Qdry = 1 (interior).
    void SetDryAir();

    //! Sets the tendencies of the physics, with those of the tracers, to zero (interior).
    void ClearTendencies();

    //! Makes the halo exchange for the physics. Without it, UpdateDiagnostics and
    //! ExchangeForPhysics do nothing. Collective; call it before ReadRestart.
    void SetupPhysics();
    //! Calculates PT and exchanges the halos of PRES and PT (Fortran Calc_diagnostics and the
    //! exchange of the auxiliary variables). ReadRestart does it, too.
    void UpdateDiagnostics();
    //! Exchanges the halos of the prognostic variables and the tracers.
    void ExchangeForPhysics();

    //! Registers the items of the history and the monitor. Call it once, after
    //! FileHistoryMeshField of the mesh is made and the dimension type ATM3D of
    //! the monitor is set.
    void RegisterOutput();
    //! Puts the history items to be output at this step (Fortran History).
    void History(const FElib::file::FileHistoryMeshField& hist);
    //! Puts the monitor items (Fortran Monitor). All the processes must call it.
    void Monitor();

    //! Writes the restart data (Fortran Write_restart_file_prep, _file, _post):
    //! the prognostic variables, PRES_hyd, DENS_hyd and the tracers, at the current time.
    void WriteRestart(MPI_Comm comm);
    //! Reads the restart data and sets the auxiliary variables (Fortran
    //! Read_restart_file: the specific heats, THERM_hyd, PRES, PRES_hyd_REF = 0). With
    //! SetupPhysics, also PT and the halos of the variables that are not hydrostatic (those of the
    //! hydrostatic ones: AtmosDyn::SetHydrostaticState).
    void ReadRestart();

    //! A diagnostic variable (Fortran vars_calc_diagnoseVar_lc) into out, over
    //! the interior: DENS, U, V, W, Umet, Vmet, T, PT, PT_diff (from the hydrostatic
    //! state), PRES_diff, ENGK, ENGP, ENGI, ENGT.
    //! @throws std::invalid_argument for another name.
    void CalcDiagVar(const std::string& name, FElib::data::MeshField3D& out) const;

    //! The range check (Fortran Check; the tracers are not checked) if CHECK_RANGE is set.
    void Check() const
    {
        if (check_range_) CheckRange();
    }

private:
    //! VALCHECK of DDENS, MOMZ, MOMX, MOMY on the interior.
    //! @throws std::runtime_error with a value out of range or NaN.
    void CheckRange() const;

    //! rho q, over the interior.
    void CalcTracerDens(const FElib::data::MeshField3D& q, FElib::data::MeshField3D& out) const;

    //! An item computed when it is put (a diagnostic variable), and its ID.
    struct DiagItem {
        std::string name;
        int id;
    };

    //! The halo exchange for the physics.
    struct PhysicsComm {
        std::unique_ptr<FElib::data::MeshFieldCommBase> prg, trc, aux;  //!< trc: null without tracers; aux: 2 scalars
    };

    const AtmosMesh* mesh_;
    std::optional<PhysicsComm> phy_comm_;  //!< empty without the physics
    FElib::model_framework::VarSet3D prg_, aux_, tp_, trc_, trc_tp_;
    FElib::data::MeshField3D work_;
    FElib::file::FileRestartMeshFieldComponent restart_;
    std::vector<DiagItem> hist_diag_, monit_diag_;
    bool check_range_ = false;
};

}  // namespace ScaleDG
