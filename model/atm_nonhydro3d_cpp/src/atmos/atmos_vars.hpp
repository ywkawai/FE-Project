/*
 * @par Description
 * The variables of the atmosphere (mod_atmos_vars and mod_atmos_vars_container of
 * model/atm_nonhydro3d, for the RHOT dynamical core):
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
 *  - The halos and PT are updated only if a process of the physics uses them (SetupPhysics;
 *    Fortran: always). If all the tracers are passive, the specific heats are calculated, and their halos
 *    exchanged, only after the restart data are read, because they do not change.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "atmos/atmos_mesh.hpp"
#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "felib/file.hpp"
#include "felib/meshfield.hpp"
#include "felib/model_framework.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_trcadv3d.hpp"

namespace ScaleDG {

//! The tracers registered to the SCALE library, as the arguments of the dynamical core and the turbulence.
std::vector<FElib::fluid_dyn_solver::TracerSpec> RegisteredTracers();

//! PARAM_ATMOS_SATURATION. The SCALE library checks the group and writes it to the log (common::AtmosMoistSetup).
FElib::atmosphere::SaturationParams ReadSaturationParams(const std::string& conf);

//! to += t over the interior, without a fence.
void AddTendency(FElib::data::MeshField3D& to, const FElib::data::MeshField3D& t);

class AtmosVars {
public:
    //! Prognostic variables, in the order of the Fortran IDs (PRGVAR_*_ID).
    enum Prg { DDENS, THERM, MOMZ, MOMX, MOMY, kPrgNum };
    //! Auxiliary variables (AUXVAR_*_ID).
    enum Aux { PRES_hyd, DENS_hyd, THERM_hyd, PRES, PT, Rtot, CVtot, CPtot, Qdry, PRES_hyd_REF, kAuxNum };
    //! Tendencies of the physics (PHYTEND_*_ID).
    enum PhyTend { DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, kPhyTendNum };
    //! The precipitation at the surface, positive upward (ATMOS_AUXVARS2D_*_ID; RAIN and SNOW: ATMOS_DIAGVARS_*_ID).
    enum Aux2D { PREC, PREC_ENGI, RAIN, SNOW, kAux2DNum };

    //! Reads PARAM_ATMOS_VARS and makes the variables (zero). The tracers are those
    //! registered to the SCALE library (common::TracerRegist) before.
    //! @param mesh mesh; must outlive the variables.
    //! @param hydro the table of the water substances (common::AtmosMoistSetup).
    //! @param restart the main restart file, to which the component ATMOS is added; must outlive the variables.
    AtmosVars(const AtmosMesh& mesh, const std::string& conf, const FElib::atmosphere::HydrometeorTable& hydro,
              FElib::file::FileRestartMeshField& restart);
    AtmosVars(const AtmosVars&) = delete;
    AtmosVars& operator=(const AtmosVars&) = delete;

    FElib::model_framework::VarSet3D& PrgVars() noexcept { return prg_; }
    FElib::model_framework::VarSet3D& AuxVars() noexcept { return aux_; }
    FElib::model_framework::VarSet3D& PhyTends() noexcept { return tp_; }
    //! The mixing ratios of the tracers; the index is that of common::TracerInqId.
    FElib::model_framework::VarSet3D& Tracers() noexcept { return trc_; }
    //! The index of QV in the tracers; -1 without it.
    int IndexQV() const noexcept { return iq_qv_; }
    //! The saturation vapor pressure with PARAM_ATMOS_SATURATION.
    const FElib::atmosphere::Saturation& Saturation() const noexcept { return saturation_; }
    //! The tendencies of rho q by the physics, one for each tracer.
    FElib::model_framework::VarSet3D& TracerTends() noexcept { return trc_tp_; }

    //! The variables as the arguments of the dynamical core.
    FElib::fluid_dyn_solver::PrgVars DynPrg();
    FElib::fluid_dyn_solver::AuxVars DynAux();
    FElib::fluid_dyn_solver::PhyTends DynTends() const;

    //! Rtot, CVtot, CPtot and Qdry from the tracers (Fortran Calc_SpecificHeat; interior). They are exactly
    //! those of the dry air if all the tracers are passive or zero.
    void CalcSpecificHeat();
    //! THERM_hyd from PRES_hyd and DENS_hyd (Fortran update_therm_hyd; interior).
    void CalcThermHyd();
    //! PRES from the prognostic variables, the specific heats and the hydrostatic state with THERM_hyd
    //! (Fortran calc_pressure; interior).
    void CalcPressure();

    //! Sets the tendencies of the physics, with those of the tracers, to zero (interior).
    void ClearTendencies();

    //! Sets the variables of the precipitation (Fortran Atmos_set_surface); they are zero until it is called.
    //! @param rain, snow, engi the fluxes at the surface of the liquid water, the ice and the energy.
    void SetPrecipitation(const FElib::data::MeshField2D& rain, const FElib::data::MeshField2D& snow,
                          const FElib::data::MeshField2D& engi);

    //! Makes the halo exchange for the physics. Without it, no halo is exchanged here and
    //! PT is not calculated. Collective; call it before ReadRestart.
    void SetupPhysics();
    //! Calculates the specific heats (if they depend on the tracers) and PT, and exchanges the halos of
    //! them and PRES (Fortran Calc_diagnostics and the exchange of the auxiliary variables). ReadRestart
    //! does it, too.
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

    //! Writes the restart data (Fortran Write_restart_file_prep, _file, _post) at the current time:
    //! the prognostic variables, PRES_hyd, DENS_hyd and the tracers. The processes with restart data (AtmosPhyRdVars)
    //! have the same three functions; each of them is called for all before the next one.
    void WriteRestartPrep(MPI_Comm comm);
    void WriteRestart();
    void WriteRestartPost() { restart_.Close(); }
    //! Reads the restart data and sets the auxiliary variables (Fortran
    //! Read_restart_file: the specific heats, THERM_hyd, PRES, PRES_hyd_REF = 0). With
    //! SetupPhysics, also PT and the halos of the variables that are not hydrostatic (those of the
    //! hydrostatic ones: AtmosDyn::SetHydrostaticState).
    void ReadRestart();

    //! A diagnostic variable (Fortran vars_calc_diagnoseVar_lc) into out, over
    //! the interior: DENS, U, V, W, Umet, Vmet, T, PT, PT_diff (from the hydrostatic
    //! state), PRES_diff, RH, ENGK, ENGP, ENGI, ENGT.
    //! @throws std::invalid_argument for another name.
    void CalcDiagVar(const std::string& name, FElib::data::MeshField3D& out) const;

    //! The range check (Fortran Check; the tracers are not checked) if CHECK_RANGE is set.
    void Check() const
    {
        if (check_range_) CheckRange();
    }

private:
    //! VALCHECK of DDENS, MOMZ, MOMX, MOMY, PRES and the temperature on the interior. PRES must be up to date.
    //! @throws std::runtime_error with a value out of range or NaN.
    void CheckRange() const;

    //! Adds the internal energy of the tracers to out, over the interior.
    void AddTracerEnergy(FElib::data::MeshField3D& out) const;
    //! The relative humidity to the liquid water [%]; 0 without QV (interior).
    void CalcRH(FElib::data::MeshField3D& out) const;
    //! The mass of the tracers with mass, rho (1 - Qdry), over the interior.
    void CalcTotalWater(FElib::data::MeshField3D& out) const;
    //! rho q, over the interior.
    void CalcTracerDens(const FElib::data::MeshField3D& q, FElib::data::MeshField3D& out) const;

    //! An item computed when it is put (a diagnostic variable), and its ID.
    struct DiagItem {
        std::string name;
        int id;
    };

    //! The halo exchange for the physics.
    struct PhysicsComm {
        //! trc: null without tracers; aux: PRES and PT; heat: the specific heats and Qdry
        std::unique_ptr<FElib::data::MeshFieldCommBase> prg, trc, aux, heat;
    };

    const AtmosMesh* mesh_;
    std::optional<PhysicsComm> phy_comm_;  //!< empty without the physics
    FElib::model_framework::VarSet3D prg_, aux_, tp_, trc_, trc_tp_;
    FElib::model_framework::VarSet2D aux2d_;
    std::vector<FElib::common::TracerAttr> trc_attr_;        //!< one for each tracer
    std::vector<FElib::atmosphere::TracerThermo> trc_thermo_;
    bool moist_ = false;  //!< whether the specific heats depend on the tracers
    int iq_qv_ = -1;      //!< the index of QV; -1 without it
    FElib::atmosphere::Saturation saturation_;
    FElib::data::MeshField3D work_;
    FElib::file::FileRestartMeshFieldComponent restart_;
    std::vector<DiagItem> hist_diag_, monit_diag_;
    int monit_qtot_ = 0;  //!< the ID of the monitor item QTOT; > 0 if it is requested
    bool check_range_ = false;
    //! The ranges of PRES [Pa] and the temperature [K] in CheckRange
    Real pres_check_min_ = 0.0, pres_check_max_ = 1.0e8, temp_check_min_ = 0.0, temp_check_max_ = 1.0e4;
};

}  // namespace ScaleDG
