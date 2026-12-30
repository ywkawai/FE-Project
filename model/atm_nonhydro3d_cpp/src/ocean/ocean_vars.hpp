/*
 * @par Description
 * The variables of the ocean (mod_ocean_vars of model/atm_nonhydro3d): the prognostic variables, the variables
 * at the surface, the state of the air above it, the surface fluxes, the heating, the restart data, the history
 * and the monitor.
 *
 * The names, descriptions and units of the variables and the order of the restart variables are those of the
 * Fortran model, so that the files can be compared. The dimensions in the files have the postfix _O.
 *
 * Differences from the Fortran version:
 *  - The variables that are not used are omitted: the density and the pressure of the air at the lowest node, and
 *    the tendencies other than the heating. The latter are not output by Fortran, either.
 *  - The monitor items are supported, with the volume of the ocean. Fortran registers them, but does not put them.
 *  - PARAM_OCEAN_VARS_RESTART (a restart file of the ocean of its own) is not supported (std::invalid_argument).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <string>

#include "felib/file.hpp"
#include "felib/meshfield.hpp"
#include "felib/model_framework.hpp"
#include "ocean/ocean_mesh.hpp"

namespace ScaleDG {

class OceanVars {
public:
    //! Prognostic variables, in the order of the Fortran IDs (PRGVAR_*_ID). Only THERM, the temperature, changes.
    enum Prg { THERM, SALT, WVEL, UVEL, VVEL, kPrgNum };
    //! Variables at the surface (AUXVAR2D_*_ID): the temperature and the albedos.
    enum Aux2D {
        SFC_TEMP,
        SFC_ALB_IR_dir,
        SFC_ALB_IR_dif,
        SFC_ALB_NIR_dir,
        SFC_ALB_NIR_dif,
        SFC_ALB_VIS_dir,
        SFC_ALB_VIS_dif,
        kAux2DNum
    };
    //! The state of the air above the surface, given from outside (ATMVAR2D_*_ID): the density and the pressure at
    //! the surface, the temperature, the wind and the specific humidity near it, the downward shortwave and
    //! longwave radiation [W/m2], and the height of the wind [m] (LOWEST_LAYER_DZ).
    enum Atm { ATM_SFC_DENS, ATM_SFC_PRES, ATM_TEMP, ATM_W, ATM_U, ATM_V, ATM_QV, ATM_SW_dn, ATM_LW_dn, ATM_ZLEV,
               kAtmNum };
    //! The surface fluxes, positive upward (OCN_SFLX_*_ID).
    enum Sflx { SFLX_MW, SFLX_MU, SFLX_MV, SFLX_SH, SFLX_LH, SFLX_QV, kSflxNum };

    //! Makes the variables (zero).
    //! @param mesh mesh; must outlive the variables.
    //! @param restart the main restart file, to which the component OCEAN is added; must outlive the variables.
    OceanVars(const OceanMesh& mesh, const std::string& conf, FElib::file::FileRestartMeshField& restart);
    OceanVars(const OceanVars&) = delete;
    OceanVars& operator=(const OceanVars&) = delete;

    FElib::model_framework::VarSet3D& PrgVars() noexcept { return prg_; }
    FElib::model_framework::VarSet2D& Aux2DVars() noexcept { return aux2d_; }
    FElib::model_framework::VarSet2D& AtmVars() noexcept { return atm_; }
    FElib::model_framework::VarSet2D& SfcFluxes() noexcept { return sflx_; }
    //! The heating by the surface heat flux [J/m3/s] (PHYTEND_RHOH_ID).
    FElib::data::MeshField3D& RHOH() noexcept { return rhoh_; }
    const FElib::data::MeshField3D& RHOH() const noexcept { return rhoh_; }

    //! Sets SFC_TEMP to the temperature at the top nodes.
    void SetSfcTemp();

    //! Registers the items of the history and the monitor. Call it once, after FileHistoryMeshField of the
    //! mesh is made with the postfix _O and the dimension type OCN3D of the monitor is set.
    void RegisterOutput();
    void History(const FElib::file::FileHistoryMeshField& hist) const;
    //! All the processes must call it.
    void Monitor() const { prg_.PutMonitor(); }

    //! Writes the restart data, see AtmosVars.
    void WriteRestartPrep(MPI_Comm comm);
    void WriteRestart();
    void WriteRestartPost() { restart_.Close(); }
    void ReadRestart();

private:
    const OceanMesh* mesh_;
    FElib::model_framework::VarSet3D prg_;
    FElib::model_framework::VarSet2D aux2d_, atm_, sflx_;
    FElib::data::MeshField3D rhoh_;
    FElib::file::FileRestartMeshFieldComponent restart_;
};

}  // namespace ScaleDG
