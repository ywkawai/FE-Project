/*
 * @par Description
 * The radiation of the atmosphere (mod_atmos_phy_rd and mod_atmos_phy_rd_vars of model/atm_nonhydro3d): the
 * settings of PARAM_ATMOS_PHY_RD, PARAM_ATMOS_PHY_RD_DGM_SIMPLE and PARAM_ATMOS_SOLARINS_SIMPLE, the simplified scheme,
 * and its variables with their history items (RD_RHOH, RD_SFLX_*, RD_TOMFLX_*, RD_SolINS, RD_cosSZA). See
 * atmos_dyn.hpp for the conventions of the processes.
 *
 * Differences from the Fortran version:
 *  - The insolation, which does not depend on the time, is calculated once in the constructor.
 *  - The restart data (RD_SFLX_*) are written, for the Fortran model, but not read: the first step always calculates
 *    them again.
 *  - RD_TOMFLX_LW_dn, RD_TOMFLX_SW_up and RD_TOMFLX_SW_dn are set (they are always 0 in Fortran).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"
#include "radiation/scale_atm_phy_rd_dgm_simple.hpp"

namespace ScaleDG {

//! The variables of the radiation (mod_atmos_phy_rd_vars), and their restart data. They are also needed in the
//! preprocess, where AtmosPhyRd is not made: the initial data have the restart data, which are zero.
class AtmosPhyRdVars {
public:
    //! ATMOS_PHY_RD_AUX2D_*_ID.
    enum Aux2D {
        SFLX_LW_up,
        SFLX_LW_dn,
        SFLX_SW_up,
        SFLX_SW_dn,
        kRestartNum,  //!< the number of the restart data, those above
        TOMFLX_LW_up = kRestartNum,
        TOMFLX_LW_dn,
        TOMFLX_SW_up,
        TOMFLX_SW_dn,
        SOLINS,
        COSSZA
    };

    //! @param restart the main restart file; must outlive the object.
    AtmosPhyRdVars(const AtmosMesh& mesh, FElib::file::FileRestartMeshField& restart);

    FElib::model_framework::VarSet3D& Tends() { return tends_; }  //!< 0: the heating RD_RHOH [J/m3/s]
    FElib::model_framework::VarSet2D& Aux2DVars() { return aux2d_; }

    //! Writes the restart data, see AtmosVars.
    void WriteRestartPrep();
    void WriteRestart();
    void WriteRestartPost() { restart_.Close(); }

private:
    FElib::model_framework::VarSet3D tends_;
    FElib::model_framework::VarSet2D aux2d_;
    FElib::file::FileRestartMeshFieldComponent restart_;
};

class AtmosPhyRd {
public:
    //! Registers the process ATMOS_PHY_RD and the history items.
    //! @param mesh mesh; must outlive the object.
    //! @param vars the variables of the radiation; must outlive the object.
    //! @param tm the time manager of the atmosphere.
    AtmosPhyRd(const AtmosMesh& mesh, const std::string& conf, AtmosPhyRdVars& vars,
               FElib::common::TimeManagerComponent& tm);
    AtmosPhyRd(const AtmosPhyRd&) = delete;
    AtmosPhyRd& operator=(const AtmosPhyRd&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Calculates the fluxes and the heating if is_update, and adds the heating to that of vars.
    //! @param sfc_temp the surface temperature [K], @param sfc_alb the albedo for the shortwave radiation.
    void CalcTendency(AtmosVars& vars, const FElib::data::MeshField2D& sfc_temp,
                      const FElib::data::MeshField2D& sfc_alb, bool is_update);
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    int tm_process_id_;
    bool solarins_;  // RD_SOLARINS_TYPE is not NONE; set, as tm_process_id_, when the parameters of scheme_ are read
    FElib::radiation::RdSimple scheme_;
    FElib::fluid_dyn_solver::ElemOpRef op_;
    AtmosPhyRdVars* vars_;
    FElib::data::MeshField3D flx_net_;
};

}  // namespace ScaleDG
