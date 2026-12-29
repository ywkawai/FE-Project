/*
 * @par Description
 * The sub-grid scale turbulence process of the atmosphere (mod_atmos_phy_tb and mod_atmos_phy_tb_vars of
 * model/atm_nonhydro3d): the settings of PARAM_ATMOS_PHY_TB and
 * PARAM_ATMOS_PHY_TB_DGM_{DNS,SMG,GLOBALSMG}, the driver of the schemes, and its variables with their history items
 * (TB_*_t, TB_T*, DIFF_FLX*, TKE, NU, KH). See atmos_dyn.hpp for the conventions of the processes.
 *
 * TB_TYPE must be SMAGORINSKY_GLOBAL in the global mode, and DNS or SMAGORINSKY in the regional mode.
 * Not supported (std::invalid_argument): the quasi-global filter of the eddy viscosity (PostGLFilter_Type other than
 * None and ModalFilter).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_bnd.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_driver.hpp"

namespace ScaleDG {

class AtmosPhyTb {
public:
    //! Registers the process ATMOS_PHY_TB and the history items. The tracers are those of AtmosVars.
    //! @param mesh mesh; must outlive the object.
    //! @param bnd boundary conditions of the dynamical core; must outlive the object.
    //! @param tm the time manager of the atmosphere.
    AtmosPhyTb(const FElib::common::ProcContext& proc, const AtmosMesh& mesh, const std::string& conf,
               const FElib::fluid_dyn_solver::AtmDynBnd& bnd, FElib::common::TimeManagerComponent& tm);
    AtmosPhyTb(const AtmosPhyTb&) = delete;
    AtmosPhyTb& operator=(const AtmosPhyTb&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Calculates the tendencies if is_update, and adds them to those of vars.
    void CalcTendency(AtmosVars& vars, bool is_update);
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    int tm_process_id_;
    std::vector<FElib::fluid_dyn_solver::TracerSpec> tracers_;
    FElib::turbulence::AtmPhyTbDGMDriver driver_;
    FElib::model_framework::VarSet3D tends_, aux_, diag_;
};

}  // namespace ScaleDG
