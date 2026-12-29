/*
 * @par Description
 * The turbulence of the planetary boundary layer of the atmosphere (mod_atmos_phy_bl and mod_atmos_phy_bl_vars of
 * model/atm_nonhydro3d): the settings of PARAM_ATMOS_PHY_BL and PARAM_ATMOS_PHY_BL_DGM_MYNN_LV2, the eddy viscosity and
 * diffusivity of the scheme and the implicit vertical diffusion, and its variables with their history items
 * (BL_*_t, TKE, NU, KH). See atmos_dyn.hpp for the conventions of the processes.
 *
 * As in Fortran, the surface fluxes are not given to the diffusion: the surface process adds them to the lowest
 * element, and the history items TKE, NU and KH have the same names as those of AtmosPhyTb.
 *
 * In the global mode, the closure practically neglects the shear, because the momentum has the components in the
 * coordinates of the mesh (the angular velocities), also in Fortran.
 *
 * Not supported (std::invalid_argument): BL_TYPE other than MYNN_LEVEL2, use_delta_form = .true.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "atmos/atmos_mesh.hpp"
#include "atmos/atmos_vars.hpp"
#include "bl_turbulence/scale_atm_phy_bl_dgm_common.hpp"
#include "bl_turbulence/scale_atm_phy_bl_dgm_mynn_lv2.hpp"
#include "felib/common.hpp"
#include "felib/file.hpp"
#include "felib/model_framework.hpp"

namespace ScaleDG {

class AtmosPhyBl {
public:
    //! Registers the process ATMOS_PHY_BL and the history items. The tracers are those of AtmosVars, which must
    //! exchange the halos (AtmosVars::SetupPhysics).
    //! @param mesh mesh; must outlive the object.
    //! @param tm the time manager of the atmosphere.
    AtmosPhyBl(const AtmosMesh& mesh, const std::string& conf, FElib::common::TimeManagerComponent& tm);
    AtmosPhyBl(const AtmosPhyBl&) = delete;
    AtmosPhyBl& operator=(const AtmosPhyBl&) = delete;

    //! The ID of the process in the time manager of the atmosphere.
    int TmProcessId() const noexcept { return tm_process_id_; }

    //! Calculates the tendencies if is_update, and adds them to those of vars.
    void CalcTendency(AtmosVars& vars, bool is_update);
    //! Puts the history items.
    void History(const FElib::file::FileHistoryMeshField& hist) const;

private:
    //! ATMOS_PHY_BL_*_t_ID, followed by the tracers.
    enum Tend { kRHOU_t, kRHOV_t, kRHOT_t, kTendNum1 };
    //! ATMOS_PHY_BL_DIAG_*_ID.
    enum Diag { kTKE, kNU, kKH };

    static std::vector<FElib::data::VariableInfo> TendInfo();

    int tm_process_id_;
    double dtsec_;  // the time step of the process; set, as tm_process_id_, when the parameters of vdiff_ are read
    std::vector<FElib::fluid_dyn_solver::TracerSpec> tracers_;
    FElib::fluid_dyn_solver::ElemOpRef op_;
    FElib::bl_turbulence::AtmPhyBlDgmVDiff vdiff_;
    FElib::bl_turbulence::AtmPhyBlDgmMynnLv2 scheme_;
    FElib::model_framework::VarSet3D tends_, diag_;
};

}  // namespace ScaleDG
