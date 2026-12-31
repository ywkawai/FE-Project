/*
 * @par Description
 * The coupler of the atmosphere and the ocean (mod_cpl_component and mod_cpl_vars of model/atm_nonhydro3d): the
 * buffers through which the components give the state near the surface to each other.
 *
 * A component puts its state each time it calculates its tendencies, and the other gets the mean of the states
 * put since it got them the last time, so that the two can have different time steps. If there is no new state, it
 * gets the last one again.
 *
 * Differences from the Fortran version:
 *  - The two horizontal meshes must be the same, which is checked. Fortran assumes it.
 *  - The energy of the precipitation and the pressure of the air near the surface, which the ocean does not use,
 *    are omitted.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "felib/mesh_3d.hpp"
#include "felib/meshfield.hpp"
#include "felib/model_framework.hpp"
#include "ocean/ocean_vars.hpp"

namespace ScaleDG {

class Coupler {
public:
    //! The variables of the atmosphere given to the ocean (the interior is read).
    struct AtmState {
        const FElib::data::MeshField3D &DDENS, &MOMX, &MOMY, &MOMZ, &DENS_hyd, &PRES, &Rtot, &QV;
        const FElib::data::MeshField2D &SW_dn, &LW_dn;  //!< downward radiation at the surface [W/m2]
    };
    //! The variables of the surface given to the atmosphere. The fluxes are positive upward.
    struct SfcState {
        FElib::data::MeshField2D &SFC_TEMP, &SFC_ALB;
        FElib::data::MeshField2D &MW, &MU, &MV, &SH, &LH, &QV;
    };

    //! @param atm_mesh, ocn_mesh the meshes of the components; must outlive the coupler.
    //! @throws std::invalid_argument if their horizontal meshes are not the same.
    Coupler(const FElib::mesh::MeshBase3D& atm_mesh, const FElib::mesh::MeshBase3D& ocn_mesh);
    Coupler(const Coupler&) = delete;
    Coupler& operator=(const Coupler&) = delete;

    //! Puts the state of the atmosphere: U and V are those at the lowest nodes, and W is the momentum at the second
    //! nodes divided by the density at the lowest ones.
    //! @param countup false for the state after the restart data are read: the next one replaces it.
    void PutAtm(const AtmState& atm, bool countup);
    //! Gets the state of the atmosphere: overwrites AtmVars of the ocean.
    void GetAtm(OceanVars& ocn);

    //! Puts the temperature, the albedo (VIS, direct) and the fluxes at the surface of the ocean.
    //! @param countup see PutAtm.
    void PutOcean(OceanVars& ocn, bool countup);
    //! Gets the state of the surface: overwrites the fields of sfc.
    void GetSfc(const SfcState& sfc);

private:
    //! The variables of the ocean in the buffer.
    enum Ocn { SFC_TEMP, SFC_ALB, SFLX_MW, SFLX_MU, SFLX_MV, SFLX_SH, SFLX_LH, SFLX_QV, kOcnNum };

    const FElib::mesh::MeshBase3D* atm_mesh_;
    FElib::model_framework::VarSet2D atm_;  // the variables of OceanVars::Atm, on the mesh of the atmosphere
    FElib::model_framework::VarSet2D ocn_;  // the variables of Ocn, on the mesh of the ocean
    int atm_count_ = 0, ocn_count_ = 0;     // the number of the states in the means
};

}  // namespace ScaleDG
