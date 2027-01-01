/*
 * @par Description
 * Driver of the cloud macrophysics (DGM): the tendencies due to the large-scale condensation
 * (scale_atm_phy_mac_lscond.hpp), on the regional and global meshes. Ported from AtmosPhyMac_calc_tendency_core
 * and calc_tendency_lscond of model/atm_nonhydro3d/src/atmos/mod_atmos_phy_mac.F90.
 *
 * The tendencies due to the condensation are the changes of the state at a constant density divided by dt. The heating
 * of the dynamical core RHOH is that of the tendencies of the internal energy and the specific heats, with the
 * formula in scale_atm_phy_mp_dgm_driver.hpp.
 * The precipitation: all the cloud water after the condensation is removed at once (CondensateRemoval). The
 * tendencies of the density, rho q and the momentum, and RHOH, from the changes of the internal energy and the
 * specific heats with the same formula, are added. EVAPORATE is zero.
 *
 * Differences from the Fortran version:
 *  - Only LSCOND is supported. The evaporation of the precipitation (evap_precip) is not supported.
 *  - Without the precipitation, the fluxes at the surface are set to zero (Fortran: not changed).
 *  - The mask of the cumulus parameterization is not supported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_condensate_removal.hpp"
#include "cloud/scale_cbind_atm_phy_mac.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace cloud {

//! Parameters of the driver.
struct DriverMacParams {
    MacType type = MacType::kLscond;       //!< MAC_TYPE
    CloudTracers tracers{};                //!< the result of RegistMacTracers
    Real dtsec = 0.0;                      //!< interval of the updates of the tendencies [s]
    atmosphere::HydrometeorTable hydro{};  //!< the result of common::AtmosMoistSetup
    bool do_precipitation = true;
};

class AtmPhyMacDGMDriver {
public:
    //! Sets up the scheme (MacSetup).
    //! @param mesh mesh; must outlive this object.
    //! @throws std::invalid_argument for a wrong parameter.
    AtmPhyMacDGMDriver(const mesh::MeshBase3D& mesh, const DriverMacParams& params);
    AtmPhyMacDGMDriver(const AtmPhyMacDGMDriver&) = delete;
    AtmPhyMacDGMDriver& operator=(const AtmPhyMacDGMDriver&) = delete;

    //! Calculates the tendencies and the fluxes.
    //! @throws std::invalid_argument if a field is not on the mesh, or the number of the tracers is wrong.
    void CalcTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in);

private:
    //! Sets the tendencies due to the condensation: those of rho q and RHOH; the others are zero.
    void CalcCondensationTendency(const CloudTends& tend, const CloudInput& in) const;
    //! Adds the tendencies due to the precipitation.
    void AddPrecipitationTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in);

    const mesh::MeshBase3D* mesh_;
    DriverMacParams params_;
    CondensateRemoval removal_;
    PrecipState state_;  //!< the state from which the cloud water is removed
    MeshField3D RHOQC_;  //!< and its cloud water
};

}  // namespace cloud
}  // namespace FElib
