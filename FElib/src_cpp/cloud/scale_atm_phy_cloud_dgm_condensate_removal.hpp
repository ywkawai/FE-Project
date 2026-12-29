/*
 * @par Description
 * Removal of the condensate in the columns: all the hydrometeors reach the surface at once. Ported from
 * atm_phy_cloud_dgm_common_condensate_removal and _condensate_removal_momentum of
 * FElib/src/cloud/common/scale_atm_phy_cloud_dgm_common.F90.
 *
 * The density, the specific heats and the internal energy change by those of the removed water, which has the
 * temperature of the air. The fluxes at the surface are the vertical integrals of the removed mass and internal
 * energy divided by the time step. The water carries the momentum of the air away: the velocity does not change.
 *
 * Differences from the Fortran version:
 *  - The evaporation of the precipitation (do_evap_precip), which the model does not use, is not ported.
 *  - It is to be called once in the time step of the microphysics. Fortran calls it in each step of the
 *    sedimentation with the fluxes for the time of the step: they are too large by the number of the steps, as
 *    the first step removes all the water. For one step, the results are the same.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_sedimentation.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace cloud {

class CondensateRemoval {
public:
    //! @param mesh mesh, whose metrics have been set; must outlive this object.
    //! @param nwaters, nices numbers of the hydrometeors of the liquid water and the ice.
    CondensateRemoval(const mesh::MeshBase3D& mesh, const atmosphere::HydrometeorTable& hydro, int nwaters, int nices);

    //! Removes the water, and adds the fluxes at the surface during dt [s], positive upward, to SFLX_*.
    //! @param TEMP temperature [K]
    //! @throws std::invalid_argument if a field is not on the mesh, or the number of the hydrometeors is wrong.
    void Apply(const SedimentationState& s, MeshField2D& SFLX_rain, MeshField2D& SFLX_snow, MeshField2D& SFLX_ENGI,
               const MeshField3D& TEMP, Real dt) const;

    //! Overwrites the tendencies of the momentum (interior).
    //! @param DENS_t the tendency of the density due to the removal. @param DENS the density before it.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcMomentumTendency(MeshField3D& MOMX_t, MeshField3D& MOMY_t, MeshField3D& MOMZ_t, const MeshField3D& DENS_t,
                              const MeshField3D& DENS, const MeshField3D& MOMX, const MeshField3D& MOMY,
                              const MeshField3D& MOMZ) const;

private:
    const mesh::MeshBase3D* mesh_;
    atmosphere::HydrometeorTable hydro_;
    int nwaters_, nices_;
    utility::DualArray<Real> wv_;  //< (Nnode_v) integration weights in the vertical direction
};

}  // namespace cloud
}  // namespace FElib
