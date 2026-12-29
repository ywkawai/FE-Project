/*
 * @par Description
 * Sedimentation of the hydrometeors in the columns (DGM). Ported from
 * atm_phy_cloud_dgm_common_sedimentation and _sedimentation_momentum of
 * FElib/src/cloud/common/scale_atm_phy_cloud_dgm_common.F90.
 *
 * Step: for each hydrometeor, one Euler step of
 *   d(rho q)/dt = - dF/dz,  F = w rho q - nu d(rho q)/dz,  nu = |w| dz / 2,
 * where w is the terminal velocity (negative downward) and dz is the mean node spacing of the element. The
 * numerical flux is the Lax-Friedrichs one, multiplied by a factor of the element from which the water
 * flows out, so that no more than the mass of the element flows out. Then the negative values are removed,
 * keeping the mass of the element. The density and the specific heats change with rho q, and the internal
 * energy with the energy which the water carries, F CV TEMP, and its potential energy, - F g.
 * CalcMomentumTendency: the momentum carried by the falling water.
 *
 * As in Fortran:
 *  - the vertical derivatives are not divided by Gsqrt: the metric of the topography is ignored;
 *  - the fluxes at the surface and the mass flux are those in the element, without the factor above.
 *    They differ from the change of the mass of the column where the factor acts. In a test
 *    with rain of 8 m/s, by 0.1 - 0.3 % of the mass for |w| dt / dz = 0.5, and by 1 - 3 % for 1. The scheme
 *    was unstable for 2;
 *  - the diffusive part of F does not vanish at the top of the domain.
 *
 * Differences from the Fortran version:
 *  - The derivatives and the lifting are applied to each vertical line, which they do not couple.
 *  - Only the tracers with mass are supported (not number densities).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace cloud {

using Real = double;
using data::MeshField2D;
using data::MeshField3D;

//! The state which the sedimentation changes (the interior).
struct SedimentationState {
    MeshField3D &DENS, &CPtot, &CVtot;
    MeshField3D& RHOE;               //< internal energy [J/m3]
    std::vector<MeshField3D*> RHOQ;  //< rho q of the hydrometeors: the liquid water, then the ice
};

//! The fluxes, positive upward, to which those of a step are added.
struct SedimentationFluxes {
    MeshField3D& FLX_hydro;                               //< mass flux of all the hydrometeors [kg/m2/s]
    MeshField2D &SFLX_rain, &SFLX_snow;                   //< mass fluxes of the liquid water and the ice at the surface
    MeshField2D& SFLX_ENGI;                               //< flux of the internal energy at the surface [J/m2/s]
};

class Sedimentation {
public:
    //! @param mesh mesh, whose metrics have been set; must outlive this object.
    //! @param nwaters, nices numbers of the hydrometeors of the liquid water and the ice.
    Sedimentation(const mesh::MeshBase3D& mesh, const atmosphere::HydrometeorTable& hydro, int nwaters, int nices);
    Sedimentation(const Sedimentation&) = delete;
    Sedimentation& operator=(const Sedimentation&) = delete;

    //! One step of dt [s].
    //! @param TEMP temperature at the beginning of the step [K]
    //! @param vterm terminal velocities, in the order of RHOQ [m/s]
    //! @param flux_weight the weight with which the fluxes are added: 1 / (number of the steps) for the mean.
    //! @throws std::invalid_argument if a field is not on the mesh, or a number of the fields is wrong.
    void Step(const SedimentationState& s, const SedimentationFluxes& flux, const MeshField3D& TEMP,
              const std::vector<const MeshField3D*>& vterm, Real dt, Real flux_weight);

    //! Overwrites the tendencies of the momentum (interior).
    //! @param FLX_hydro the mass flux of Step.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcMomentumTendency(MeshField3D& MOMX_t, MeshField3D& MOMY_t, MeshField3D& MOMZ_t, const MeshField3D& DENS,
                              const MeshField3D& MOMX, const MeshField3D& MOMY, const MeshField3D& MOMZ,
                              const MeshField3D& FLX_hydro) const;

private:
    struct LocalWork {
        utility::DualArray<Real> dz;                      //< (Ne) mean node spacing
        utility::DualArray<Real> dzq, dze, nu, dq, de;    //< (Np, Ne)
        utility::DualArray<Real> fct;                     //< (Ne) factor of the fluxes
        utility::DualArray<Real> outflux;                 //< (2, Ne) mass flowing out through the bottom and top faces
        utility::DualArray<Real> delflx;                  //< (Nfp_v, 2, Ne, 2) of rho q and the energy
    };

    //! @throws std::invalid_argument if a field is not on the mesh.
    void Check(const std::vector<const MeshField3D*>& fields) const;

    const mesh::MeshBase3D* mesh_;
    atmosphere::HydrometeorTable hydro_;
    int nwaters_, nices_;
    utility::DualArray<Real> dmat_;  //< (Nnode_v, Nnode_v) vertical derivative
    utility::DualArray<Real> lift_;  //< (Nnode_v, 2) lifting of the bottom and top faces (lumped mass matrix)
    utility::DualArray<Real> wh_;    //< (Nfp_v) integration weights of a horizontal face
    std::vector<LocalWork> work_;
};

}  // namespace cloud
}  // namespace FElib
