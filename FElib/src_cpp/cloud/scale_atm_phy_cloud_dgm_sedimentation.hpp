/*
 * @par Description
 * Sedimentation of the hydrometeors in the columns (DGM). Ported from
 * atm_phy_cloud_dgm_common_sedimentation and _sedimentation_momentum of
 * FElib/src/cloud/common/scale_atm_phy_cloud_dgm_common.F90.
 *
 * Step: for each hydrometeor, one Euler step of
 *   d(rho q)/dt = - dF/dz,  F = w rho q - nu d(rho q)/dz,  nu = |w| dz / 2,
 * where w is the terminal velocity (negative downward) and dz is the mean node spacing of the element. The
 * vertical derivative of F is divided by GsqrtV, the metric of the topography (it cancels in F). The
 * numerical flux is the Lax-Friedrichs one, multiplied by a factor of the element from which the water
 * flows out, so that no more than the mass of the element flows out. Then the negative values are removed,
 * keeping the mass of the element. The density and the specific heats change with rho q, and the internal
 * energy with the energy which the water carries, F CV TEMP, and its potential energy, - F g.
 * CalcMomentumTendency: the momentum carried by the falling water.
 *
 * As in Fortran:
 *  - the fluxes at the surface are the numerical ones, with the factor above, and agree with the change of the
 *    mass of the column. FLX_hydro, for the momentum, is the flux in the element, without the factor;
 *  - in a test with rain of 8 m/s, the scheme was unstable for |w| dt / dz = 2;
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
#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace cloud {

//! The state which the sedimentation changes (the interior).
struct SedimentationState {
    MeshField3D &DENS, &CPtot, &CVtot;
    MeshField3D& RHOE;               //!< internal energy [J/m3]
    std::vector<MeshField3D*> RHOQ;  //!< rho q of the hydrometeors: the liquid water, then the ice
};

//! The fluxes, positive upward, to which those of a step are added.
struct SedimentationFluxes {
    MeshField3D& FLX_hydro;              //!< mass flux in the elements, of all of them [kg/m2/s]
    MeshField2D &SFLX_rain, &SFLX_snow;  //!< those of the liquid water and the ice at the surface
    MeshField2D& SFLX_ENGI;              //!< flux of the internal energy at the surface [J/m2/s]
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

    //! Calculates the tendencies of the momentum.
    //! @param DENS the density before the sedimentation. @param FLX_hydro the mass flux of Step.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcMomentumTendency(const MomentumTends& tend, const MomentumFields& mom, const MeshField3D& DENS,
                              const MeshField3D& FLX_hydro) const;

private:
    //! Work of a local mesh, for one hydrometeor.
    struct LocalWork {
        utility::DualArray<Real> delz;            //!< (Ne) mean node spacing
        utility::DualArray<Real> DzRHOQ, DzRHOE;  //!< (Np, Ne) vertical gradients of rho q and its internal energy
        utility::DualArray<Real> NDcoefEuler;     //!< (Np, Ne) numerical viscosity
        utility::DualArray<Real> outward_flux;    //!< (2, Ne) mass flowing out through the bottom and top faces
        utility::DualArray<Real> fct_coef;        //!< (Ne) factor of the fluxes
        utility::DualArray<Real> del_flux, del_flux_ei;  //!< (Nfp_v, 2, Ne) of rho q and the internal energy
        utility::DualArray<Real> dRHOQ, dRHOE;    //!< (Np, Ne) the changes in a step

        LocalWork(const mesh::LocalMesh3D& lmesh, int Np, int Nfp_v, int Nnode_v);
    };

    void CheckStepArgs(const SedimentationState& s, const SedimentationFluxes& flux, const MeshField3D& TEMP,
                       const std::vector<const MeshField3D*>& vterm) const;

    const mesh::MeshBase3D* mesh_;
    atmosphere::HydrometeorTable hydro_;
    int nwaters_, nices_;
    utility::DualArray<Real> Dmat_;           //!< (Nnode_v, Nnode_v) vertical derivative
    utility::DualArray<Real> LiftMat_;        //!< (Nnode_v, 2) lifting of the bottom and top faces (lumped mass matrix)
    utility::DualArray<Real> FaceIntWeight_;  //!< (Nfp_v) integration weights of a horizontal face
    std::vector<LocalWork> work_;
};

}  // namespace cloud
}  // namespace FElib
