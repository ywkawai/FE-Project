/*
 * @par Description
 * Driver of the cloud microphysics (DGM): the tendencies due to the schemes of the SCALE library
 * (scale_cbind_atm_phy_mp.hpp), on the regional and global meshes. Ported from AtmosPhyMp_calc_tendency_core,
 * calc_tendency_Kessler and calc_tendency_Tomita08 of model/atm_nonhydro3d/src/atmos/mod_atmos_phy_mp.F90.
 *
 * The phase changes: the scheme changes a copy of the state during dt at a constant density. The
 * tendencies are the differences divided by dt. For KESSLER, a tendency of rho q of a hydrometeor does
 * not take more than there is: it is limited to -rho q / dt, the difference being taken from QV, with
 * its latent heat. The heating of the dynamical core is
 *   RHOH = RHOE_t - (CP_t + log(PRES / PRE00) (CVtot / CPtot CP_t - CV_t)) PRES / Rtot,
 * where RHOE_t is the tendency of the internal energy, and CP_t and CV_t are those of the specific heats.
 * The precipitation: the hydrometeors after the phase changes fall (Sedimentation) during dt, in
 * nstep_sedimentation steps with the terminal velocities at the beginning. The tendencies of the density,
 * rho q and the momentum, and RHOH, from the changes of the internal energy and the specific heats with the
 * formula above, are added.
 *
 * Differences from the Fortran version:
 *  - For TOMITA08, the nodes are not reordered into columns, as the scheme treats each node alone.
 *  - There is one set of the variables of the atmosphere (Fortran: also filtered ones for the scheme).
 *  - Without the precipitation, the tendencies of the density and the momentum and the fluxes at the surface
 *    are set to zero (Fortran: not changed).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_sedimentation.hpp"
#include "cloud/scale_cbind_atm_phy_mp.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace cloud {

//! Parameters of the driver.
struct DriverMpParams {
    MpType type = MpType::kKessler;             //!< MP_TYPE
    CloudTracers tracers{};                        //!< the result of RegistMpTracers
    Real dtsec = 0.0;                           //!< interval of the updates of the tendencies [s]
    atmosphere::HydrometeorTable hydro{};       //!< the result of common::AtmosMoistSetup
    bool do_precipitation = true;
    int nstep_sedimentation = 1;                //!< ntmax_sedimentation
};

class AtmPhyMpDGMDriver {
public:
    //! Sets up the scheme (MpSetup), so that only the driver made last works.
    //! @param mesh mesh; must outlive this object.
    //! @throws std::invalid_argument for a wrong parameter.
    AtmPhyMpDGMDriver(const mesh::MeshBase3D& mesh, const DriverMpParams& params);
    AtmPhyMpDGMDriver(const AtmPhyMpDGMDriver&) = delete;
    AtmPhyMpDGMDriver& operator=(const AtmPhyMpDGMDriver&) = delete;

    //! Calculates the tendencies and the fluxes.
    //! @throws std::invalid_argument if a field is not on the mesh, or the number of the tracers is wrong.
    void CalcTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in);

    //! The terminal velocity of a hydrometeor at the last CalcTendency with the precipitation [m/s].
    //! @param i 0 for the tracer after QV. @throws std::out_of_range for a wrong index.
    const MeshField3D& TerminalVelocity(int i) const { return vterm_.at(i); }

private:
    //! Sets the tendencies of rho q and RHOH, those due to the phase changes.
    void CalcSchemeTendency(const CloudTends& tend, const CloudInput& in);
    //! Adds the tendencies due to the precipitation.
    void AddPrecipitationTendency(const CloudTends& tend, const CloudSfcFluxes& sflx, const CloudInput& in);

    //! The arrays given to the scheme, for a local mesh of Ne elements.
    struct SchemeWork {
        // the state which the scheme changes, (Np, Ne), and its tracers, (Np, Ne, number of the tracers)
        utility::DualArray<Real> DENS, TEMP, CPtot, CVtot, RHOE_t, QTRC;
        // only for TOMITA08: (Np, Ne), and the others (Np, number of the hydrometeors, Ne)
        utility::DualArray<Real> CCN, RHOQ, vterm;

        SchemeWork(MpType type, int Np, int Ne, int tracer_num);
    };

    // The parts of CalcSchemeTendency for the local mesh n.
    void SetSchemeState(const CloudInput& in, int n);
    void RunScheme(const CloudTends& tend, const CloudInput& in, int n);
    void CalcRHOQTendency(const CloudTends& tend, const CloudInput& in, int n);
    //! The same with the limit of KESSLER (see the top of this file); RHOE_t changes, too.
    void CalcLimitedRHOQTendency(const CloudTends& tend, const CloudInput& in, int n);
    void CalcHeating(const CloudTends& tend, const CloudInput& in, int n);

    // The parts of AddPrecipitationTendency.
    void SetPrecipState(const CloudTends& tend, const CloudInput& in);
    void CalcTerminalVelocity(const CloudInput& in);
    void CalcTerminalVelocityKessler(const CloudInput& in, int n);
    void CalcTerminalVelocityTomita08(int n);
    void AdvanceSedimentation(const CloudSfcFluxes& sflx);

    const mesh::MeshBase3D* mesh_;
    DriverMpParams params_;
    std::vector<SchemeWork> work_;  //!< of each local mesh

    // For the precipitation
    Sedimentation sedimentation_;
    PrecipState state_;                       //!< the state from which the hydrometeors fall
    std::vector<MeshField3D> RHOQ_, vterm_;  //!< rho q and the terminal velocities of the hydrometeors
    MeshField3D FLX_hydro_;                  //!< the mass flux
};

}  // namespace cloud
}  // namespace FElib
