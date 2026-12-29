/*
 * @par Description
 * Driver of the cloud microphysics (DGM): the tendencies due to the schemes of the SCALE library
 * (scale_cbind_atm_phy_mp.hpp) and the large-scale condensation (scale_atm_phy_mp_lscond.hpp), on the regional
 * and global meshes. Ported from AtmosPhyMp_calc_tendency_core, calc_tendency_Kessler,
 * calc_tendency_Tomita08 and calc_tendency_lscond of model/atm_nonhydro3d/src/atmos/mod_atmos_phy_mp.F90.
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
 * formula above, are added. For LSCOND, the cloud water is removed at once instead (CondensateRemoval).
 *
 * Differences from the Fortran version:
 *  - For TOMITA08, the nodes are not reordered into columns, as the scheme treats each node alone.
 *  - There is one set of the variables of the atmosphere (Fortran: also filtered ones for the scheme).
 *  - Without the precipitation, the tendencies of the density and the momentum and the fluxes at the surface
 *    are set to zero (Fortran: not changed).
 *  - For LSCOND, nstep_sedimentation has no effect (see CondensateRemoval), and EVAPORATE and the terminal velocity
 *    are zero (Fortran: not set). The mask of the cumulus parameterization is not supported.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <optional>
#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_condensate_removal.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_sedimentation.hpp"
#include "cloud/scale_cbind_atm_phy_mp.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace cloud {

//! Parameters of the driver.
struct DriverMpParams {
    MpType type = MpType::kKessler;             //< MP_TYPE
    MpTracers tracers{};                        //< the result of RegistMpTracers
    Real dtsec = 0.0;                           //< interval of the updates of the tendencies [s]
    atmosphere::HydrometeorTable hydro{};       //< the result of common::AtmosMoistSetup
    bool do_precipitation = true;
    int nstep_sedimentation = 1;                //< ntmax_sedimentation
};

//! The variables of the atmosphere (the interior is read).
struct MpInput {
    const MeshField3D &DDENS, &MOMX, &MOMY, &MOMZ, &DENS_hyd, &PRES, &Rtot, &CVtot, &CPtot;
    std::vector<const MeshField3D*> Q;  //< the mass ratios of the tracers of the scheme, from QV
};

//! The tendencies (the interior is overwritten).
struct MpTends {
    MeshField3D& DENS_t;
    MeshField3D &MOMX_t, &MOMY_t, &MOMZ_t;
    MeshField3D& RHOH;                 //< heating [J/m3/s]
    MeshField3D& EVAPORATE;            //< number concentration of evaporated cloud [/m3/s]
    std::vector<MeshField3D*> RHOQ_t;  //< those of rho q, in the order of MpInput::Q
};

//! The fluxes at the surface, positive upward, on Mesh2D() of the mesh (the interior is overwritten).
struct MpSfcFluxes {
    MeshField2D &RAIN, &SNOW;  //< mass fluxes of the liquid water and the ice [kg/m2/s]
    MeshField2D& ENGI;         //< flux of the internal energy, with the latent heat of the ice [J/m2/s]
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
    void CalcTendency(const MpTends& tend, const MpSfcFluxes& sflx, const MpInput& in);

    //! The terminal velocity of a hydrometeor at the last CalcTendency with the precipitation [m/s].
    //! @param i 0 for the tracer after QV. @throws std::out_of_range for a wrong index.
    const MeshField3D& TerminalVelocity(int i) const { return vterm_.at(static_cast<std::size_t>(i)); }

private:
    //! The tendencies of rho q and RHOH due to the phase changes.
    void CalcSchemeTendency(const MpTends& tend, const MpInput& in);
    //! LSCOND: changes the state work_[n].
    void Condense(const MpTends& tend, const MpInput& in, int n);
    void CalcTerminalVelocity(const MpInput& in);
    void AddPrecipitationTendency(const MpTends& tend, const MpSfcFluxes& sflx, const MpInput& in);

    //! The state which the scheme changes, (Np, Ne) of a local mesh; QTRC: (Np, Ne, number of the tracers).
    struct Work {
        utility::DualArray<Real> DENS, TEMP, CPtot, CVtot, RHOE_t, QTRC;
        utility::DualArray<Real> CCN, RHOQ, VTERM;  //< only for TOMITA08; RHOQ, VTERM: (Np, number of hydrometeors, Ne)
    };

    const mesh::MeshBase3D* mesh_;
    DriverMpParams params_;
    std::vector<Work> work_;  //< of each local mesh

    // For the precipitation: the state which falls, and the mass flux.
    std::optional<Sedimentation> sedimentation_;  //< not for LSCOND
    std::optional<CondensateRemoval> removal_;    //< for LSCOND
    MeshField3D dens_, temp_, cptot_, cvtot_, rhoe_, flx_hydro_;
    std::vector<MeshField3D> rhoq_, vterm_;  //< of the hydrometeors
};

}  // namespace cloud
}  // namespace FElib
