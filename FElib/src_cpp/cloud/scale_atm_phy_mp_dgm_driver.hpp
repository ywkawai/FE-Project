/*
 * @par Description
 * Driver of the cloud microphysics (DGM): the tendencies due to the schemes of the SCALE library
 * (scale_cbind_atm_phy_mp.hpp). Ported from AtmosPhyMp_calc_tendency_core and calc_tendency_Kessler of
 * model/atm_nonhydro3d/src/atmos/mod_atmos_phy_mp.F90.
 *
 * CalcSchemeTendency: the scheme changes a copy of the state during dt at a constant density. The
 * tendencies are the differences divided by dt. For KESSLER, a tendency of rho q of a hydrometeor does
 * not take more than there is: it is limited to -rho q / dt, the difference being taken from QV, with
 * its latent heat. The heating of the dynamical core is
 *   RHOH = RHOE_t - (CP_t + log(PRES / PRE00) (CVtot / CPtot CP_t - CV_t)) PRES / Rtot,
 * where RHOE_t is the tendency of the internal energy, and CP_t and CV_t are those of the specific heats.
 *
 * Differences from the Fortran version:
 *  - There is one set of the variables of the atmosphere (Fortran: also filtered ones for the scheme).
 *  - The precipitation is not ported yet.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "cloud/scale_cbind_atm_phy_mp.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace cloud {

using Real = double;
using data::MeshField3D;

//! Parameters of the driver.
struct DriverMpParams {
    MpType type = MpType::kKessler;             //< MP_TYPE
    MpTracers tracers{};                        //< the result of RegistMpTracers
    Real dtsec = 0.0;                           //< interval of the updates of the tendencies [s]
    atmosphere::HydrometeorTable hydro{};       //< the result of common::AtmosMoistSetup
};

//! The variables of the atmosphere (the interior is read).
struct MpInput {
    const MeshField3D &DDENS, &DENS_hyd, &PRES, &Rtot, &CVtot, &CPtot;
    std::vector<const MeshField3D*> Q;  //< the mass ratios of the tracers of the scheme, from QV
};

//! The tendencies (the interior is overwritten).
struct MpTends {
    MeshField3D& RHOH;                 //< heating [J/m3/s]
    MeshField3D& EVAPORATE;            //< number concentration of evaporated cloud [/m3/s]
    std::vector<MeshField3D*> RHOQ_t;  //< those of rho q, in the order of MpInput::Q
};

class AtmPhyMpDGMDriver {
public:
    //! Sets up the scheme (MpSetup).
    //! @param mesh mesh; must outlive this object.
    //! @throws std::invalid_argument for a wrong parameter.
    AtmPhyMpDGMDriver(const mesh::MeshBase3D& mesh, const DriverMpParams& params);
    AtmPhyMpDGMDriver(const AtmPhyMpDGMDriver&) = delete;
    AtmPhyMpDGMDriver& operator=(const AtmPhyMpDGMDriver&) = delete;

    //! The tendencies due to the phase changes.
    //! @throws std::invalid_argument if a field is not on the mesh, or the number of the tracers is wrong.
    void CalcSchemeTendency(const MpTends& tend, const MpInput& in);

private:
    //! The state which the scheme changes, (Np, Ne) of a local mesh; QTRC: (Np, Ne, number of the tracers).
    struct Work {
        utility::DualArray<Real> DENS, TEMP, CPtot, CVtot, RHOE_t, QTRC;
    };

    const mesh::MeshBase3D* mesh_;
    DriverMpParams params_;
    std::vector<Work> work_;  //< of each local mesh
};

}  // namespace cloud
}  // namespace FElib
