/*
 * @par Description
 * Common parts of the cloud processes for the DGM.
 * Ported from FElib/src/cloud/common/scale_atm_phy_cloud_dgm_common.F90 (only the negative fixer,
 * atm_phy_cloud_dgm_common_negative_fixer, which the tracer advection also uses).
 *
 * Negative fixer, in each element: the negative values of rho q of each tracer are removed, and the others
 * are multiplied by a factor so that the mass of the tracer in the element does not change (0 if it is
 * negative). For the tracers with mass, the density and the internal energy change with rho q at each node
 * (at the temperature before the fixer), then the internal energy is multiplied by a factor that keeps its
 * integral in the element, and the change of the potential energy is subtracted from it. The specific heats,
 * the pressure and DRHOT are those of the new state.
 *
 * Differences from the Fortran version:
 *  - The hydrostatic part of RHOT (THERM_hyd) is given instead of being computed from PRES_hyd.
 *  - The time step, which Fortran does not use, is not an argument. Qdry is also an output.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace cloud {

using Real = double;
using data::MeshField3D;

class NegativeFixer {
public:
    //! @param mesh mesh; must outlive the object.
    //! @param thermo one for each tracer given to Apply.
    NegativeFixer(const mesh::MeshBase3D& mesh, const std::vector<atmosphere::TracerThermo>& thermo);

    //! Fixes the tracers, over the interior.
    //! @param q the mass ratios of the tracers (in/out)
    //! @param DDENS, PRES, Rtot, CVtot, CPtot (in/out); the specific heats must be those of q
    //! @param Qdry (out) the mass ratio of the dry air
    //! @param DRHOT (out) nullptr if it is not needed
    //! @throws std::invalid_argument if a field is not on the mesh, or the number of q is not that of thermo.
    void Apply(const std::vector<MeshField3D*>& q, MeshField3D& DDENS, MeshField3D& PRES, MeshField3D& Rtot,
               MeshField3D& CVtot, MeshField3D& CPtot, MeshField3D& Qdry, MeshField3D* DRHOT,
               const MeshField3D& DENS_hyd, const MeshField3D& THERM_hyd);

private:
    const mesh::MeshBase3D* mesh_;
    std::vector<atmosphere::TracerThermo> thermo_;
    MeshField3D ddens0_, engi0_, engi_;  //< DDENS and the internal energy before the fixer; the new internal energy
};

}  // namespace cloud
}  // namespace FElib
