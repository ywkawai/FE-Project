/*
 * @par Description
 * Common parts of the cloud processes for the DGM.
 * Ported from FElib/src/cloud/common/scale_atm_phy_cloud_dgm_common.F90 (only the negative fixer,
 * atm_phy_cloud_dgm_common_negative_fixer, which the tracer advection also uses). Also the arguments and the
 * heating which the drivers of the microphysics and the macrophysics share.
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

#include <cmath>
#include <vector>

#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace cloud {

using Real = double;
using data::MeshField2D;
using data::MeshField3D;

//! The tracers of a scheme: QV, those of the liquid water and those of the ice, in this order.
struct CloudTracers {
    int qs;       //!< the index of QV (common::TracerInqId); the others follow it
    int nwaters;  //!< number of the tracers of the liquid water
    int nices;    //!< number of the tracers of the ice

    int Num() const { return 1 + nwaters + nices; }
};

//! The variables of the atmosphere (the interior is read).
struct CloudInput {
    const MeshField3D &DDENS, &MOMX, &MOMY, &MOMZ, &DENS_hyd, &PRES, &Rtot, &CVtot, &CPtot;
    std::vector<const MeshField3D*> Q;  //< the mass ratios of the tracers of the scheme, from QV
};

//! The tendencies (the interior is overwritten).
struct CloudTends {
    MeshField3D& DENS_t;
    MeshField3D &MOMX_t, &MOMY_t, &MOMZ_t;
    MeshField3D& RHOH;                 //< heating [J/m3/s]
    MeshField3D& EVAPORATE;            //< number concentration of evaporated cloud [/m3/s]
    std::vector<MeshField3D*> RHOQ_t;  //< those of rho q, in the order of CloudInput::Q
};

//! The fluxes at the surface, positive upward, on Mesh2D() of the mesh (the interior is overwritten).
struct CloudSfcFluxes {
    MeshField2D &RAIN, &SNOW;  //< mass fluxes of the liquid water and the ice [kg/m2/s]
    MeshField2D& ENGI;         //< flux of the internal energy, with the latent heat of the ice [J/m2/s]
};

//! The heating of the dynamical core [J/m3/s] from the tendencies of the internal energy and the specific heats
//! (rp00: 1 / PRE00).
inline Real CloudHeating(Real rhoe_t, Real cp_t, Real cv_t, Real pres, Real rtot, Real cvtot, Real cptot, Real rp00)
{
    return rhoe_t - (cp_t + std::log(pres * rp00) * (cvtot / cptot * cp_t - cv_t)) * pres / rtot;
}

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
