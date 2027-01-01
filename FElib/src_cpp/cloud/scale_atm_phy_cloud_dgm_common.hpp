/*
 * @par Description
 * Common parts of the cloud processes for the DGM.
 * Ported from FElib/src/cloud/common/scale_atm_phy_cloud_dgm_common.F90 (only the negative fixer,
 * atm_phy_cloud_dgm_common_negative_fixer, which the tracer advection also uses). Also the arguments which the
 * cloud processes share.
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

#include <string>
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
    std::vector<const MeshField3D*> Q;  //!< the mass ratios of the tracers of the scheme, from QV
};

//! The tendencies (the interior is overwritten).
struct CloudTends {
    MeshField3D& DENS_t;
    MeshField3D &MOMX_t, &MOMY_t, &MOMZ_t;
    MeshField3D& RHOH;                 //!< heating [J/m3/s]
    MeshField3D& EVAPORATE;            //!< number concentration of evaporated cloud [/m3/s]
    std::vector<MeshField3D*> RHOQ_t;  //!< those of rho q, in the order of CloudInput::Q
};

//! The fluxes at the surface, positive upward, on Mesh2D() of the mesh (the interior is overwritten).
struct CloudSfcFluxes {
    MeshField2D &RAIN, &SNOW;  //!< mass fluxes of the liquid water and the ice [kg/m2/s]
    MeshField2D& ENGI;         //!< flux of the internal energy, with the latent heat of the ice [J/m2/s]
};

//! The momentum, and its tendencies (the interior is overwritten).
struct MomentumFields {
    const MeshField3D &MOMX, &MOMY, &MOMZ;
};
struct MomentumTends {
    MeshField3D &MOMX_t, &MOMY_t, &MOMZ_t;
};

//! Work of the drivers: the state which the precipitation changes.
struct PrecipState {
    MeshField3D DENS, TEMP, CPtot, CVtot;
    MeshField3D RHOE;  //!< internal energy [J/m3]

    //! @param prefix of the names of the fields
    PrecipState(const std::string& prefix, const mesh::MeshBase3D& mesh);
};

//! The variables which NegativeFixer changes with the tracers, over the interior.
struct NegativeFixerFields {
    MeshField3D &DDENS, &PRES, &Rtot, &CVtot, &CPtot;  //!< (in/out) the specific heats must be those of the tracers
    MeshField3D& Qdry;                                 //!< (out) the mass ratio of the dry air
    MeshField3D* DRHOT;                                //!< (out) nullptr if it is not needed
    const MeshField3D &DENS_hyd, &THERM_hyd;
};

class NegativeFixer {
public:
    //! @param mesh mesh; must outlive the object.
    //! @param thermo one for each tracer given to Apply.
    NegativeFixer(const mesh::MeshBase3D& mesh, const std::vector<atmosphere::TracerThermo>& thermo);

    //! Fixes the tracers, over the interior.
    //! @param QTRC the mass ratios of the tracers (in/out)
    //! @throws std::invalid_argument if a field is not on the mesh, or the number of QTRC is not that of thermo.
    void Apply(const std::vector<MeshField3D*>& QTRC, const NegativeFixerFields& f);

private:
    //! Removes the negative values of rho q, and changes DDENS and InternalEn_ with them. Local mesh n.
    void FixTracerMass(const std::vector<MeshField3D*>& QTRC, const NegativeFixerFields& f, int n);
    //! PRES and DRHOT of the internal energy, whose integral in the element is kept. Local mesh n.
    void CalcPressure(const NegativeFixerFields& f, int n);

    const mesh::MeshBase3D* mesh_;
    std::vector<atmosphere::TracerThermo> thermo_;
    MeshField3D DDENS0_, InternalEn0_;  //!< DDENS and the internal energy before the fixer
    MeshField3D InternalEn_;            //!< the new internal energy
};

}  // namespace cloud
}  // namespace FElib
