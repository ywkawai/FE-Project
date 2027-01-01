/*
 * @par Description
 * The surface fluxes with constant bulk coefficients (SfSimpleFlux) from the 2D fields of the state of the air.
 * A component below the atmosphere, such as the ocean, calculates them on its own mesh from the state given by
 * the coupler. Ported from calculate_surface_flux of model/atm_nonhydro3d/src/ocean/mod_ocean_component.F90.
 *
 * On the cubed sphere, U, V and the momentum fluxes are the components in the coordinates of the panel, as in
 * AtmPhySfDGMDriver.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "surface/scale_atm_phy_sf_dgm_driver.hpp"
#include "surface/scale_atm_phy_sf_flux.hpp"

namespace FElib {
namespace surface {

//! The state of the air near the surface (the interior is read).
struct SfInput2D {
    const MeshField2D &U, &V, &W;            //!< wind [m/s; U, V on the cubed sphere: rad/s]
    const MeshField2D &TEMP, &QV;            //!< temperature [K] and specific humidity [kg/kg]
    const MeshField2D &SFC_DENS, &SFC_PRES;  //!< density [kg/m3] and pressure [Pa] at the surface
    const MeshField2D &ZLEV;                 //!< height of U, V [m]; used only on the cubed sphere
};

class SfSimpleFlux2D {
public:
    //! @param mesh rectangular or cubed-sphere mesh; must outlive this object.
    SfSimpleFlux2D(const mesh::MeshBase2D& mesh, const SfSimpleParams& params,
                   const atmosphere::HydrometeorTable& hydro, const atmosphere::SaturationParams& saturation);

    //! Overwrites the fluxes (interior). MW is that of the vertical momentum.
    //! @param SFC_TEMP temperature of the surface [K].
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcFlux(const SfFluxes& flux, MeshField2D& MW, const MeshField2D& SFC_TEMP, const SfInput2D& in) const;

private:
    const mesh::MeshBase2D* mesh_;
    bool is_cubed_sphere_;
    Real RPlanet_;  //!< only for the cubed sphere
    SfSimpleFlux scheme_;
};

}  // namespace surface
}  // namespace FElib
