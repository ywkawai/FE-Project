/*
 * @par Description
 * Driver of the surface flux schemes on the regional domain (DGM), for the dry atmosphere: calculates
 * the fluxes at the bottom of the atmosphere, and adds the tendencies due to them. Ported from
 * cal_tend_from_sfcflx and cal_del_flux of model/atm_nonhydro3d/src/atmos/mod_atmos_phy_sfc.F90.
 *
 * CalcFlux: at each horizontal node of the elements at the surface, the wind is that of the second
 * node from the surface, and the density and the temperature of the air are those at the surface.
 * AddTendency: in the elements at the surface,
 *   tendency = - Lift(Fscale nz flux) of the bottom face
 * for MOMX, MOMY (the momentum fluxes) and RHOH_p (the sensible heat flux), which is the heating of the
 * dynamical core.
 *
 * As in Fortran, the tendencies are not divided by Gsqrt: the metric of the topography is ignored.
 *
 * Differences from the Fortran version:
 *  - CalcFlux and AddTendency are separate, so that the fluxes calculated at an interval longer than
 *    the time step can act in every step. Fortran adds the tendencies only at the steps when the fluxes are
 *    calculated.
 *  - Lift is applied to each vertical line: the lifting of a horizontal face does not couple them.
 *  - The latent heat and water vapor fluxes, and that of MOMZ (always 0 in Fortran) are not calculated.
 *  - Not supported: the global domain, where the components of the wind have to be converted.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <variant>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "surface/scale_atm_phy_sf_flux.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace surface {

using data::MeshField2D;
using data::MeshField3D;

//! Parameters of the driver.
struct DriverSfParams {
    std::string sfcflx_type = "CONST";  //< SFCFLX_TYPE: CONST or SIMPLE
    SfConstParams constant;             //< used with CONST
    SfSimpleParams simple;              //< used with SIMPLE
};

//! The variables of the atmosphere which the fluxes depend on (the interior is read).
struct SfInput {
    const MeshField3D &DDENS, &MOMX, &MOMY, &DENS_hyd, &PRES, &Rtot;
};

//! The fluxes, on Mesh2D() of the mesh.
struct SfFluxes {
    MeshField2D &MU, &MV, &SH;
};

class AtmPhySfDGMDriver {
public:
    //! @param mesh mesh, whose metrics have been set; must outlive this object.
    //! @throws std::invalid_argument for an sfcflx_type that is not supported or a wrong parameter.
    AtmPhySfDGMDriver(const mesh::MeshCubeDom3D& mesh, const DriverSfParams& params);
    AtmPhySfDGMDriver(const AtmPhySfDGMDriver&) = delete;
    AtmPhySfDGMDriver& operator=(const AtmPhySfDGMDriver&) = delete;

    //! Overwrites the fluxes (interior).
    //! @param SFC_TEMP temperature of the surface [K]. @param nowsec current time [s].
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcFlux(const SfFluxes& flux, const MeshField2D& SFC_TEMP, const SfInput& in, Real nowsec) const;

    //! Adds the tendencies due to the fluxes.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void AddTendency(MeshField3D& MOMX_tp, MeshField3D& MOMY_tp, MeshField3D& RHOH_p, const SfFluxes& flux) const;

private:
    template <typename Scheme>
    void CalcFluxImpl(const Scheme& scheme, const SfFluxes& flux, const MeshField2D& SFC_TEMP, const SfInput& in) const;

    const mesh::MeshCubeDom3D* mesh_;
    DriverSfParams params_;
    utility::DualArray<Real> lift_;  //< (Np): Lift from the node of the bottom face below each node
};

}  // namespace surface
}  // namespace FElib
