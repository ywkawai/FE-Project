/*
 * @par Description
 * Driver of the surface flux schemes (DGM): calculates the fluxes at the bottom of the atmosphere,
 * and adds the tendencies due to them. Ported from
 * cal_tend_from_sfcflx and cal_del_flux of model/atm_nonhydro3d/src/atmos/mod_atmos_phy_sfc.F90.
 *
 * CalcFlux: at each horizontal node of the elements at the surface, the wind is that of the second
 * node from the surface, and the density, the pressure, the temperature and the specific humidity of the
 * air are those at the surface. On the cubed sphere, the components of the wind in the coordinates of the
 * panel are converted to those of a local orthogonal basis for the scheme, and the momentum fluxes back.
 * AddTendency: in the elements at the surface,
 *   tendency = - Lift(Fscale nz flux) / GsqrtV of the bottom face, with the metric of the topography GsqrtV,
 * for MOMX, MOMY (the momentum fluxes) and RHOH_p (the sensible heat flux), which is the heating of the
 * dynamical core.
 * AddVaporTendency: in the same way, the water vapor flux for RHOQV_tp and DENS_tp, and for RHOH_p
 *   F(SFLX_QV CV_VAPOR SFC_TEMP) - (CP_t + log(PRES / PRE00) (CVtot / CPtot CP_t - CV_t)) TEMP,
 * where F is the tendency due to a flux, and CP_t = (CP_VAPOR - CPtot) DENS_tp and CV_t (the same with CV)
 * are DENS times the changes of the specific heats. The former is the internal energy which the vapor
 * carries, less its latent heat; the latter is the part of the change of RHOT due to the composition.
 *
 * Differences from the Fortran version:
 *  - CalcFlux and AddTendency are separate, so that the fluxes calculated at an interval longer than
 *    the time step can act in every step (Fortran: one subroutine with a flag).
 *  - Lift is applied to each vertical line: the lifting of a horizontal face does not couple them.
 *  - The flux of MOMZ (always 0 in Fortran) is not calculated. Its tendency is that of AddMomzTendency, for the
 *    fluxes that are given by another model component.
 *  - LHV of the energy of the vapor is not added: ENGI0 of QV, which is subtracted from it, is the same.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "surface/scale_atm_phy_sf_flux.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace surface {

using data::MeshField2D;
using data::MeshField3D;

//! Parameters of the driver.
struct DriverSfParams {
    std::string sfcflx_type = "CONST";  //!< SFCFLX_TYPE: CONST or SIMPLE
    SfConstParams constant;             //!< used with CONST
    SfSimpleParams simple;              //!< used with SIMPLE
    //! The table of the water substances: that of common::AtmosMoistSetup in a program with the SCALE library.
    atmosphere::HydrometeorTable hydro = atmosphere::ExactHydrometeorTable();
    atmosphere::SaturationParams saturation;  //!< used with SIMPLE
};

//! The variables of the atmosphere (the interior is read).
struct SfInput {
    const MeshField3D &DDENS, &MOMX, &MOMY, &DENS_hyd, &PRES, &Rtot, &CVtot, &CPtot;
    const MeshField3D* QV;  //!< the specific humidity; nullptr (0) for the dry atmosphere
};

//! The fluxes, on Mesh2D() of the mesh.
struct SfFluxes {
    MeshField2D &MU, &MV, &SH, &LH, &QV;
};

class AtmPhySfDGMDriver {
public:
    //! @param mesh regional or cubed-sphere mesh, whose metrics have been set; must outlive this object.
    //! @throws std::invalid_argument for an sfcflx_type that is not supported or a wrong parameter.
    AtmPhySfDGMDriver(const mesh::MeshBase3D& mesh, const DriverSfParams& params);
    AtmPhySfDGMDriver(const AtmPhySfDGMDriver&) = delete;
    AtmPhySfDGMDriver& operator=(const AtmPhySfDGMDriver&) = delete;

    //! Overwrites the fluxes (interior).
    //! @param SFC_TEMP temperature of the surface [K]. @param nowsec current time [s].
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcFlux(const SfFluxes& flux, const MeshField2D& SFC_TEMP, const SfInput& in, Real nowsec) const;

    //! Adds the tendencies due to the fluxes of the momentum and the sensible heat.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void AddTendency(MeshField3D& MOMX_tp, MeshField3D& MOMY_tp, MeshField3D& RHOH_p, const SfFluxes& flux) const;

    //! Adds the tendency due to a flux MW of the vertical momentum.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void AddMomzTendency(MeshField3D& MOMZ_tp, const MeshField2D& MW) const;

    //! Adds the tendencies due to the water vapor flux. Call it, too, for the moist atmosphere.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void AddVaporTendency(MeshField3D& DENS_tp, MeshField3D& RHOQV_tp, MeshField3D& RHOH_p, const SfFluxes& flux,
                          const MeshField2D& SFC_TEMP, const SfInput& in) const;

private:
    template <typename Scheme>
    void CalcFluxWithScheme(const Scheme& scheme, const SfFluxes& flux, const MeshField2D& SFC_TEMP,
                            const SfInput& in) const;
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CheckFields(const std::vector<const MeshField3D*>& fields) const;
    void CheckFields2D(const std::vector<const MeshField2D*>& fields) const;
    void CheckFluxes(const SfFluxes& flux) const;
    void CheckInput(const SfInput& in, const MeshField2D& SFC_TEMP) const;

    const mesh::MeshBase3D* mesh_;
    bool is_cubed_sphere_;
    Real RPlanet_;  //!< only for the cubed sphere
    DriverSfParams params_;
    atmosphere::Saturation saturation_;
    utility::DualArray<Real> Lift_;  //!< (Np): Lift from the node of the bottom face below each node
};

}  // namespace surface
}  // namespace FElib
