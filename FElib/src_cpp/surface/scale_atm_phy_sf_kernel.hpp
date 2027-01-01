/*
 * @par Description
 * Parts which the surface flux drivers share (internal: include it only in the sources of the drivers).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>

#include "data/scale_meshfield_base.hpp"
#include "surface/scale_atm_phy_sf_dgm_driver.hpp"
#include "surface/scale_atm_phy_sf_flux.hpp"
#include "utility/device.hpp"

namespace FElib {
namespace surface {
namespace kernel {

using std::size_t;

//! The values (p, ke) of a field in a local mesh on the device.
using FieldView = utility::View<Real, 2, utility::DeviceSpace>;

//! The fluxes of SfFluxes in a local mesh, used in the kernels.
struct FluxViews {
    FieldView MU, MV, SH, LH, QV;

    FluxViews(const SfFluxes& flux, int n)
        : MU(flux.MU.Local(n).DeviceVal()),
          MV(flux.MV.Local(n).DeviceVal()),
          SH(flux.SH.Local(n).DeviceVal()),
          LH(flux.LH.Local(n).DeviceVal()),
          QV(flux.QV.Local(n).DeviceVal())
    {
    }

    inline void Set(size_t p2D, size_t ke2D, const SfNodeFlux& flux) const
    {
        MU(p2D, ke2D) = flux.MU;
        MV(p2D, ke2D) = flux.MV;
        SH(p2D, ke2D) = flux.SH;
        LH(p2D, ke2D) = flux.LH;
        QV(p2D, ke2D) = flux.QV;
    }
};

}  // namespace kernel
}  // namespace surface
}  // namespace FElib
