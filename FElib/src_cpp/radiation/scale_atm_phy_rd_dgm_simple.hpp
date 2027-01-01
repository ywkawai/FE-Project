/*
 * @par Description
 * The simplified radiation schemes based on Vallis et al. (2018), with only the absorption and the emission:
 *  - Gray: one longwave band, whose optical depth depends on the water vapor and CO2 (their Eq. 5); the
 *    atmosphere is transparent to the shortwave radiation;
 *  - LWbnd2+SWbnd1: two longwave bands and one shortwave band (their Eqs. 6 and 7).
 * The shortwave radiation reflected at the surface is not absorbed.
 * Ported from FElib/src/radiation/scale_atm_phy_rd_dgm_simple.F90 (AtmPhyRadSimple).
 *
 * The optical depth is calculated for each layer between two vertically adjacent nodes, and the fluxes are
 * integrated through the column of the elements. A flux has the same value on both sides of the elements.
 *
 * Differences from the Fortran version:
 *  - The parameters are given (RdSimpleParams) instead of read from the namelist.
 *  - The 3D output is only the net upward flux of the longwave and shortwave radiation, from which the heating is
 *    calculated (CalcRadiativeHeating).
 *  - The temperature is calculated here from the state.
 *
 * @par Reference
 *  - Vallis, G.K., et al. 2018: Isca, v1.0: a framework for the global modelling of the atmospheres of Earth
 *    and other planets at varying levels of complexity. Geosci. Model Dev., 11, 843-859.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace radiation {

using data::MeshField2D;
using data::MeshField3D;
using Real = double;

//! Parameters (the Fortran namelist PARAM_ATMOS_PHY_RD_DGM_SIMPLE). The prefix V2018_ of the names is left out.
struct RdSimpleParams {
    std::string simple_rd_type = "Gray";  //!< SIMPLE_RD_TYPE: Gray or LWbnd2+SWbnd1

    std::string gray_params_type = "V2018";       //!< GRAY_OPTDEPTH_PARAMS_TYPE: BO2013, V2018 or USER
    std::array<Real, 4> gray_optdepth_lw{};       //!< GRAY_OPTDEPTH_LW_PARAMS (A, mu, B, C), used with USER

    std::string bnd_params_type = "V2018";        //!< LWbnd2SWbnd1_OPTDEPTH_PARAMS_TYPE: V2018 or USER
    std::array<Real, 2> bnd_optdepth_sw{};        //!< LWbnd2SWbnd1_OPTDEPTH_SW_PARAMS (a, c), used with USER
    std::array<Real, 4> bnd_optdepth_lw{};        //!< LWbnd2SWbnd1_OPTDEPTH_LW_PARAMS (a, b, c, d), used with USER
    std::array<Real, 4> bnd_optdepth_lw_window{}; //!< LWbnd2SWbnd1_OPTDEPTH_LW_window_PARAMS (a, b, c, d), with USER
    Real bnd_lw_window_frac = 0.0;                //!< LWbnd2SWbnd1_LW_window_FRAC, used with USER
    int bnd_sw_kadd = 4;                 //!< LWbnd2SWbnd1_OPTDEPTH_SW_kadd: number of layers above the model top
    Real bnd_sw_qv_above_mot = 1.0e-3;   //!< LWbnd2SWbnd1_OPTDEPTH_SW_QV_above_MOT: QV there

    Real diffusivity_factor = 1.0;  //!< DiffusivityFactor
    Real pCO2 = 360.0;              //!< pCO2 [ppmv]
};

//! The state. QV may be nullptr (dry air).
struct RdInput {
    const MeshField3D &DDENS, &DENS_hyd, &PRES, &Rtot;
    const MeshField3D* QV = nullptr;
};

//! The upward and downward fluxes [W/m2] (positive) of the longwave and shortwave radiation at one level.
struct RdFluxes2D {
    MeshField2D &LW_up, &LW_dn, &SW_up, &SW_dn;
};

//! The optical depths of a layer (Fortran calc_optical_thick); the equation numbers are those of Vallis et al. (2018).
//! The terms of CO2, which is uniform, are included in the constant coefficients a_*.
//! qv: specific humidity, dsig: difference of sigma (the pressure divided by 1000 hPa) between both ends of the layer.
struct RdOptDepth {
    bool is_gray;
    Real a_lw, b_lw, c_lw;     //!< longwave; not in the window in the case of two bands
    Real a_win, b_win, c_win;  //!< longwave, window
    Real a_sw;                 //!< shortwave
    Real FRAC_LW[2];           //!< the fraction of the longwave spectrum in each band
    Real diffFactor;           //!< diffusivity factor
    int kadd;                  //!< number of layers above the model top, for the shortwave radiation
    Real QV_above_MOT;         //!< specific humidity there

    //! Eq. 5
    Real DtauGray(Real qv, Real dsig) const { return (a_lw + b_lw * qv) * dsig; }
    //! Eq. 7a
    Real DtauLW(Real qv, Real dsig) const { return (a_lw + b_lw * std::log(c_lw * qv + 1.0)) * dsig; }
    //! Eq. 7b
    Real DtauWindow(Real qv, Real dsig) const { return (a_win + qv * (b_win + c_win * qv)) * dsig; }
    //! Eq. 6. @param tau_sw the optical depth above the layer
    Real DtauSW(Real tau_sw, Real qv, Real dsig) const
    {
        const Real t = tau_sw + 5.194e-1;
        const Real b_sw = std::exp(1.887e-2 / (tau_sw + 9.522e-3) + 1.603 / (t * t));
        return (a_sw + b_sw * qv) * dsig;
    }
};

class RdSimple {
public:
    //! @param mesh must outlive this object.
    //! @throws std::invalid_argument for an unknown type or a parameter out of range.
    RdSimple(const mesh::MeshBase3D& mesh, const RdSimpleParams& params);

    //! The fluxes in the interior.
    //! @param FLX_net (out) net upward flux of the longwave and shortwave radiation [W/m2].
    //! @param sfc, toa (out) fluxes at the surface and the top of the model.
    //! @param SOLINS insolation at the top of the atmosphere [W/m2], @param SFC_TEMP surface temperature [K],
    //! @param SFC_ALB albedo of the surface for the shortwave radiation.
    //! @throws std::invalid_argument if a field is not on the mesh.
    void CalcFlux(MeshField3D& FLX_net, const RdFluxes2D& sfc, const RdFluxes2D& toa, const RdInput& in,
                  const MeshField2D& SOLINS, const MeshField2D& SFC_TEMP, const MeshField2D& SFC_ALB);

private:
    void CheckFields(const MeshField3D& FLX_net, const RdFluxes2D& sfc, const RdFluxes2D& toa, const RdInput& in,
                     const MeshField2D& SOLINS, const MeshField2D& SFC_TEMP, const MeshField2D& SFC_ALB) const;

    const mesh::MeshBase3D* mesh_;
    RdOptDepth optdep_;
    std::vector<utility::DualArray<Real>> work_;  //!< for each local mesh: (Np * Ne, 3), trans_lw and Src
};

}  // namespace radiation
}  // namespace FElib
