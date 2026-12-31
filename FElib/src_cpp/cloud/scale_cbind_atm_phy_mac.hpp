/*
 * @par Description
 * The registration of the tracers and the setup of the schemes of the cloud macrophysics, through the C binding
 * (FElib/src/cloud/macrophysics/scale_cbind_atm_phy_mac.F90). The schemes are ported
 * (scale_atm_phy_mac_lscond.hpp).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"

namespace FElib {
namespace cloud {

//! Schemes. The values must match MAC_TYPEID_* of scale_cbind_atm_phy_mac.F90.
enum class MacType {
    kLscond = 2  //!< LSCOND: large-scale condensation; QV, QC
};

//! @param name MAC_TYPE of the namelist. @throws std::invalid_argument if it is not supported.
MacType MacTypeFromName(const std::string& name);

//! Registers the tracers of the scheme (ATMOS_HYDROMETEOR_regist). common::AtmosMoistSetup must have been called.
//! @throws std::invalid_argument if water substances are already registered.
CloudTracers RegistMacTracers(MacType type);

//! Sets up the scheme (ATMOS_PHY_MAC_*_setup).
void MacSetup(MacType type);

}  // namespace cloud
}  // namespace FElib
