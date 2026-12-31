#include "cloud/scale_cbind_atm_phy_mac.hpp"

#include <stdexcept>

extern "C" {
void felib_cbind_atmos_phy_mac_regist(int mac_typeid, int* iqs, int* nwaters, int* nices);
void felib_cbind_atmos_phy_mac_setup(int mac_typeid);
}

namespace FElib {
namespace cloud {

MacType MacTypeFromName(const std::string& name)
{
    if (name == "LSCOND") return MacType::kLscond;
    throw std::invalid_argument("MAC_TYPE is not supported: " + name);
}

CloudTracers RegistMacTracers(MacType type)
{
    int iqs = 0;
    CloudTracers t{};
    felib_cbind_atmos_phy_mac_regist(static_cast<int>(type), &iqs, &t.nwaters, &t.nices);
    if (iqs < 1) throw std::invalid_argument("RegistMacTracers: water substances are already registered");
    t.qs = iqs - 1;
    return t;
}

void MacSetup(MacType type) { felib_cbind_atmos_phy_mac_setup(static_cast<int>(type)); }

}  // namespace cloud
}  // namespace FElib
