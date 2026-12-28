#include "cloud/scale_cbind_atm_phy_mp.hpp"

#include <stdexcept>

extern "C" {
void felib_cbind_atmos_phy_mp_regist(int mp_typeid, int* iqs, int* nwaters, int* nices);
void felib_cbind_atmos_phy_mp_setup(int mp_typeid);
void felib_cbind_atmos_phy_mp_adjustment(int mp_typeid, int KA, int IA, int JA, int QA_MP, const double* DENS,
                                         const double* PRES, double dt, double* TEMP, double* QTRC, double* CPtot,
                                         double* CVtot, double* RHOE_t, double* EVAPORATE);
}

namespace FElib {
namespace cloud {

MpType MpTypeFromName(const std::string& name)
{
    if (name == "KESSLER") return MpType::kKessler;
    throw std::invalid_argument("MP_TYPE is not supported: " + name);
}

MpTracers RegistMpTracers(MpType type)
{
    int iqs = 0;
    MpTracers t{};
    felib_cbind_atmos_phy_mp_regist(static_cast<int>(type), &iqs, &t.nwaters, &t.nices);
    if (iqs < 1) throw std::invalid_argument("RegistMpTracers: water substances are already registered");
    t.qs = iqs - 1;
    return t;
}

void MpSetup(MpType type) { felib_cbind_atmos_phy_mp_setup(static_cast<int>(type)); }

void MpAdjustment(MpType type, std::size_t KA, std::size_t IA, std::size_t JA, int nq, double dt,
                  const MpAdjustmentArrays& a)
{
    felib_cbind_atmos_phy_mp_adjustment(static_cast<int>(type), static_cast<int>(KA), static_cast<int>(IA),
                                        static_cast<int>(JA), nq, a.DENS, a.PRES, dt, a.TEMP, a.QTRC, a.CPtot,
                                        a.CVtot, a.RHOE_t, a.EVAPORATE);
}

}  // namespace cloud
}  // namespace FElib
