#include "cloud/scale_cbind_atm_phy_mp.hpp"

#include <stdexcept>

extern "C" {
void felib_cbind_atmos_phy_mp_regist(int mp_typeid, int* iqs, int* nwaters, int* nices);
void felib_cbind_atmos_phy_mp_setup(int mp_typeid, int KA, int IA, int JA);
void felib_cbind_atmos_phy_mp_adjustment(int mp_typeid, int KA, int IA, int JA, int QA_MP, const double* DENS,
                                         const double* PRES, const double* CCN, double dt, double* TEMP, double* QTRC,
                                         double* CPtot, double* CVtot, double* RHOE_t, double* EVAPORATE);
void felib_cbind_atmos_phy_mp_terminal_velocity(int mp_typeid, int KA, int IA, int QHA_MP, const double* DENS,
                                                const double* TEMP, const double* RHOQ, double* vterm);
void felib_cbind_atmos_phy_mp_kessler_terminal_velocity(int Nh, int Nv, int Ne2D, int NeZ, const double* DENS,
                                                        const double* DENS_ref, const double* RHOQC,
                                                        const double* RHOQR, double* vterm_QC, double* vterm_QR);
}

namespace FElib {
namespace cloud {

MpType MpTypeFromName(const std::string& name)
{
    if (name == "KESSLER") return MpType::kKessler;
    if (name == "TOMITA08") return MpType::kTomita08;
    if (name == "LSCOND") {
        throw std::invalid_argument("MP_TYPE = LSCOND is now a scheme of the macrophysics: set ATMOS_PHY_MAC_DO in "
                                    "PARAM_ATMOS, and MAC_TYPE = 'LSCOND' and evap_precip = .false. in "
                                    "PARAM_ATMOS_PHY_MAC");
    }
    throw std::invalid_argument("MP_TYPE is not supported: " + name);
}

CloudTracers RegistMpTracers(MpType type)
{
    int iqs = 0;
    CloudTracers t{};
    felib_cbind_atmos_phy_mp_regist(static_cast<int>(type), &iqs, &t.nwaters, &t.nices);
    if (iqs < 1) throw std::invalid_argument("RegistMpTracers: water substances are already registered");
    t.qs = iqs - 1;
    return t;
}

void MpSetup(MpType type, std::size_t KA, std::size_t IA, std::size_t JA)
{
    felib_cbind_atmos_phy_mp_setup(static_cast<int>(type), static_cast<int>(KA), static_cast<int>(IA),
                                   static_cast<int>(JA));
}

void MpAdjustment(MpType type, std::size_t KA, std::size_t IA, std::size_t JA, int nq, double dt,
                  const MpAdjustmentArrays& a)
{
    felib_cbind_atmos_phy_mp_adjustment(static_cast<int>(type), static_cast<int>(KA), static_cast<int>(IA),
                                        static_cast<int>(JA), nq, a.DENS, a.PRES, a.CCN, dt, a.TEMP, a.QTRC,
                                        a.CPtot, a.CVtot, a.RHOE_t, a.EVAPORATE);
}

void MpTerminalVelocity(MpType type, std::size_t KA, std::size_t IA, int nhyd, const double* DENS, const double* TEMP,
                        const double* RHOQ, double* vterm)
{
    felib_cbind_atmos_phy_mp_terminal_velocity(static_cast<int>(type), static_cast<int>(KA), static_cast<int>(IA),
                                               nhyd, DENS, TEMP, RHOQ, vterm);
}

void MpKesslerTerminalVelocity(std::size_t nh, std::size_t nv, std::size_t ne2d, std::size_t nez,
                               const MpKesslerVtermArrays& a)
{
    felib_cbind_atmos_phy_mp_kessler_terminal_velocity(static_cast<int>(nh), static_cast<int>(nv),
                                                       static_cast<int>(ne2d), static_cast<int>(nez), a.DENS,
                                                       a.DENS_ref, a.RHOQC, a.RHOQR, a.vterm_QC, a.vterm_QR);
}

}  // namespace cloud
}  // namespace FElib
