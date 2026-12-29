/*
 * @par Description
 * The schemes of the cloud microphysics of the SCALE library, called through the C binding
 * (FElib/src/cloud/microphysics/scale_cbind_atm_phy_mp.F90). They are not ported: the schemes of the
 * SCALE library work on the device, too. LSCOND, a scheme of FElib, is ported (scale_atm_phy_mp_lscond.hpp).
 *
 * With OpenACC, the arrays given to MpAdjustment and Mp*TerminalVelocity are host addresses of arrays
 * which are present on the device (those of utility::DualArray and the mesh fields are). The scheme
 * finds and changes the device copies, and nothing is copied between the host and the device.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <string>

namespace FElib {
namespace cloud {

//! Schemes. The values must match MP_TYPEID_* of scale_cbind_atm_phy_mp.F90.
enum class MpType {
    kKessler = 1,   //!< KESSLER: warm rain; QV, QC, QR (Kessler 1969; Klemp and Wilhelmson 1978)
    kTomita08 = 2,  //!< TOMITA08: one-moment bulk scheme with ice; QV, QC, QR, QI, QS, QG (Tomita 2008)
    kLscond = 4     //!< LSCOND: large-scale condensation; QV, QC. Only the registration and the setup are here
};

//! @param name MP_TYPE of the namelist. @throws std::invalid_argument if it is not supported.
MpType MpTypeFromName(const std::string& name);

//! The tracers of a scheme: QV, those of the liquid water and those of the ice, in this order.
struct MpTracers {
    int qs;       //!< the index of QV (common::TracerInqId); the others follow it
    int nwaters;  //!< number of the tracers of the liquid water
    int nices;    //!< number of the tracers of the ice

    int Num() const { return 1 + nwaters + nices; }
};

//! Registers the tracers of the scheme (ATMOS_HYDROMETEOR_regist). common::AtmosMoistSetup must have been called.
//! @throws std::invalid_argument if water substances are already registered.
MpTracers RegistMpTracers(MpType type);

//! Sets up the scheme (ATMOS_PHY_MP_*_setup) for arrays of up to KA IA JA values. The schemes of the SCALE library
//! have one setup in the process: the last one is used.
void MpSetup(MpType type, std::size_t KA, std::size_t IA, std::size_t JA);

//! The arrays of MpAdjustment, of n = KA IA JA values; the first index is the vertical one unless the scheme
//! treats each node alone (kKessler, kTomita08).
struct MpAdjustmentArrays {
    const double *DENS, *PRES;            //!< (in) density [kg/m3] and pressure [Pa]
    const double* CCN;                    //!< (in) number concentration of the CCN [/m3]; not used by kKessler
    double* TEMP;                         //!< (inout) temperature [K]
    double* QTRC;                         //!< (inout) mass ratios of the tracers (n, MpTracers::Num())
    double *CPtot, *CVtot;                //!< (inout) specific heats [J/kg/K]
    double *RHOE_t, *EVAPORATE;           //!< (out) tendency of the internal energy [J/m3/s], evaporated cloud [/m3/s]
};

//! Changes the state by the phase changes during dt [s] at a constant density (ATMOS_PHY_MP_*_adjustment); not for
//! kLscond (LscondScheme).
//! The kernels on the queues must have finished; so have those of the scheme on return.
void MpAdjustment(MpType type, std::size_t KA, std::size_t IA, std::size_t JA, int nq, double dt,
                  const MpAdjustmentArrays& a);

//! The terminal velocities vterm (KA, nhyd, IA) [m/s] of the hydrometeors, negative downward, for the density [kg/m3]
//! and the temperature [K] (KA, IA) and the densities of the hydrometeors RHOQ (KA, nhyd, IA) [kg/m3]
//! (ATMOS_PHY_MP_*_terminal_velocity); only for kTomita08 (for kKessler, MpKesslerTerminalVelocity). For the queues,
//! see MpAdjustment.
void MpTerminalVelocity(MpType type, std::size_t KA, std::size_t IA, int nhyd, const double* DENS, const double* TEMP,
                        const double* RHOQ, double* vterm);

//! The arrays of MpKesslerTerminalVelocity: (nodes of an element, elements of a local mesh without the halo).
struct MpKesslerVtermArrays {
    const double *DENS, *DENS_ref;   //!< (in) density, and that of the reference state [kg/m3]
    const double *RHOQC, *RHOQR;     //!< (in) densities of the cloud water and the rain [kg/m3]
    double *vterm_QC, *vterm_QR;     //!< (out) terminal velocities [m/s], negative downward
};

//! The terminal velocities of kKessler in the columns of a local mesh of nh nv nodes in an element and ne2d nez
//! elements (ATMOS_PHY_MP_KESSLER_terminal_velocity). For the queues, see MpAdjustment.
//! The formula is not written in C++, because it differs between the versions of the SCALE library.
void MpKesslerTerminalVelocity(std::size_t nh, std::size_t nv, std::size_t ne2d, std::size_t nez,
                               const MpKesslerVtermArrays& a);

}  // namespace cloud
}  // namespace FElib
