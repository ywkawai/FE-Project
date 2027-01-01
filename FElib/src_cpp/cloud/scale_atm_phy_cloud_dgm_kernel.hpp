/*
 * @par Description
 * Parts which the cloud processes of the DGM share (internal: include it only in the sources of the cloud processes):
 * the check of the fields, and the formulas of a node, used in the kernels.
 *
 * The structures of pointers are captured by value in the kernels. Their index i is that of the node in a local
 * mesh, p + Np * ke.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "cloud/scale_atm_phy_cloud_dgm_common.hpp"
#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace cloud {
namespace kernel {

using std::size_t;

//! The values of a field (MeshField2D or MeshField3D) in the local mesh n on the device.
template <typename Field>
Real* Val(Field& f, int n)
{
    return f.Local(n).DeviceVal().data();
}
template <typename Field>
const Real* Val(const Field& f, int n)
{
    return f.Local(n).DeviceVal().data();
}

//! Number of the nodes of the interior of the local mesh n.
inline size_t NodeNum(const mesh::MeshBase3D& mesh, int n)
{
    const size_t Np = mesh.RefElem3D().Np();
    return Np * mesh.LocalMesh(n).Ne();
}

//! @throws std::invalid_argument if a field is null or not on the mesh. caller: for the message.
void CheckFields(const std::string& caller, const mesh::MeshBase3D& mesh,
                 const std::vector<const MeshField3D*>& fields);
//! The same for the fields on Mesh2D() of the mesh.
void CheckFields2D(const std::string& caller, const mesh::MeshBase3D& mesh,
                   const std::vector<const MeshField2D*>& fields);
//! The check of the arguments of CalcTendency of the drivers.
void CheckDriverFields(const std::string& caller, const mesh::MeshBase3D& mesh, int tracer_num, const CloudTends& tend,
                       const CloudSfcFluxes& sflx, const CloudInput& in);

//! Sets the interior to zero (asynchronous).
void SetZero(MeshField3D& f);
void SetZero(const CloudSfcFluxes& sflx, const mesh::MeshBase3D& mesh);

//! The state of the atmosphere at the nodes.
struct AtmosViews {
    const Real *DDENS, *DENS_hyd, *PRES, *Rtot, *CVtot, *CPtot;

    inline Real DENS(size_t i) const { return DENS_hyd[i] + DDENS[i]; }
    inline Real TEMP(size_t i) const { return PRES[i] / (DENS(i) * Rtot[i]); }
    inline Real RHOE(size_t i) const { return TEMP(i) * CVtot[i] * DENS(i); }

    //! The heating of the dynamical core [J/m3/s] from the tendencies of the internal energy and the specific heats.
    inline Real CalcRHOH(size_t i, Real RHOE_t, Real CP_t, Real CV_t, Real RPRE00) const
    {
        return RHOE_t - (CP_t + std::log(PRES[i] * RPRE00) * (CVtot[i] / CPtot[i] * CP_t - CV_t)) * PRES[i] / Rtot[i];
    }
};
inline AtmosViews GetAtmosViews(const CloudInput& in, int n)
{
    return {Val(in.DDENS, n), Val(in.DENS_hyd, n), Val(in.PRES, n),
            Val(in.Rtot, n),  Val(in.CVtot, n),    Val(in.CPtot, n)};
}

//! PrecipState at the nodes.
struct PrecipStateViews {
    Real *DENS, *TEMP, *CPtot, *CVtot, *RHOE;

    //! Sets the state before the precipitation.
    inline void Init(size_t i, const AtmosViews& atm) const
    {
        DENS[i] = atm.DENS(i);
        TEMP[i] = atm.TEMP(i);
        CPtot[i] = atm.CPtot[i];
        CVtot[i] = atm.CVtot[i];
        RHOE[i] = atm.RHOE(i);
    }
};
inline PrecipStateViews GetPrecipStateViews(PrecipState& s, int n)
{
    return {Val(s.DENS, n), Val(s.TEMP, n), Val(s.CPtot, n), Val(s.CVtot, n), Val(s.RHOE, n)};
}

//! The tendencies due to the precipitation, from the change of PrecipState during 1 / rdt.
struct PrecipTend {
    AtmosViews atm;
    PrecipStateViews state;
    Real *DENS_t, *RHOH;
    Real rdt, RPRE00;

    //! Sets DENS_t and adds the heating to RHOH. state.DENS becomes the density before the precipitation, which the
    //! tendencies of the momentum need.
    inline void Calc(size_t i) const
    {
        const Real DENS0 = atm.DENS(i);
        const Real RHOE_t = (state.RHOE[i] - atm.RHOE(i)) * rdt;
        const Real CP_t = (state.CPtot[i] - atm.CPtot[i]) * rdt, CV_t = (state.CVtot[i] - atm.CVtot[i]) * rdt;
        DENS_t[i] = (state.DENS[i] - DENS0) * rdt;
        RHOH[i] += atm.CalcRHOH(i, RHOE_t, CP_t, CV_t, RPRE00);
        state.DENS[i] = DENS0;
    }
};

//! The specific heats of a hydrometeor (Fortran set_hydrometeor_heat_capacity).
struct HeatCapacity {
    Real CP, CV;
};
inline HeatCapacity GetHeatCapacity(const atmosphere::HydrometeorTable& hydro, bool is_ice)
{
    if (is_ice) return {hydro.CP_ICE, hydro.CV_ICE};
    return {hydro.CP_WATER, hydro.CV_WATER};
}

//! The density and the specific heats at the nodes, which change with the mass of the hydrometeors. While the
//! hydrometeors are processed, CPtot and CVtot are multiplied by the density (Fortran RHOCP, RHOCV).
struct MassViews {
    Real *DENS, *CPtot, *CVtot;

    //! Adds the density dDENS of a hydrometeor; CPtot and CVtot are multiplied by the density.
    inline void Add(size_t i, Real dDENS, HeatCapacity heat) const
    {
        DENS[i] += dDENS;
        CPtot[i] += heat.CP * dDENS;
        CVtot[i] += heat.CV * dDENS;
    }
};
//! Multiplies, or divides, the specific heats by the density at len nodes (asynchronous).
void MultiplyHeatByDens(MassViews s, size_t len);
void DivideHeatByDens(MassViews s, size_t len);

}  // namespace kernel
}  // namespace cloud
}  // namespace FElib
