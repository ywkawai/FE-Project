#include "scale_atm_dyn_dgm_nonhydro3d_common.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/device.hpp"
#include "utility/dual_array.hpp"
#include "utility/parallel_for.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using data::VariableInfo;
using std::size_t;

// ---------------------------------------------------------------------------
// Information of the variables
// ---------------------------------------------------------------------------

const std::array<VariableInfo, kPrgVarNum>& PrgVarInfo()
{
    static const std::array<VariableInfo, kPrgVarNum> info{{
        {kPrgVarDDENS, "DDENS", "deviation of density", "kg/m3", 3, "XYZ", "air_density"},
        {kPrgVarTHERM, "THERM", "THERM", "-", 3, "XYZ", ""},
        {kPrgVarMOMZ, "MOMZ", "momentum z", "kg/m2/s", 3, "XYZ", "northward_mass_flux_of_air"},
        {kPrgVarMOMX, "MOMX", "momentum x", "kg/m2/s", 3, "XYZ", "upward_mass_flux_of_air"},
        {kPrgVarMOMY, "MOMY", "momentum y", "kg/m2/s", 3, "XYZ", "eastward_mass_flux_of_air"},
    }};
    return info;
}

const std::array<VariableInfo, kAuxVarNum>& AuxVarInfo()
{
    static const std::array<VariableInfo, kAuxVarNum> info{{
        {kAuxVarPRESHYDRO, "PRES_hyd", "hydrostatic part of pressure", "Pa", 3, "XYZ", ""},
        {kAuxVarDENSHYDRO, "DENS_hyd", "hydrostatic part of density", "kg/m3", 3, "XYZ", ""},
        {kAuxVarTHERMHYDRO, "THERM_hyd", "hydrostatic part of THERM", "kg/m3", 3, "XYZ", ""},
        {kAuxVarPRES, "PRES", "pressure", "Pa", 3, "XYZ", "air_pressure"},
        {kAuxVarPT, "PT", "potential temperature", "K", 3, "XYZ", "potential_temperature"},
        {kAuxVarRtot, "RTOT", "Total gas constant", "J/kg/K", 3, "XYZ", ""},
        {kAuxVarCVtot, "CVTOT", "Total heat capacity", "J/kg/K", 3, "XYZ", ""},
        {kAuxVarCPtot, "CPTOT", "Total heat capacity", "J/kg/K", 3, "XYZ", ""},
        {kAuxVarQdry, "QDRY", "dry air", "kg/kg", 3, "XYZ", ""},
        {kAuxVarPRESHYDRO_REF, "PRES_hyd_REF", "hydrostatic reference pressure", "Pa", 3, "XYZ", ""},
    }};
    return info;
}

const std::array<VariableInfo, kPhyTendNum>& PhyTendInfo()
{
    static const std::array<VariableInfo, kPhyTendNum> info{{
        {kPhyTendDENS, "DENS_tp", "DENS_tp", "kg/m3/s", 3, "XYZ", "tendency of physical process for DENS"},
        {kPhyTendMOMX, "MOMX_tp", "MOMX_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMX"},
        {kPhyTendMOMY, "MOMY_tp", "MOMY_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMY"},
        {kPhyTendMOMZ, "MOMZ_tp", "MOMZ_tp", "kg/m2/s", 3, "XYZ", "tendency of physical process for MOMZ"},
        {kPhyTendRHOT, "RHOT_tp", "RHOT_tp", "kg/m3.K/s", 3, "XYZ", "tendency of physical process for RHOT"},
        {kPhyTendRHOH, "RHOH_p", "RHOH_p", "kg/m3.J/s", 3, "XYZ", "heating of physical process for THERM"},
    }};
    return info;
}

// ---------------------------------------------------------------------------
// Conversions between the thermodynamic variables
// ---------------------------------------------------------------------------

void DRHOT2PRES(LocalMeshField3D& PRES_, LocalMeshField3D& DPRES_, const LocalMeshField3D& DRHOT_,
                const HydroFields& hyd, const SpecificHeatFields& heat)
{
    CheckFields("nonhydro3d::DRHOT2PRES", {&PRES_, &DPRES_, &DRHOT_, &hyd.PRES_hyd, &hyd.THERM_hyd, &heat.Rtot,
                                           &heat.CVtot, &heat.CPtot});
    const auto PRES = PRES_.DeviceVal(), DPRES = DPRES_.DeviceVal();
    const ConstView2D DRHOT = DRHOT_.DeviceVal();
    const ConstView2D PRES_hyd = hyd.PRES_hyd.DeviceVal(), THERM_hyd = hyd.THERM_hyd.DeviceVal();
    const ConstView2D Rtot = heat.Rtot.DeviceVal(), CVtot = heat.CVtot.DeviceVal(), CPtot = heat.CPtot.DeviceVal();
    const Real PRES00 = common::Const().PRE00, rP0 = 1.0 / PRES00;

    utility::ParallelFor(PRES_.Mesh().RefElem3D().Np(), PRES_.Mesh().Ne(), [=](size_t p, size_t ke) {
        const Real RHOT = THERM_hyd(p, ke) + DRHOT(p, ke);
        PRES(p, ke) = PRES00 * std::pow(Rtot(p, ke) * rP0 * RHOT, CPtot(p, ke) / CVtot(p, ke));
        DPRES(p, ke) = PRES(p, ke) - PRES_hyd(p, ke);
    });
    utility::Fence();
}

namespace {

//! The density, and the kinetic and potential energy, at a node.
struct MechanicalEnergy {
    ConstView2D DDENS, MOMX, MOMY, MOMZ, DENS_hyd;
    mesh::LocalMesh3DData<utility::DeviceSpace> lmesh;
    utility::DeviceView<const int, 1> IndexH2Dto3D;
    Real Grav;

    MechanicalEnergy(const PrgFields& prg, const HydroFields& hyd)
        : DDENS(prg.DDENS.DeviceVal()),
          MOMX(prg.MOMX.DeviceVal()),
          MOMY(prg.MOMY.DeviceVal()),
          MOMZ(prg.MOMZ.DeviceVal()),
          DENS_hyd(hyd.DENS_hyd.DeviceVal()),
          lmesh(prg.DDENS.Mesh().DeviceData()),
          IndexH2Dto3D(prg.DDENS.Mesh().RefElem3D().DeviceData().IndexH2Dto3D),
          Grav(common::Const().GRAV)
    {
    }

    Real DENS(size_t p, size_t ke) const { return DENS_hyd(p, ke) + DDENS(p, ke); }

    //! MOM^i G_ij MOM^j / (2 DENS)
    Real Kinetic(size_t p, size_t ke) const
    {
        const size_t ph = IndexH2Dto3D(p), ke2D = lmesh.EMap3Dto2D(ke);
        const Real G11 = lmesh.G_ij(ph, ke2D, 0, 0), G21 = lmesh.G_ij(ph, ke2D, 1, 0), G22 = lmesh.G_ij(ph, ke2D, 1, 1);
        const Real mom_u1 = G11 * MOMX(p, ke) + G21 * MOMY(p, ke);
        const Real mom_u2 = G21 * MOMX(p, ke) + G22 * MOMY(p, ke);
        return 0.5 * (MOMX(p, ke) * mom_u1 + MOMY(p, ke) * mom_u2 + MOMZ(p, ke) * MOMZ(p, ke)) / DENS(p, ke);
    }

    Real Potential(size_t p, size_t ke) const { return Grav * DENS(p, ke) * lmesh.zlev(p, ke); }
};

}  // namespace

void EnTot2PRES(LocalMeshField3D& PRES_, LocalMeshField3D& DPRES_, const LocalMeshField3D& EnTot_,
                const PrgFields& prg, const HydroFields& hyd, const SpecificHeatFields& heat)
{
    CheckFields("nonhydro3d::EnTot2PRES", {&PRES_, &DPRES_, &EnTot_, &prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ,
                                           &hyd.PRES_hyd, &hyd.DENS_hyd, &heat.Rtot, &heat.CVtot});
    const auto PRES = PRES_.DeviceVal(), DPRES = DPRES_.DeviceVal();
    const ConstView2D EnTot = EnTot_.DeviceVal(), PRES_hyd = hyd.PRES_hyd.DeviceVal();
    const ConstView2D Rtot = heat.Rtot.DeviceVal(), CVtot = heat.CVtot.DeviceVal();
    const MechanicalEnergy energy(prg, hyd);

    utility::ParallelFor(PRES_.Mesh().RefElem3D().Np(), PRES_.Mesh().Ne(), [=](size_t p, size_t ke) {
        PRES(p, ke) = (EnTot(p, ke) - energy.Potential(p, ke) - energy.Kinetic(p, ke)) * Rtot(p, ke) / CVtot(p, ke);
        DPRES(p, ke) = PRES(p, ke) - PRES_hyd(p, ke);
    });
    utility::Fence();
}

void DRHOT2EnTot(LocalMeshField3D& EnTot_, const PrgFields& prg, const HydroFields& hyd,
                 const SpecificHeatFields& heat)
{
    CheckFields("nonhydro3d::DRHOT2EnTot", {&EnTot_, &prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &prg.DRHOT,
                                            &hyd.DENS_hyd, &hyd.THERM_hyd, &heat.Rtot, &heat.CVtot, &heat.CPtot});
    const auto EnTot = EnTot_.DeviceVal();
    const ConstView2D DRHOT = prg.DRHOT.DeviceVal(), THERM_hyd = hyd.THERM_hyd.DeviceVal();
    const ConstView2D Rtot = heat.Rtot.DeviceVal(), CVtot = heat.CVtot.DeviceVal(), CPtot = heat.CPtot.DeviceVal();
    const MechanicalEnergy energy(prg, hyd);
    const Real PRES00 = common::Const().PRE00, rP0 = 1.0 / PRES00;

    utility::ParallelFor(EnTot_.Mesh().RefElem3D().Np(), EnTot_.Mesh().Ne(), [=](size_t p, size_t ke) {
        const Real RHOT = THERM_hyd(p, ke) + DRHOT(p, ke);
        const Real PRES = PRES00 * std::pow(Rtot(p, ke) * rP0 * RHOT, CPtot(p, ke) / CVtot(p, ke));
        EnTot(p, ke) = PRES * CVtot(p, ke) / Rtot(p, ke) + energy.Kinetic(p, ke) + energy.Potential(p, ke);
    });
    utility::Fence();
}

void CalcRHOTHyd(LocalMeshField3D& RHOT_hyd_, const LocalMeshField3D& PRES_hyd_)
{
    CheckFields("nonhydro3d::CalcRHOTHyd", {&RHOT_hyd_, &PRES_hyd_});
    const auto RHOT_hyd = RHOT_hyd_.DeviceVal();
    const ConstView2D PRES_hyd = PRES_hyd_.DeviceVal();
    const auto& c = common::Const();
    const Real PRES00 = c.PRE00, Rdry = c.Rdry, kappa = c.CVdry / c.CPdry;

    utility::ParallelFor(RHOT_hyd_.Mesh().RefElem3D().Np(), RHOT_hyd_.Mesh().Ne(), [=](size_t p, size_t ke) {
        RHOT_hyd(p, ke) = PRES00 / Rdry * std::pow(PRES_hyd(p, ke) / PRES00, kappa);
    });
    utility::Fence();
}

// ---------------------------------------------------------------------------
// The tendencies of the physical processes
// ---------------------------------------------------------------------------

namespace {

//! @tparam kEnTot false: RHOT scheme, true: total energy scheme (dt.RHOT_dt is the tendency of the total energy)
template <bool kEnTot>
void AddPhyTend(const std::string& caller, const TendViews& dt, const PhyTendFields& phytend,
                const LocalMeshField3D& DPRES_, const LocalMeshField3D& PRES_hyd_, const LocalMeshField3D& Rtot_,
                const LocalMeshField3D& CPtot_)
{
    CheckFields(caller, {&phytend.DENS_tp, &phytend.MOMX_tp, &phytend.MOMY_tp, &phytend.MOMZ_tp, &phytend.RHOT_tp,
                         &phytend.RHOH_p, &DPRES_, &PRES_hyd_, &Rtot_, &CPtot_});
    const size_t Np = DPRES_.Mesh().RefElem3D().Np(), Ne = DPRES_.Mesh().Ne();
    CheckTendViews(caller, dt, Np, Ne);

    const ConstView2D DENS_tp = phytend.DENS_tp.DeviceVal(), MOMX_tp = phytend.MOMX_tp.DeviceVal();
    const ConstView2D MOMY_tp = phytend.MOMY_tp.DeviceVal(), MOMZ_tp = phytend.MOMZ_tp.DeviceVal();
    const ConstView2D RHOT_tp = phytend.RHOT_tp.DeviceVal(), RHOH_p = phytend.RHOH_p.DeviceVal();
    const ConstView2D DPRES = DPRES_.DeviceVal(), PRES_hyd = PRES_hyd_.DeviceVal();
    const ConstView2D Rtot = Rtot_.DeviceVal(), CPtot = CPtot_.DeviceVal();
    const Real rP0 = 1.0 / common::Const().PRE00;

    utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
        dt.DENS_dt(p, ke) += DENS_tp(p, ke);
        dt.MOMX_dt(p, ke) += MOMX_tp(p, ke);
        dt.MOMY_dt(p, ke) += MOMY_tp(p, ke);
        dt.MOMZ_dt(p, ke) += MOMZ_tp(p, ke);

        const Real EXNER = std::pow((PRES_hyd(p, ke) + DPRES(p, ke)) * rP0, Rtot(p, ke) / CPtot(p, ke));
        if constexpr (kEnTot) {
            dt.RHOT_dt(p, ke) += RHOH_p(p, ke) + (CPtot(p, ke) * EXNER) * RHOT_tp(p, ke);
        } else {
            dt.RHOT_dt(p, ke) += RHOT_tp(p, ke) + RHOH_p(p, ke) / (CPtot(p, ke) * EXNER);
        }
    });
    utility::Fence();
}

}  // namespace

void AddPhyTendRHOT(const TendViews& dt, const PhyTendFields& phytend, const LocalMeshField3D& DPRES,
                    const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot)
{
    AddPhyTend</*kEnTot=*/false>("nonhydro3d::AddPhyTendRHOT", dt, phytend, DPRES, PRES_hyd, Rtot, CPtot);
}

void AddPhyTendEnTot(const TendViews& dt, const PhyTendFields& phytend, const LocalMeshField3D& DPRES,
                     const LocalMeshField3D& PRES_hyd, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot)
{
    AddPhyTend</*kEnTot=*/true>("nonhydro3d::AddPhyTendEnTot", dt, phytend, DPRES, PRES_hyd, Rtot, CPtot);
}

// ---------------------------------------------------------------------------
// The horizontal gradient of the hydrostatic pressure
// ---------------------------------------------------------------------------

namespace {

//! The jump of the numerical flux (central flux) times Fscale / 2 at the face nodes, del_flux (NfpTot, 2, Ne)
//! for DPhydDx and DPhydDy (Fortran get_phyd_hgrad_numflux_generalhvc).
void CalcPhydHGradDelFlux(utility::DeviceView<Real, 3> del_flux, const LocalMeshField3D& PRES_hyd_,
                          const LocalMeshField3D& PRES_hyd_ref_)
{
    const mesh::LocalMesh3D& mesh = PRES_hyd_.Mesh();
    const auto lmesh = mesh.DeviceData();
    const auto IndexH2Dto3D_bnd = mesh.RefElem3D().DeviceData().IndexH2Dto3D_bnd;
    const Real *PRES_hyd = PRES_hyd_.DeviceVal().data(), *PRES_hyd_ref = PRES_hyd_ref_.DeviceVal().data();
    const Real *Gsqrt = lmesh.Gsqrt.data(), *gam = lmesh.gam.data();
    const Real *G13 = &lmesh.GI3(0, 0, 0), *G23 = &lmesh.GI3(0, 0, 1);

    utility::ParallelFor(mesh.RefElem3D().NfpTot(), mesh.Ne(), [=](size_t fp, size_t ke) {
        const size_t iM = lmesh.VMapM(fp, ke), iP = lmesh.VMapP(fp, ke);
        const Real nx = lmesh.normal_fn(fp, ke, 0), ny = lmesh.normal_fn(fp, ke, 1), nz = lmesh.normal_fn(fp, ke, 2);

        // GsqrtV * (PRES_hyd - PRES_hyd_ref) * Fscale / 2 on each side
        const Real GsqrtH = lmesh.GsqrtH(IndexH2Dto3D_bnd(fp), lmesh.EMap3Dto2D(ke));
        const Real GsqrtV_M = Gsqrt[iM] / (gam[iM] * gam[iM]) / GsqrtH;
        const Real GsqrtV_P = Gsqrt[iP] / (gam[iP] * gam[iP]) / GsqrtH;
        const Real flux_M = lmesh.Fscale(fp, ke) * 0.5 * GsqrtV_M * (PRES_hyd[iM] - PRES_hyd_ref[iM]);
        const Real flux_P = lmesh.Fscale(fp, ke) * 0.5 * GsqrtV_P * (PRES_hyd[iP] - PRES_hyd_ref[iP]);

        del_flux(fp, 0, ke) = (nx + G13[iP] * nz) * flux_P - (nx + G13[iM] * nz) * flux_M;
        del_flux(fp, 1, ke) = (ny + G23[iP] * nz) * flux_P - (ny + G23[iM] * nz) * flux_M;
    });
}

//! GsqrtV = Gsqrt / (gam^2 GsqrtH) at the nodes of the interior elements, (Np, Ne).
void CalcGsqrtV(utility::DeviceView<Real, 2> GsqrtV, const mesh::LocalMesh3D& mesh)
{
    const auto lmesh = mesh.DeviceData();
    const auto IndexH2Dto3D = mesh.RefElem3D().DeviceData().IndexH2Dto3D;
    utility::ParallelFor(mesh.RefElem3D().Np(), mesh.Ne(), [=](size_t p, size_t ke) {
        const Real GsqrtH = lmesh.GsqrtH(IndexH2Dto3D(p), lmesh.EMap3Dto2D(ke));
        GsqrtV(p, ke) = lmesh.Gsqrt(p, ke) / (lmesh.gam(p, ke) * lmesh.gam(p, ke) * GsqrtH);
    });
}

}  // namespace

template <typename ElemOp>
void CalcPhydHGrad(LocalMeshField3D& DPhydDx_, LocalMeshField3D& DPhydDy_, const LocalMeshField3D& PRES_hyd_,
                   const LocalMeshField3D& PRES_hyd_ref_, const ElemOp& elem_op)
{
    CheckFields("nonhydro3d::CalcPhydHGrad", {&DPhydDx_, &DPhydDy_, &PRES_hyd_, &PRES_hyd_ref_});
    const mesh::LocalMesh3D& mesh = PRES_hyd_.Mesh();
    const auto lmesh = mesh.DeviceData();
    const int Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot(), Ne = mesh.Ne();

    // This function is called only when the hydrostatic state is set, so the work arrays are not kept.
    utility::DualArray<Real> del_flux_work, GsqrtV_work, flux_work;

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(del_flux_work, NfpTot, 2, Ne);
    CalcPhydHGradDelFlux(del_flux, PRES_hyd_, PRES_hyd_ref_);

    // 2. The fluxes at a node: Flux[direction][0: for DPhydDx, 1: for DPhydDy]
    const auto GsqrtV = ReserveView<2>(GsqrtV_work, Np, Ne);
    CalcGsqrtV(GsqrtV, mesh);
    const ConstView2D PRES_hyd = PRES_hyd_.DeviceVal(), PRES_hyd_ref = PRES_hyd_ref_.DeviceVal();
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][2]) {
        const size_t p = node.n, ke = node.ke;
        const Real GsqrtV_DPRES = GsqrtV(p, ke) * (PRES_hyd(p, ke) - PRES_hyd_ref(p, ke));
        Flux[0][0] = GsqrtV_DPRES;
        Flux[1][0] = 0.0;
        Flux[2][0] = lmesh.GI3(p, ke, 0) * GsqrtV_DPRES;
        Flux[0][1] = 0.0;
        Flux[1][1] = GsqrtV_DPRES;
        Flux[2][1] = lmesh.GI3(p, ke, 1) * GsqrtV_DPRES;
    };

    // 3. The gradient at a node: the divergence of the fluxes divided by GsqrtV
    const auto DPhydDx = DPhydDx_.DeviceVal(), DPhydDy = DPhydDy_.DeviceVal();
    const auto gradient = [=](const auto& /*op*/, const element::NodeIndex& node, const Real(&DFlux)[2]) {
        DPhydDx(node.n, node.ke) = DFlux[0];
        DPhydDy(node.n, node.ke) = DFlux[1];
    };

    // Calculate them at all nodes. Only the GPU needs the array of the fluxes.
    element::DivMetric metric = GetDivMetric(lmesh);
    metric.gsqrt = GsqrtV;
    utility::DeviceView<Real, 4> flux_view;
    if (utility::kHasDevice) flux_view = ReserveView<4>(flux_work, Np, 3, 2, Ne);
    element::FusedDiv<2>(elem_op.DeviceOp(), Ne, flux, del_flux, metric, gradient, flux_view);
    utility::Fence();
}

template void CalcPhydHGrad(LocalMeshField3D&, LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
                            const element::ElementOperationTensorProd3D&);
template void CalcPhydHGrad(LocalMeshField3D&, LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
                            const element::ElementOperationGeneral&);

// ---------------------------------------------------------------------------
// Calculations on a mesh
// ---------------------------------------------------------------------------

void CalcPressure(MeshField3D& PRES, MeshField3D& DPRES, const PrgVars& prg, const AuxVars& aux, bool entot_conserve)
{
    for (int n = 0; n < PRES.LocalMeshNum(); ++n) {
        const LocalMeshField3D& THERM = prg.THERM.Local(n);
        const HydroFields hyd{aux.DENS_hyd.Local(n), aux.PRES_hyd.Local(n), aux.THERM_hyd.Local(n)};
        const SpecificHeatFields heat{aux.Rtot.Local(n), aux.CVtot.Local(n), aux.CPtot.Local(n)};
        if (entot_conserve) {
            const PrgFields prg_fields{prg.DDENS.Local(n), prg.MOMX.Local(n), prg.MOMY.Local(n), prg.MOMZ.Local(n),
                                       THERM};
            EnTot2PRES(PRES.Local(n), DPRES.Local(n), /*EnTot=*/THERM, prg_fields, hyd, heat);
        } else {
            DRHOT2PRES(PRES.Local(n), DPRES.Local(n), /*DRHOT=*/THERM, hyd, heat);
        }
    }
}

void CalcThermPhyd(MeshField3D& THERM_hyd, const MeshField3D& PRES_hyd, const MeshField3D& /*DENS_hyd*/,
                   bool entot_conserve)
{
    if (entot_conserve) {
        throw std::invalid_argument("nonhydro3d::CalcThermPhyd: the total energy scheme is not implemented");
    }
    for (int n = 0; n < THERM_hyd.LocalMeshNum(); ++n) CalcRHOTHyd(THERM_hyd.Local(n), PRES_hyd.Local(n));
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
