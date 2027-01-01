#include "scale_atm_dyn_dgm_hydrostatic.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_linalgebra.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"
#include "mesh/scale_localmesh_2d.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace hydrostatic {

using std::size_t;

// ---------------------------------------------------------------------------
// Basic states
// ---------------------------------------------------------------------------

namespace {

void CheckSameMesh(const std::string& caller, const MeshField3D& f1, const MeshField3D& f2)
{
    if (&f1.Mesh() != &f2.Mesh()) {
        throw std::invalid_argument("hydrostatic::" + caller + ": the fields are on different meshes");
    }
}

//! Calls calc for the fields on every local mesh.
template <typename Calc>
void ForEachLocalMesh(const std::string& caller, MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Calc calc)
{
    CheckSameMesh(caller, DENS_hyd, PRES_hyd);
    for (int n = 0; n < DENS_hyd.LocalMeshNum(); ++n) calc(DENS_hyd.Local(n), PRES_hyd.Local(n));
}

//! z (Np, Ne) on the device. A view, not a branch in the kernels, which stay as they are for the vectorization.
utility::DeviceView<const Real, 2> GetZ(const mesh::LocalMesh3D& lmesh, ZCoord zcoord)
{
    const auto data = lmesh.DeviceData();
    if (zcoord == ZCoord::kHeight) return data.zlev;
    const size_t Np = data.pos_en.extent(0), Ne = data.pos_en.extent(1);
    return {data.pos_en.data() + 2 * Np * Ne, Np, Ne};  // pos_en(:, :, 2)
}

Real CalcExnerSfc(Real PRES_sfc)
{
    const auto c = common::Const();
    return std::pow(PRES_sfc / c.PRE00, c.Rdry / c.CPdry);
}

struct PTAndExner {
    Real PT, exner;
};

//! PRES_hyd and DENS_hyd from the potential temperature and the Exner function that calc_PT_exner(z) returns.
template <typename Calc>
void CalcStateFromPTAndExner(const std::string& caller, LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd,
                             ZCoord zcoord, Calc calc_PT_exner)
{
    nonhydro3d::CheckFields("hydrostatic::" + caller, {&DENS_hyd, &PRES_hyd});
    const mesh::LocalMesh3D& lmesh = DENS_hyd.Mesh();
    const Real Rdry = common::Const().Rdry, PRES00 = common::Const().PRE00;
    const Real CPovR = common::Const().CPdry / Rdry;
    const auto z = GetZ(lmesh, zcoord);
    const auto DENS = DENS_hyd.DeviceVal(), PRES = PRES_hyd.DeviceVal();
    utility::ParallelFor(lmesh.RefElem3D().Np(), lmesh.Ne(), [=](size_t p, size_t ke) {
        const PTAndExner s = calc_PT_exner(z(p, ke));
        PRES(p, ke) = PRES00 * std::pow(s.exner, CPovR);
        DENS(p, ke) = PRES(p, ke) / (Rdry * s.exner * s.PT);
    });
    utility::Fence();
}

}  // namespace

void CalcBasicStateConstT(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real Temp0, Real PRES_sfc,
                          ZCoord zcoord)
{
    nonhydro3d::CheckFields("hydrostatic::CalcBasicStateConstT", {&DENS_hyd, &PRES_hyd});
    const mesh::LocalMesh3D& lmesh = DENS_hyd.Mesh();
    const Real RdryT0 = common::Const().Rdry * Temp0;
    const Real H0 = RdryT0 / common::Const().GRAV;
    const auto z = GetZ(lmesh, zcoord);
    const auto DENS = DENS_hyd.DeviceVal(), PRES = PRES_hyd.DeviceVal();
    utility::ParallelFor(lmesh.RefElem3D().Np(), lmesh.Ne(), [=](size_t p, size_t ke) {
        PRES(p, ke) = PRES_sfc * std::exp(-z(p, ke) / H0);
        DENS(p, ke) = PRES(p, ke) / RdryT0;
    });
    utility::Fence();
}

void CalcBasicStateConstPT(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real PotTemp0, Real PRES_sfc,
                           ZCoord zcoord)
{
    const Real Grav = common::Const().GRAV, CpDry = common::Const().CPdry;
    const Real exner_sfc = CalcExnerSfc(PRES_sfc);
    CalcStateFromPTAndExner("CalcBasicStateConstPT", DENS_hyd, PRES_hyd, zcoord, [=](Real z) -> PTAndExner {
        return {PotTemp0, exner_sfc - Grav / (CpDry * PotTemp0) * z};
    });
}

void CalcBasicStateConstPTLAPS(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real PTLAPS, Real PotTemp0,
                               Real PRES_sfc, ZCoord zcoord)
{
    if (PTLAPS == 0.0) return CalcBasicStateConstPT(DENS_hyd, PRES_hyd, PotTemp0, PRES_sfc, zcoord);
    const Real Grav = common::Const().GRAV, CpDry = common::Const().CPdry;
    const Real exner_sfc = CalcExnerSfc(PRES_sfc);
    CalcStateFromPTAndExner("CalcBasicStateConstPTLAPS", DENS_hyd, PRES_hyd, zcoord, [=](Real z) -> PTAndExner {
        return {PotTemp0 + PTLAPS * z,
                exner_sfc - Grav / (CpDry * PTLAPS) * std::log(1.0 + PTLAPS / PotTemp0 * z)};
    });
}

void CalcBasicStateConstBVFreq(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real BruntVaisalaFreq,
                               Real PotTemp0, Real PRES_sfc, ZCoord zcoord)
{
    const Real Grav = common::Const().GRAV, CpDry = common::Const().CPdry;
    const Real exner_sfc = CalcExnerSfc(PRES_sfc);
    const Real N2 = BruntVaisalaFreq * BruntVaisalaFreq;
    CalcStateFromPTAndExner("CalcBasicStateConstBVFreq", DENS_hyd, PRES_hyd, zcoord, [=](Real z) -> PTAndExner {
        const Real PT = PotTemp0 * std::exp(N2 / Grav * z);
        return {PT, exner_sfc + Grav * Grav / (CpDry * N2) * (1.0 / PT - 1.0 / PotTemp0)};
    });
}

// The same on every local mesh

void CalcBasicStateConstT(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real Temp0, Real PRES_sfc, ZCoord zcoord)
{
    ForEachLocalMesh("CalcBasicStateConstT", DENS_hyd, PRES_hyd, [&](auto& DENS_lc, auto& PRES_lc) {
        CalcBasicStateConstT(DENS_lc, PRES_lc, Temp0, PRES_sfc, zcoord);
    });
}

void CalcBasicStateConstPT(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real PotTemp0, Real PRES_sfc, ZCoord zcoord)
{
    ForEachLocalMesh("CalcBasicStateConstPT", DENS_hyd, PRES_hyd, [&](auto& DENS_lc, auto& PRES_lc) {
        CalcBasicStateConstPT(DENS_lc, PRES_lc, PotTemp0, PRES_sfc, zcoord);
    });
}

void CalcBasicStateConstPTLAPS(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real PTLAPS, Real PotTemp0,
                               Real PRES_sfc, ZCoord zcoord)
{
    ForEachLocalMesh("CalcBasicStateConstPTLAPS", DENS_hyd, PRES_hyd, [&](auto& DENS_lc, auto& PRES_lc) {
        CalcBasicStateConstPTLAPS(DENS_lc, PRES_lc, PTLAPS, PotTemp0, PRES_sfc, zcoord);
    });
}

void CalcBasicStateConstBVFreq(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real BruntVaisalaFreq, Real PotTemp0,
                               Real PRES_sfc, ZCoord zcoord)
{
    ForEachLocalMesh("CalcBasicStateConstBVFreq", DENS_hyd, PRES_hyd, [&](auto& DENS_lc, auto& PRES_lc) {
        CalcBasicStateConstBVFreq(DENS_lc, PRES_lc, BruntVaisalaFreq, PotTemp0, PRES_sfc, zcoord);
    });
}

// ---------------------------------------------------------------------------
// The density in the discrete hydrostatic balance
// ---------------------------------------------------------------------------

namespace {

//! The matrices for a vertical line of nodes in an element, the same for all the lines.
struct VerticalOperator {
    explicit VerticalOperator(const element::ElementBase3D& elem);

    int Nv;                          //!< the number of the nodes, Nnode_v
    std::vector<Real> Dz;            //!< (Nv, Nv): the derivative
    std::vector<Real> Lift;          //!< (Nv): the lifting of the bottom face
    std::vector<Real> IntrpVPOrdM1;  //!< (Nv, Nv): removes the highest vertical mode
};
VerticalOperator::VerticalOperator(const element::ElementBase3D& elem)
    : Nv(elem.Nnode_v()), Dz(Nv * Nv), Lift(Nv), IntrpVPOrdM1(Nv * Nv, 0.0)
{
    const auto Colmask = elem.Colmask();
    const int fp_btm = elem.Nfp_h() * elem.Nfaces_h();  // the first node of the bottom face
    for (int k1 = 0; k1 < Nv; ++k1) {
        const int p1 = Colmask(k1, 0);
        Lift[k1] = elem.Lift()(p1, fp_btm);
        for (int k2 = 0; k2 < Nv; ++k2) {
            const int p2 = Colmask(k2, 0);
            Dz[k1 + Nv * k2] = elem.Dx3()(p1, p2);
            for (int l = 0; l < elem.Np() - elem.Nfp_v(); ++l) {
                IntrpVPOrdM1[k1 + Nv * k2] += elem.V()(p1, l) * elem.InvV()(l, p2);
            }
        }
    }
}

//! A vertical line of nodes in an element: the given values, and the solution DENS. (Nv) each.
struct VerticalLine {
    explicit VerticalLine(int Nv)
        : DENS(Nv), PT(Nv), Rtot(Nv), CPtot_ov_CVtot(Nv), E33(Nv), Lift_btm(Nv), PRES00(common::Const().PRE00)
    {
    }
    Real CalcPRES(int k) const
    {
        return PRES00 * std::pow(Rtot[k] / PRES00 * DENS[k] * PT[k], CPtot_ov_CVtot[k]);
    }

    std::vector<Real> DENS;
    std::vector<Real> PT, Rtot, CPtot_ov_CVtot;
    std::vector<Real> E33;       //!< Escale / GsqrtV, for the derivative
    std::vector<Real> Lift_btm;  //!< Lift * Fscale * nz / GsqrtV, for the flux at the bottom face
    Real PRES_below = 0.0;       //!< the pressure on the lower side of the bottom face
    Real PRES00;
};

//! Solves dPRES/dz = - g I(DENS) for line.DENS, whose value at the input is the first guess, with Newton's method.
class HydrostaticLineSolver {
public:
    explicit HydrostaticLineSolver(const element::ElementBase3D& elem)
        : op_(elem), PRES_(op_.Nv), b_(op_.Nv), A_(op_.Nv * op_.Nv)
    {
    }
    int Nv() const { return op_.Nv; }
    Real Lift(int k) const { return op_.Lift[k]; }

    void Solve(VerticalLine& line)
    {
        constexpr int kItrMax = 20;
        Real change = 1.0;
        for (int itr = 0; itr < kItrMax && change > 1e-13; ++itr) {
            SetNewtonSystem(line);
            const utility::HostView<Real, 1> b(b_.data(), op_.Nv);
            common::linalgebra::SolveLinEq(utility::HostView<const Real, 2>(A_.data(), op_.Nv, op_.Nv), b, b);
            change = 0.0;
            for (int k = 0; k < op_.Nv; ++k) {
                change = std::max(change, std::abs(b_[k] / line.DENS[k]));
                line.DENS[k] += b_[k];
            }
        }
        if (!(change <= 1e-10)) {
            throw std::runtime_error("hydrostatic::BuildRhoXYZ: the iteration did not converge");
        }
    }

private:
    //! A_ = d(residual)/dDENS, b_ = - residual
    void SetNewtonSystem(const VerticalLine& line)
    {
        const int Nv = op_.Nv;
        const Real Grav = common::Const().GRAV;
        for (int k = 0; k < Nv; ++k) PRES_[k] = line.CalcPRES(k);
        for (int k1 = 0; k1 < Nv; ++k1) {
            const Real E33 = line.E33[k1], Lift_btm = line.Lift_btm[k1];
            b_[k1] = -Lift_btm * (line.PRES_below - PRES_[0]);
            for (int k2 = 0; k2 < Nv; ++k2) {
                const Real Dz = op_.Dz[k1 + Nv * k2], IntrpVPOrdM1 = op_.IntrpVPOrdM1[k1 + Nv * k2];
                const Real dPRES_dDENS = line.CPtot_ov_CVtot[k2] * PRES_[k2] / line.DENS[k2];
                b_[k1] -= E33 * Dz * PRES_[k2] + Grav * IntrpVPOrdM1 * line.DENS[k2];
                A_[k1 + Nv * k2] = (E33 * Dz - (k2 == 0 ? Lift_btm : 0.0)) * dPRES_dDENS + Grav * IntrpVPOrdM1;
            }
        }
    }

    VerticalOperator op_;
    std::vector<Real> PRES_, b_, A_;  //!< (Nv), (Nv), (Nv, Nv)
};

//! BuildRhoXYZ of the dry air (Rtot and CPtot_ov_CVtot are nullptr) or the moist air.
void BuildRho(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
              const LocalMeshField3D& PT, const LocalMeshField3D* Rtot, const LocalMeshField3D* CPtot_ov_CVtot,
              const LocalMeshField2D* SFC_PRES)
{
    nonhydro3d::CheckFields("hydrostatic::BuildRhoXYZ", {&DDENS, &DENS_hyd, &PRES_hyd, &PT});
    if (Rtot) nonhydro3d::CheckFields("hydrostatic::BuildRhoXYZ", {&DDENS, Rtot, CPtot_ov_CVtot});
    if (SFC_PRES && (&SFC_PRES->Mesh() != DDENS.Mesh().LcMesh2D() ||
                     SFC_PRES->DataType() != data::LocalMeshFieldType::kNodesVal)) {
        throw std::invalid_argument("hydrostatic::BuildRhoXYZ: SFC_PRES must be a kNodesVal field on the 2D mesh");
    }

    const mesh::LocalMesh3D& lmesh = DDENS.Mesh();
    const element::ElementBase3D& elem = lmesh.RefElem3D();
    const int fp_btm = elem.Nfp_h() * elem.Nfaces_h();  // the first node of the bottom face
    const auto Colmask = elem.Colmask();
    const Real Rdry = common::Const().Rdry, CPdry_ov_CVdry = common::Const().CPdry / common::Const().CVdry;

    HydrostaticLineSolver solver(elem);
    const int Nv = solver.Nv();
    VerticalLine line(Nv);
    for (int ke2D = 0; ke2D < lmesh.Ne2D(); ++ke2D) {
        for (int p2D = 0; p2D < elem.Nfp_v(); ++p2D) {
            // From the bottom: an element depends only on that below it.
            line.PRES_below = SFC_PRES ? SFC_PRES->val()(p2D, ke2D) : PRES_hyd.val()(Colmask(0, p2D), ke2D);
            for (int ke_z = 0; ke_z < lmesh.NeZ(); ++ke_z) {
                const int ke = ke2D + ke_z * lmesh.Ne2D();
                const Real Fscale = lmesh.Fscale()(fp_btm + p2D, ke), nz = lmesh.normal_fn()(fp_btm + p2D, ke, 2);
                for (int k = 0; k < Nv; ++k) {
                    const int p = Colmask(k, p2D);
                    const Real RGsqrtV = lmesh.GsqrtH()(elem.IndexH2Dto3D()(p), ke2D) / lmesh.Gsqrt()(p, ke);
                    line.DENS[k] = DENS_hyd.val()(p, ke);
                    line.PT[k] = PT.val()(p, ke);
                    line.Rtot[k] = Rtot ? Rtot->val()(p, ke) : Rdry;
                    line.CPtot_ov_CVtot[k] = CPtot_ov_CVtot ? CPtot_ov_CVtot->val()(p, ke) : CPdry_ov_CVdry;
                    line.E33[k] = lmesh.Escale()(p, ke, 2, 2) * RGsqrtV;
                    line.Lift_btm[k] = solver.Lift(k) * Fscale * nz * RGsqrtV;
                }

                solver.Solve(line);

                for (int k = 0; k < Nv; ++k) {
                    const int p = Colmask(k, p2D);
                    DDENS.val()(p, ke) = line.DENS[k] - DENS_hyd.val()(p, ke);
                }
                line.PRES_below = line.CalcPRES(Nv - 1);
            }
        }
    }
}

}  // namespace

void BuildRhoXYZ(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& PT, const LocalMeshField2D* SFC_PRES)
{
    BuildRho(DDENS, DENS_hyd, PRES_hyd, PT, nullptr, nullptr, SFC_PRES);
}

void BuildRhoXYZ(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& PT, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot_ov_CVtot,
                 const LocalMeshField2D* SFC_PRES)
{
    BuildRho(DDENS, DENS_hyd, PRES_hyd, PT, &Rtot, &CPtot_ov_CVtot, SFC_PRES);
}

void BuildRhoXYZ(MeshField3D& DDENS, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd, const MeshField3D& PT,
                 const MeshField2D* SFC_PRES)
{
    for (const MeshField3D* f : {&DENS_hyd, &PRES_hyd, &PT}) CheckSameMesh("BuildRhoXYZ", DDENS, *f);
    for (int n = 0; n < DDENS.LocalMeshNum(); ++n) {
        BuildRhoXYZ(DDENS.Local(n), DENS_hyd.Local(n), PRES_hyd.Local(n), PT.Local(n),
                    SFC_PRES ? &SFC_PRES->Local(n) : nullptr);
    }
}

void BuildRhoXYZ(MeshField3D& DDENS, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd, const MeshField3D& PT,
                 const MeshField3D& Rtot, const MeshField3D& CPtot_ov_CVtot, const MeshField2D* SFC_PRES)
{
    for (const MeshField3D* f : {&DENS_hyd, &PRES_hyd, &PT, &Rtot, &CPtot_ov_CVtot}) {
        CheckSameMesh("BuildRhoXYZ", DDENS, *f);
    }
    for (int n = 0; n < DDENS.LocalMeshNum(); ++n) {
        BuildRhoXYZ(DDENS.Local(n), DENS_hyd.Local(n), PRES_hyd.Local(n), PT.Local(n), Rtot.Local(n),
                    CPtot_ov_CVtot.Local(n), SFC_PRES ? &SFC_PRES->Local(n) : nullptr);
    }
}

}  // namespace hydrostatic
}  // namespace fluid_dyn_solver
}  // namespace FElib
