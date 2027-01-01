/*
 * @par Description
 * The arguments and the common parts of the tendencies of the nonhydrostatic 3D dynamical
 * cores (DGM) whose thermodynamic variable is DRHOT. There is no corresponding Fortran module;
 * only CheckFaceNormal is ported, from scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux.F90
 * (check_facenormal; it throws std::runtime_error instead of PRC_abort).
 *
 *  - The arguments of CalTend: PrgFields, HydroFields, PhyTendFields and TendInput (input),
 *    and TendViews (output). They replace the long argument lists of the Fortran cal_tend.
 *  - The arrays read by the kernels, with the Fortran names: TendInputViews and NumFluxInput.
 *  - The checks of the mesh and of the arguments, and the preparation of the work arrays.
 *
 * The formulas are not here: they differ between the regional and the global cores.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <initializer_list>
#include <string>
#include <type_traits>

#include "data/scale_localmeshfield_base.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using data::LocalMeshField2D;
using data::LocalMeshField3D;
using Real = double;

// ---------------------------------------------------------------------------
// Arguments of CalTend. The fields are kNodesVal fields on one local mesh.
// ---------------------------------------------------------------------------

//! The prognostic variables.
struct PrgFields {
    const LocalMeshField3D &DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT;
};

//! The hydrostatic state.
struct HydroFields {
    const LocalMeshField3D &DENS_hyd, &PRES_hyd, &THERM_hyd;
};

//! The tendencies of the physical processes.
struct PhyTendFields {
    const LocalMeshField3D &DENS_tp, &MOMX_tp, &MOMY_tp, &MOMZ_tp, &RHOT_tp;
    const LocalMeshField3D& RHOH_p;  //!< heating rate
};

//! The input of CalTend.
struct TendInput {
    PrgFields prg;
    HydroFields hyd;
    const LocalMeshField3D& DPRES;               //!< pressure, deviation from PRES_hyd
    const LocalMeshField3D &DPhydDx, &DPhydDy;   //!< horizontal gradient of the hydrostatic pressure
    const LocalMeshField3D &Rtot, &CPtot;
    const LocalMeshField2D& CORIOLIS;            //!< on the 2D local mesh, LcMesh2D()
    PhyTendFields phytend;
};

//! The output of CalTend: (Np, n) device views with n >= Ne, e.g. the tendency buffers of
//! TimeIntRK. Only the interior elements [0, Ne) are written.
struct TendViews {
    utility::DeviceView<Real, 2> DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt;
};

// ---------------------------------------------------------------------------
// Arrays read by the kernels (capture them by value)
// ---------------------------------------------------------------------------

using ConstView2D = utility::DeviceView<const Real, 2>;

//! The arrays of TendInput and of the metric, read by the fluxes and tendencies at a node.
struct TendInputViews {
    // (Np, NeA)
    ConstView2D DDENS, MOMX, MOMY, MOMZ, DRHOT;
    ConstView2D DENS_hyd, PRES_hyd, THERM_hyd;
    ConstView2D DPRES, DPhydDx, DPhydDy, Rtot, CPtot;
    ConstView2D DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p;
    ConstView2D Gsqrt, G13, G23;
    // (Np2D, Ne2D) and (Np2D, Ne2DA)
    ConstView2D GsqrtH, CORIOLIS;
    utility::DeviceView<const int, 1> EMap3Dto2D;  //!< (Ne)
};
TendInputViews GetTendInputViews(const TendInput& input);

//! The arrays read by the numerical flux, (Np, NeA) each. They are read as 1D arrays with the
//! indices of VMapM and VMapP.
struct NumFluxInput {
    const Real *DDENS, *MOMX, *MOMY, *MOMZ, *DRHOT, *DPRES;
    const Real *DENS_hyd, *PRES_hyd, *THERM_hyd;
    const Real *Gsqrt, *G13, *G23;
};
NumFluxInput GetNumFluxInput(const PrgFields& prg, const HydroFields& hyd, const LocalMeshField3D& DPRES);

//! The metric factors for element::FusedDiv.
element::DivMetric GetDivMetric(const mesh::LocalMesh3DData<utility::DeviceSpace>& lmesh);

// ---------------------------------------------------------------------------
// Check of the mesh, at the setup
// ---------------------------------------------------------------------------

//! Checks that the normal vectors of the face nodes are (nx, ny, 0) on the lateral
//! faces and (0, 0, nz) on the top and bottom faces, up to 1e-10 relative to the
//! largest component (Fortran atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_check_facenormal;
//! the assumption of the numerical flux, which removes the zero terms).
//! @throws std::runtime_error if a component that should be zero is larger.
void CheckFaceNormal(const mesh::LocalMesh3D& lmesh);
void CheckFaceNormal(const mesh::MeshBase3D& mesh);

// ---------------------------------------------------------------------------
// Checks of the arguments. caller is the name of the function in the messages.
// ---------------------------------------------------------------------------

//! @throws std::invalid_argument unless the fields are kNodesVal fields on the same local mesh.
void CheckFields(const std::string& caller, std::initializer_list<const LocalMeshField3D*> fields);

//! @throws std::invalid_argument unless the views of dt are (Np, n >= Ne).
void CheckTendViews(const std::string& caller, const TendViews& dt, std::size_t Np, std::size_t Ne);

//! Checks the arguments of CalTend. The functions called by CalTend do not check them again.
//! @param Np,NfpTot the numbers of nodes and face nodes in the element operator
//! @throws std::invalid_argument if the 3D fields are not kNodesVal fields on the same local mesh,
//!         CORIOLIS is not a kNodesVal field on its 2D local mesh, a view of dt is not (Np, n >= Ne),
//!         or Np or NfpTot differs from that of the element.
void CheckTendArgs(const std::string& caller, const TendViews& dt, const TendInput& input, std::size_t Np,
                   std::size_t NfpTot);

// ---------------------------------------------------------------------------
// Work arrays
// ---------------------------------------------------------------------------

//! A device view (n...) of a work array. The array is made larger if necessary; its values are not kept.
template <int Rank, typename... N>
utility::DeviceView<Real, Rank> ReserveView(utility::DualArray<Real>& array, N... n)
{
    const std::size_t size = (static_cast<std::size_t>(n) * ...);
    if (array.size() < size) array = utility::DualArray<Real>(size);
    return utility::DeviceView<Real, Rank>(array.DeviceData(), n...);
}

//! DDENS after VFilterPM1, which removes its highest vertical mode, for the buoyancy.
//!
//! Usually it is calculated at each node, in the kernel. Only with the general operator (a dense
//! matrix) on the CPU, it is calculated for all elements in the constructor: this is much faster.
template <typename ElemOp>
class FilteredDDENS {
public:
    FilteredDDENS() = default;  //!< not usable in a kernel; for HEVI, whose explicit part has no buoyancy
    //! @param op the device operator of ElemOp
    //! @param work a work array, used only if kUseArray
    template <typename DeviceOp>
    FilteredDDENS(const DeviceOp& op, ConstView2D DDENS, std::size_t Ne, utility::DualArray<Real>& work)
        : DDENS_(DDENS)
    {
        if constexpr (kUseArray) {
            const std::size_t Np = op.Np();
            const auto drho = ReserveView<2>(work, Np, Ne);
            element::ApplyVFilterPM1(op, ConstView2D(DDENS.data(), Np, Ne), drho);
            drho_ = drho;
        }
    }

    //! The value at a node, in a kernel. op is the operator that FusedDiv gives to the lambda.
    template <typename Op>
    Real operator()(const Op& op, const element::NodeIndex& node) const
    {
        if constexpr (kUseArray) {
            return drho_(node.n, node.ke);
        } else {
            const Real* DDENS_e = &DDENS_(0, node.ke);
            const std::size_t i = node.ij % op.nh, j = node.ij / op.nh;
            return op.VFilterPM1([&](std::size_t p) { return DDENS_e[p]; }, i, j, node.k);
        }
    }

private:
    static constexpr bool kUseArray =
        !utility::kHasDevice && std::is_same_v<ElemOp, element::ElementOperationGeneral>;
    ConstView2D DDENS_;
    ConstView2D drho_;  //!< (Np, Ne), if kUseArray
};

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
