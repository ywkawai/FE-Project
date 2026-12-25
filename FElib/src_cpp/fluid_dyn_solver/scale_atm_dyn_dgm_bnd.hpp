/*
 * @par Description
 * Boundary conditions of the atmospheric dynamical cores (DGM): the values in
 * the halo at the domain boundaries, from which the numerical fluxes are
 * evaluated. Ported from FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_bnd.F90
 * (AtmDynBnd: Init, SetBCInfo, ApplyBC_PROGVARS_lc, ApplyBC_numdiff_odd/even_lc,
 * ApplyBC_Grad_TBVARS_lc, ApplyBC_Grad_TBStress_lc, Inquire_bound_flag, Final).
 *
 * The boundaries of a box domain are numbered 0-based as in Fortran (minus 1):
 * kDomBndSouth = 0, East = 1, North = 2, West = 3, Bottom = 4, Top = 5. A
 * boundary of a local mesh gets the boundary condition when it is a boundary of
 * the domain (the neighbor of the tile across the face is the tile itself, at
 * the same face; not periodic).
 *
 * Data: ApplyBCPrgVars reads and writes the device arrays of the fields with a
 * kernel over the face nodes with a velocity boundary condition (SLIP or
 * NOSLIP), and returns after it completes.
 *
 * Differences from the Fortran version:
 *  - The boundary conditions are given by AtmDynBndParams instead of the
 *    namelist PARAM_ATMOS_DYN_BND (read by the model framework later); names
 *    are converted with mesh::BndTypeNameToID (std::invalid_argument for an
 *    unknown name; Fortran PRC_abort).
 *  - The constructor does Init and SetBCInfo.
 *  - ApplyBCPrgVars takes MOMX, MOMY, MOMZ only (the Fortran version also
 *    receives DDENS, THERM, DENS_hyd, PRES_hyd, which it does not use) and the
 *    metrics from the local mesh of the fields (the driver passes those of the
 *    local mesh in Fortran).
 *  - ApplyBCNumdiffEven/Odd (Fortran ApplyBC_numdiff_even/odd_lc) visit only the
 *    face nodes with the condition that changes the values, from the lists made by
 *    the constructor; the flags is_bound are given separately (InquireBoundFlag for
 *    the even one, InquireNumdiffOddFlag for the odd one).
 *  - ApplyBCGradTbVars and ApplyBCGradTbStress (turbulence) also visit only the face nodes with
 *    a condition; PRES_hyd, which the Fortran version does not use, is not an argument.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <initializer_list>
#include <string>
#include <vector>

#include "data/scale_localmeshfield_base.hpp"
#include "mesh/scale_mesh_base3d.hpp"
#include "mesh/scale_mesh_bndinfo.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using data::LocalMeshField3D;
using Real = double;

constexpr int kDomBndSouth = 0;
constexpr int kDomBndEast = 1;
constexpr int kDomBndNorth = 2;
constexpr int kDomBndWest = 3;
constexpr int kDomBndBtm = 4;
constexpr int kDomBndTop = 5;
constexpr int kDomBndNum = 6;

//! The boundary conditions of the six boundaries (index kDomBnd*), as the
//! variables of the namelist PARAM_ATMOS_DYN_BND. Defaults: NONSPEC, UNDEF8.
struct AtmDynBndParams {
    std::array<std::string, kDomBndNum> vel_bc;      //< velocity: SLIP, NOSLIP, ...
    std::array<std::string, kDomBndNum> thermal_bc;  //< thermal: ADIABATIC, FIXVAL, ...
    std::array<Real, kDomBndNum> thermal_fixval;
    AtmDynBndParams();
};

class AtmDynBnd {
public:
    //! Fortran Init and SetBCInfo: the boundary types of the boundary nodes of the
    //! local meshes of mesh, and the lists of the face nodes with a velocity
    //! boundary condition. mesh must outlive this object.
    //! @throws std::invalid_argument for an unknown boundary type name.
    AtmDynBnd(const AtmDynBndParams& params, const mesh::MeshBase3D& mesh);

    //! Velocity and thermal boundary information of local mesh lcdomID.
    const mesh::MeshBndInfo& VelBC(int lcdomID) const { return vel_bc_list_.at(static_cast<std::size_t>(lcdomID)); }
    const mesh::MeshBndInfo& ThermalBC(int lcdomID) const
    {
        return thermal_bc_list_.at(static_cast<std::size_t>(lcdomID));
    }
    int VelBCID(int b) const { return vel_bc_ids_.at(static_cast<std::size_t>(b)); }
    int ThermalBCID(int b) const { return thermal_bc_ids_.at(static_cast<std::size_t>(b)); }

    //! Sets the momentum in the halo at the face nodes with a velocity boundary
    //! condition (Fortran ApplyBC_PROGVARS_lc): SLIP reflects the momentum normal to
    //! the boundary (with the metrics of the general vertical coordinate), NOSLIP
    //! reverses it. The fields are on local mesh lcdomID of the mesh.
    //! @throws std::invalid_argument if the fields are not kNodesVal fields on that local mesh.
    void ApplyBCPrgVars(int lcdomID, LocalMeshField3D& MOMX, LocalMeshField3D& MOMY, LocalMeshField3D& MOMZ) const;

    //! Whether each face node (NfpTot * Ne, fp fastest) of local mesh lcdomID is on a
    //! boundary with a SLIP or NOSLIP condition (Fortran Inquire_bound_flag).
    std::vector<bool> InquireBoundFlag(int lcdomID) const;

    //! Numerical diffusion: sets the halo at the walls of a quantity that is even in the
    //! number of differentiations (the variable itself or its Laplacians; Fortran
    //! ApplyBC_numdiff_even_lc). var_id is nonhydro3d::kPrgVar*: for MOMX, MOMY and MOMZ,
    //! SLIP reflects the component if it is normal to the wall, and NOSLIP reverses it; the
    //! other variables are not changed.
    //! @throws std::invalid_argument if a field is not a kNodesVal field on that local mesh (also below).
    void ApplyBCNumdiffEven(int lcdomID, LocalMeshField3D& var, int var_id) const;
    //! The same for the gradient (Gx, Gy, Gz) of such a quantity (Fortran
    //! ApplyBC_numdiff_odd_lc): with SLIP (MOMX, MOMY, MOMZ; the derivatives in the directions
    //! other than that of the momentum) or ADIABATIC (the scalars), the normal component is
    //! reversed.
    void ApplyBCNumdiffOdd(int lcdomID, LocalMeshField3D& Gx, LocalMeshField3D& Gy, LocalMeshField3D& Gz,
                           int var_id) const;
    //! Copies the interior values of var to the halo at the walls with a SLIP or NOSLIP
    //! condition (Fortran set_wall_val_even of the numerical diffusion).
    void CopyToWallHalo(int lcdomID, LocalMeshField3D& var) const;
    //! Whether each face node (NfpTot * Ne) is on a boundary with a SLIP or an ADIABATIC
    //! condition (Fortran is_bound of ApplyBC_numdiff_odd_lc).
    std::vector<bool> InquireNumdiffOddFlag(int lcdomID) const;

    //! Turbulence: sets the halo at the walls before the gradients are calculated (Fortran
    //! ApplyBC_Grad_TBVARS_lc): the momentum as ApplyBCPrgVars and, with the thermal condition FIXVAL,
    //! PT and DDENS, such that the mean of the temperatures on both sides is the given value.
    //! PRES, Rtot, CPtot and DENS_hyd are read in the interior only.
    //! @throws std::invalid_argument if a field is not a kNodesVal field on that local mesh (also below).
    void ApplyBCGradTbVars(int lcdomID, LocalMeshField3D& DDENS, LocalMeshField3D& MOMX, LocalMeshField3D& MOMY,
                           LocalMeshField3D& MOMZ, LocalMeshField3D& PT, const LocalMeshField3D& PRES,
                           const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& Rtot,
                           const LocalMeshField3D& CPtot) const;
    //! Turbulence: sets the halo of the stress tensor T (T11, T12, T13, T21, ..., T33) with SLIP (the
    //! tangential stress on the wall is reversed) and of the diffusive heat flux DF with ADIABATIC (the
    //! normal component is reversed); Fortran ApplyBC_Grad_TBStress_lc. Without these conditions, the
    //! values of the halo exchange, which are those of the inner side at the walls, are kept.
    //! As in Fortran, the metric terms G13 and G23 are not included in the normal component of T3j.
    void ApplyBCGradTbStress(int lcdomID, const std::array<LocalMeshField3D*, 9>& T,
                             const std::array<LocalMeshField3D*, 3>& DF) const;

private:
    void CheckFields(const char* who, int lcdomID, std::initializer_list<const LocalMeshField3D*> fields) const;

    const mesh::MeshBase3D* mesh_ = nullptr;
    std::array<int, kDomBndNum> vel_bc_ids_{}, thermal_bc_ids_{};
    std::array<Real, kDomBndNum> thermal_fixval_{};
    std::vector<mesh::MeshBndInfo> vel_bc_list_, thermal_bc_list_;
};

}  // namespace fluid_dyn_solver
}  // namespace FElib
