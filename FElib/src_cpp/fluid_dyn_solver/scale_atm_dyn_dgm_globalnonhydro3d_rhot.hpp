/*
 * @par Description
 * HEVE and HEVI tendencies of the global nonhydrostatic 3D dynamical core on the
 * cubed sphere, with the mass-weighted potential temperature (DRHOT) as the
 * thermodynamic variable (DGM; shallow atmosphere).
 * Ported from the following files in FElib/src/fluid_dyn_solver:
 *  - scale_atm_dyn_dgm_globalnonhydro3d_rhot_heve.F90 (Init, cal_tend_shallow_atm);
 *  - scale_atm_dyn_dgm_globalnonhydro3d_rhot_hevi.F90 (Init, cal_tend, cal_vi);
 *  - scale_atm_dyn_dgm_nonhydro3d_rhot_{heve,hevi}_numflux.F90 (numflux_get_generalhvc).
 *
 * The horizontal coordinates are the central angles (alpha, beta) of the equiangular
 * gnomonic projection, and MOMX and MOMY are the contravariant components of the
 * momentum. In addition to the terms of the regional schemes (RhotHeve, RhotHevi):
 *  - the horizontal pressure gradient is multiplied by the metric tensor G^ij;
 *  - the tendencies of MOMX and MOMY have the metric terms of the cubed sphere and the
 *    Coriolis force, with X = tan(alpha), Y = tan(beta) and d2 = 1 + X^2 + Y^2:
 *      MOMX: - 2/d2 Y ( X Y u - (1 + Y^2) v ) MOMX + f' ( - X Y MOMX + (1 + Y^2) MOMY )
 *      MOMY: - 2/d2 X ( - (1 + X^2) u + X Y v ) MOMY + f' ( - (1 + X^2) MOMX + X Y MOMY )
 *    where f' = 2 OHM / d2 times Y on the panels 0-3, 1 on the panel 4 (north) and -1 on
 *    the panel 5 (south).
 *
 * HEVE and HEVI share one kernel, because they differ only in the terms of the vertical
 * direction. The implicit part of HEVI is that of RhotHevi::CalVi.
 *
 * Data: as RhotHeve and RhotHevi. In the halos across the panels, MOMX and MOMY must be
 * those of the coordinate of the own panel (MeshFieldCommCubedSphereDom3D with vectors).
 *
 * Differences from the Fortran version:
 *  - Shallow atmosphere only (gam = 1, as in MeshCubedSphereDom3D): the factors of gam are
 *    left out. Not ported: cal_tend_deep_atm, cal_tend*_asis, cal_vi_asis and the GPU
 *    variants (the same kernel runs on the device).
 *  - X, Y and the factors made of them are computed once in the constructor.
 *  - The others are as in RhotHeve and RhotHevi.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_hevi.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

//! The numerical flux as CalcDelFlux, with the general horizontal and vertical coordinates (Fortran
//! numflux_get_generalhvc of HEVE, or of HEVI if kHevi: only the explicit part). Defined for both
//! values of kHevi. The arguments are not checked.
template <bool kHevi>
void CalcDelFluxGlobal(utility::DeviceView<Real, 3> del_flux, const PrgFields& prg, const HydroFields& hyd,
                       const LocalMeshField3D& DPRES);

//! The tendencies of HEVE (kHevi = false), or the explicit ones of HEVI (kHevi = true).
//! Use GlobalRhotHeve or GlobalRhotHevi.
template <bool kHevi>
class GlobalRhotTend {
public:
    //! @throws std::runtime_error if a face normal is not as assumed (CheckFaceNormal).
    explicit GlobalRhotTend(const mesh::MeshCubedSphereDom3D& mesh);

    //! The tendencies (Fortran atm_dyn_dgm_globalnonhydro3d_rhot_heve_cal_tend_shallow_atm or
    //! ..._hevi_cal_tend). See RhotHeve::CalTend. The values of input.CORIOLIS are not used, as in
    //! Fortran (the Coriolis force is calculated from OHM).
    //! @throws std::invalid_argument see CheckTendArgs; or if the fields are not on the mesh of
    //!         the constructor.
    template <typename ElemOp>
    void CalTend(const TendViews& dt, const TendInput& input, const ElemOp& elem_op);

private:
    const mesh::MeshCubedSphereDom3D* mesh_;
    //! (Np2D, Ne2D, 4) of each local mesh: X, Y, 2 / d2, and f' / OHM.
    std::vector<utility::DualArray<Real>> panel_coef_;

    utility::DualArray<Real> del_flux_;
    utility::DualArray<Real> flux_work_;  //< used only on the GPU
    utility::DualArray<Real> drho_;       //< for FilteredDDENS
};

extern template class GlobalRhotTend<false>;
extern template class GlobalRhotTend<true>;

//! The global RHOT HEVE scheme.
using GlobalRhotHeve = GlobalRhotTend<false>;

//! The global RHOT HEVI scheme.
class GlobalRhotHevi : public GlobalRhotTend<true> {
public:
    //! See RhotHevi::RhotHevi.
    explicit GlobalRhotHevi(const mesh::MeshCubedSphereDom3D& mesh, bool reuse_lu = true)
        : GlobalRhotTend<true>(mesh), implicit_(mesh, reuse_lu)
    {
    }

    //! The implicit part (Fortran atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi): use its CalVi
    //! and Release (its CalTend is that of the regional scheme).
    RhotHevi& Implicit() noexcept { return implicit_; }

private:
    RhotHevi implicit_;
};

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
