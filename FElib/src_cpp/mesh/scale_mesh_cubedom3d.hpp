/*
 * @par Description
 * A 3D box domain. Ported from FElib/src/mesh/scale_mesh_cubedom3d.F90;
 * the constructor does both the Fortran Init and Generate.
 *
 * The mesh owns the reference element and the mesh of its horizontal plane
 * (a QuadrilateralElement of order PolyOrder_h and a MeshRectDom2D with the
 * same tiles); local mesh n of the 3D mesh points to local mesh n of the 2D mesh.
 *
 * Differences from Fortran (see mesh/PORTING_STATUS.md):
 *  - The domain is split only horizontally (NprcZ = 1, as in Fortran), and
 *    NprcX * NprcY must equal the number of tiles (nprocs * NLocalMeshPerPrc);
 *    NeGX, NeGY must be divisible by NprcX, NprcY (not checked in Fortran).
 *  - rcdomIJK2LCMeshID (and the 2D rcdomIJ2LCMeshID; used only by the file
 *    I/O) is not kept by the mesh: file/scale_file_history_meshfield arranges
 *    the local meshes from their tiles.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "scale_mesh_base3d.hpp"
#include "scale_mesh_rectdom2d.hpp"

namespace FElib {
namespace mesh {

class MeshCubeDom3D final : public MeshBase3D {
public:
    //! Generates the mesh of [dom_xmin, dom_xmax] x [dom_ymin, dom_ymax] x
    //! [dom_zmin, dom_zmax] with NeGX x NeGY x NeGZ elements, split into
    //! NprcX x NprcY tiles (tile t = i + j*NprcX; tile t is local mesh
    //! t % NLocalMeshPerPrc of process t / NLocalMeshPerPrc), and builds the
    //! local meshes of process myrank and the 2D mesh of the horizontal plane.
    //! @param isPeriodicX, isPeriodicY, isPeriodicZ periodicity of the global tile placement.
    //! @param refElem reference element (hexahedral); must outlive the mesh.
    //! @param NprcX, NprcY numbers of tiles in the x and y directions.
    //! @param FZ (NeGZ+1) z of the element boundaries (strictly increasing);
    //!        empty: uniform in [dom_zmin, dom_zmax].
    //! @throws std::invalid_argument on an invalid argument (see the description and MeshBase).
    MeshCubeDom3D(int NeGX, int NeGY, int NeGZ, Real dom_xmin, Real dom_xmax, Real dom_ymin, Real dom_ymax,
                  Real dom_zmin, Real dom_zmax, bool isPeriodicX, bool isPeriodicY, bool isPeriodicZ,
                  const element::ElementBase3D& refElem, int NLocalMeshPerPrc, int NprcX, int NprcY, int nprocs,
                  int myrank, const std::vector<Real>& FZ = {});

    const MeshBase2D& Mesh2D() const noexcept override { return mesh2D_; }
    const MeshRectDom2D& MeshRect2D() const noexcept { return mesh2D_; }
    //! Reference element of the 2D mesh (Fortran refElem2D).
    const element::QuadrilateralElement& RefElem2D() const noexcept { return refElem2D_; }

    void SetGeometricWithVCoord(int lcdomID, HostView<const Real, 2> GsqrtV, HostView<const Real, 2> zlev,
                                HostView<const Real, 2> G13, HostView<const Real, 2> G23) override;

    int NeGX() const noexcept { return NeGX_; }
    int NeGY() const noexcept { return NeGY_; }
    int NeGZ() const noexcept { return NeGZ_; }
    int NprcX() const noexcept { return NprcX_; }
    int NprcY() const noexcept { return NprcY_; }
    int NprcZ() const noexcept { return 1; }
    Real xmin_gl() const noexcept { return xmin_gl_; }
    Real xmax_gl() const noexcept { return xmax_gl_; }
    Real ymin_gl() const noexcept { return ymin_gl_; }
    Real ymax_gl() const noexcept { return ymax_gl_; }
    Real zmin_gl() const noexcept { return zmin_gl_; }
    Real zmax_gl() const noexcept { return zmax_gl_; }
    bool IsPeriodicX() const noexcept { return isPeriodicX_; }
    bool IsPeriodicY() const noexcept { return isPeriodicY_; }
    bool IsPeriodicZ() const noexcept { return isPeriodicZ_; }
    //! z of the element boundaries of the global mesh (NeGZ+1).
    const std::vector<Real>& FZ() const noexcept { return FZ_; }

private:
    //! Checks the arguments not checked by MeshBase and MeshRectDom2D; returns PolyOrder_h.
    static int CheckArgs(int NeGZ, Real dom_zmin, Real dom_zmax, const element::ElementBase3D& refElem,
                         const std::vector<Real>& FZ);

    int NeGX_ = 0, NeGY_ = 0, NeGZ_ = 0;
    int NprcX_ = 0, NprcY_ = 0;
    Real xmin_gl_ = 0.0, xmax_gl_ = 0.0, ymin_gl_ = 0.0, ymax_gl_ = 0.0, zmin_gl_ = 0.0, zmax_gl_ = 0.0;
    bool isPeriodicX_ = false, isPeriodicY_ = false, isPeriodicZ_ = false;
    std::vector<Real> FZ_;

    element::QuadrilateralElement refElem2D_;  // must precede mesh2D_ (initialization order)
    MeshRectDom2D mesh2D_;
};

}  // namespace mesh
}  // namespace FElib
