/*
 * @par Description
 * A cubed-sphere 3D domain (a spherical shell). Ported from
 * FElib/src/mesh/scale_mesh_cubedspheredom3d.F90; the constructor does both the
 * Fortran Init and Generate.
 *
 * The horizontal coordinates and the tiles are those of the 2D mesh
 * (scale_mesh_cubedspheredom2d.hpp), which the mesh owns with its reference element,
 * as MeshCubeDom3D does; the third coordinate is the height.
 *
 * Only the shallow atmosphere approximation is supported (Fortran shallow_approx =
 * .true.): gam = r / RPlanet = 1.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "element/scale_element_quadrilateral.hpp"
#include "scale_mesh_base3d.hpp"
#include "scale_mesh_cubedspheredom2d.hpp"

namespace FElib {
namespace mesh {

class MeshCubedSphereDom3D final : public MeshBase3D {
public:
    //! Generates the mesh of the shell [dom_zmin, dom_zmax] over the sphere of radius
    //! RPlanet with NeGX x NeGY elements on each panel and NeGZ layers, and builds the
    //! local meshes of process myrank and the 2D mesh.
    //! @param refElem reference element (hexahedral); must outlive the mesh.
    //! @param FZ (NeGZ+1) z of the element boundaries (strictly increasing);
    //!        empty: uniform in [dom_zmin, dom_zmax].
    //! @throws std::invalid_argument on an invalid argument (see MeshCubedSphereDom2D and MeshBase).
    MeshCubedSphereDom3D(int NeGX, int NeGY, int NeGZ, Real RPlanet, Real dom_zmin, Real dom_zmax,
                         const element::ElementBase3D& refElem, int NLocalMeshPerPrc, int nprocs, int myrank,
                         const std::vector<Real>& FZ = {});

    const MeshBase2D& Mesh2D() const noexcept override { return mesh2D_; }
    const MeshCubedSphereDom2D& MeshCubedSphere2D() const noexcept { return mesh2D_; }
    //! Reference element of the 2D mesh (Fortran refElem2D).
    const element::QuadrilateralElement& RefElem2D() const noexcept { return refElem2D_; }

    int NeGX() const noexcept { return mesh2D_.NeGX(); }
    int NeGY() const noexcept { return mesh2D_.NeGY(); }
    int NeGZ() const noexcept { return static_cast<int>(FZ_.size()) - 1; }
    int NprcX() const noexcept { return mesh2D_.NprcX(); }
    int NprcY() const noexcept { return mesh2D_.NprcY(); }
    int NprcZ() const noexcept { return 1; }
    Real RPlanet() const noexcept { return mesh2D_.RPlanet(); }
    Real xmin_gl() const noexcept { return mesh2D_.xmin_gl(); }
    Real xmax_gl() const noexcept { return mesh2D_.xmax_gl(); }
    Real ymin_gl() const noexcept { return mesh2D_.ymin_gl(); }
    Real ymax_gl() const noexcept { return mesh2D_.ymax_gl(); }
    Real zmin_gl() const noexcept override { return zmin_gl_; }
    Real zmax_gl() const noexcept override { return zmax_gl_; }
    //! z of the element boundaries (NeGZ+1).
    const std::vector<Real>& FZ() const noexcept { return FZ_; }

private:
    Real zmin_gl_ = 0.0, zmax_gl_ = 0.0;
    std::vector<Real> FZ_;

    element::QuadrilateralElement refElem2D_;  // must precede mesh2D_ (initialization order)
    MeshCubedSphereDom2D mesh2D_;
};

}  // namespace mesh
}  // namespace FElib
