/*
 * @par Description
 * A cubed-sphere 2D domain (equiangular gnomonic projection). Ported from
 * FElib/src/mesh/scale_mesh_cubedspheredom2d.F90; the constructor does both the
 * Fortran Init and Generate.
 *
 * The coordinates (pos_en) of a local mesh are the central angles (alpha, beta) in
 * [-PI/4, PI/4] on its panel (LocalMesh2D::PanelID(), 0-5). Gsqrt, G_ij, GIJ, lon
 * and lat are set; the halo of Gsqrt has the values of the own side, which are
 * those of the neighbor on the panel edges too.
 *
 * Differences from Fortran (see mesh/PORTING_STATUS.md):
 *  - Any combination with nprocs * NLocalMeshPerPrc = 6 n^2 is accepted, and the
 *    panels are split into n x n tiles (Fortran does not split them if nprocs <= 6,
 *    whatever NLocalMeshPerPrc is, and then covers more than the sphere).
 *  - NeGX = NeGY and the divisibility by n are checked.
 *  - rcdomIJP2LCMeshID (used only by the file I/O) is not kept by the mesh.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "element/scale_element_base.hpp"
#include "scale_mesh_base2d.hpp"

namespace FElib {
namespace mesh {

class MeshCubedSphereDom2D final : public MeshBase2D {
public:
    //! Generates the mesh of the sphere of radius RPlanet with NeGX x NeGY elements
    //! on each panel, split into n x n tiles (tile t = i + j*n + panel*n^2; tile t is
    //! local mesh t % NLocalMeshPerPrc of process t / NLocalMeshPerPrc), and builds
    //! the local meshes of process myrank.
    //! @param refElem reference element (quadrilateral); must outlive the mesh.
    //! @throws std::invalid_argument on an invalid argument (see the description and MeshBase).
    MeshCubedSphereDom2D(int NeGX, int NeGY, Real RPlanet, const element::ElementBase2D& refElem, int NLocalMeshPerPrc,
                         int nprocs, int myrank);

    //! Numbers of elements on a panel.
    int NeGX() const noexcept { return NeGX_; }
    int NeGY() const noexcept { return NeGY_; }
    //! Numbers of tiles on a panel (n).
    int NprcX() const noexcept override { return Nprc1D_; }
    int NprcY() const noexcept override { return Nprc1D_; }
    Real RPlanet() const noexcept { return RPlanet_; }
    //! Range of alpha and beta on a panel.
    Real xmin_gl() const noexcept { return xmin_gl_; }
    Real xmax_gl() const noexcept { return xmax_gl_; }
    Real ymin_gl() const noexcept override { return xmin_gl_; }
    Real ymax_gl() const noexcept override { return xmax_gl_; }

private:
    int NeGX_ = 0, NeGY_ = 0, Nprc1D_ = 0;
    Real RPlanet_ = 0.0, xmin_gl_ = 0.0, xmax_gl_ = 0.0;
};

}  // namespace mesh
}  // namespace FElib
