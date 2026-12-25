/*
 * @par Description
 * A 2D rectangular domain. Ported from FElib/src/mesh/scale_mesh_rectdom2d.F90;
 * the constructor does both the Fortran Init and Generate.
 *
 * Differences from Fortran (see mesh/PORTING_STATUS.md):
 *  - NprcX * NprcY must equal the number of tiles (nprocs * NLocalMeshPerPrc),
 *    and NeGX, NeGY must be divisible by NprcX, NprcY (not checked in Fortran,
 *    where a mismatch breaks the tile placement or drops elements silently).
 *  - rcdomIJ2LCMeshID (used only by the file I/O) is not kept by the mesh:
 *    file/scale_file_history_meshfield arranges the local meshes from their tiles.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "element/scale_element_base.hpp"
#include "scale_mesh_base2d.hpp"

namespace FElib {
namespace mesh {

class MeshRectDom2D final : public MeshBase2D {
public:
    //! Generates the mesh of [dom_xmin, dom_xmax] x [dom_ymin, dom_ymax] with
    //! NeGX x NeGY elements, split into NprcX x NprcY tiles (tile t = i + j*NprcX;
    //! tile t is local mesh t % NLocalMeshPerPrc of process t / NLocalMeshPerPrc),
    //! and builds the local meshes of process myrank.
    //! @param isPeriodicX, isPeriodicY periodicity of the global tile placement.
    //! @param refElem reference element (quadrilateral); must outlive the mesh.
    //! @param NprcX, NprcY numbers of tiles in the x and y directions.
    //! @throws std::invalid_argument on an invalid argument (see the description and MeshBase).
    MeshRectDom2D(int NeGX, int NeGY, Real dom_xmin, Real dom_xmax, Real dom_ymin, Real dom_ymax, bool isPeriodicX,
                  bool isPeriodicY, const element::ElementBase2D& refElem, int NLocalMeshPerPrc, int NprcX, int NprcY,
                  int nprocs, int myrank);

    int NeGX() const noexcept { return NeGX_; }
    int NeGY() const noexcept { return NeGY_; }
    int NprcX() const noexcept override { return NprcX_; }
    int NprcY() const noexcept override { return NprcY_; }
    Real xmin_gl() const noexcept { return xmin_gl_; }
    Real xmax_gl() const noexcept { return xmax_gl_; }
    Real ymin_gl() const noexcept override { return ymin_gl_; }
    Real ymax_gl() const noexcept override { return ymax_gl_; }
    bool IsPeriodicX() const noexcept { return isPeriodicX_; }
    bool IsPeriodicY() const noexcept { return isPeriodicY_; }

private:
    int NeGX_ = 0, NeGY_ = 0;
    int NprcX_ = 0, NprcY_ = 0;
    Real xmin_gl_ = 0.0, xmax_gl_ = 0.0, ymin_gl_ = 0.0, ymax_gl_ = 0.0;
    bool isPeriodicX_ = false, isPeriodicY_ = false;
};

}  // namespace mesh
}  // namespace FElib
