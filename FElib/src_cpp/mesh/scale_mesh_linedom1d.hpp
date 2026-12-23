/*
 * @par Description
 * A 1D line domain. Ported from FElib/src/mesh/scale_mesh_linedom1d.F90; the
 * constructor does both the Fortran Init and Generate.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "scale_mesh_base1d.hpp"

namespace FElib {
namespace mesh {

class MeshLineDom1D final : public MeshBase1D {
public:
    //! Generates the mesh of [dom_xmin, dom_xmax] with NeG elements, split into
    //! nprocs * NLocalMeshPerPrc tiles of NeG / (nprocs * NLocalMeshPerPrc)
    //! elements; builds the local meshes of process myrank.
    //! @param refElem reference element; must outlive the mesh.
    //! @param FX coordinates of the NeG+1 element boundaries (strictly
    //!        increasing), or empty for a uniform mesh.
    //! @throws std::invalid_argument on an invalid argument (see MeshBase1D, MeshBase, LocalMesh1D).
    MeshLineDom1D(int NeG, Real dom_xmin, Real dom_xmax, const element::ElementBase1D& refElem, int NLocalMeshPerPrc,
                  int nprocs, int myrank, const std::vector<Real>& FX = {});
};

}  // namespace mesh
}  // namespace FElib
