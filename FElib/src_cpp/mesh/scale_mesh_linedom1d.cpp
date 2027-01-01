#include "scale_mesh_linedom1d.hpp"

namespace FElib {
namespace mesh {

MeshLineDom1D::MeshLineDom1D(int NeG, Real dom_xmin, Real dom_xmax, const element::ElementBase1D& refElem,
                             int NLocalMeshPerPrc, int nprocs, int myrank, const std::vector<Real>& FX)
    : MeshBase1D(NeG, dom_xmin, dom_xmax, refElem, NLocalMeshPerPrc, nprocs, myrank, FX)
{
    dom_vol_ = xmax_gl_ - xmin_gl_;
    GenerateLocalMeshes();
}

}  // namespace mesh
}  // namespace FElib
