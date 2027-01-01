#include "scale_mesh_base2d.hpp"

namespace FElib {
namespace mesh {

MeshBase2D::MeshBase2D(const element::ElementBase2D& refElem, int NLocalMeshPerPrc, int nprocs, int myrank)
    : MeshBase(kDimTypeNum, refElem, NLocalMeshPerPrc, 4, nprocs, myrank), refElem2D_(&refElem)
{
    SetDimInfo(kDimTypeID_X, "x", "m", "X-coordinate");
    SetDimInfo(kDimTypeID_Y, "y", "m", "Y-coordinate");
    SetDimInfo(kDimTypeID_XY, "xy", "m", "XY-coordinate");
    SetDimInfo(kDimTypeID_XYT, "xyt", "m", "XY-coordinate");
}

}  // namespace mesh
}  // namespace FElib
