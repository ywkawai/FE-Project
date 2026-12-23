#include "scale_mesh_base3d.hpp"

namespace FElib {
namespace mesh {

MeshBase3D::MeshBase3D(const element::ElementBase3D& refElem, int NLocalMeshPerPrc, int nprocs, int myrank)
    : MeshBase(kDimTypeNum, refElem, NLocalMeshPerPrc, 6, nprocs, myrank), refElem3D_(&refElem)
{
    SetDimInfo(kDimTypeID_X, "x", "m", "X-coordinate");
    SetDimInfo(kDimTypeID_Y, "y", "m", "Y-coordinate");
    SetDimInfo(kDimTypeID_Z, "z", "m", "Z-coordinate");
    SetDimInfo(kDimTypeID_ZT, "z", "m", "Z-coordinate");
    SetDimInfo(kDimTypeID_XY, "xy", "m", "XY-coordinate");
    SetDimInfo(kDimTypeID_XYT, "xyt", "m", "XY-coordinate");
    SetDimInfo(kDimTypeID_XYZ, "xyz", "m", "XYZ-coordinate");
    SetDimInfo(kDimTypeID_XYZT, "xyzt", "m", "XYZ-coordinate");
}

}  // namespace mesh
}  // namespace FElib
