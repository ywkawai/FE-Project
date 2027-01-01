#include "scale_mesh_base3d.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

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

void MeshBase3D::SetGeometricWithVCoord(int lcdomID, HostView<const Real, 2> GsqrtV, HostView<const Real, 2> zlev,
                                        HostView<const Real, 2> G13, HostView<const Real, 2> G23)
{
    lcmesh_list_.at(lcdomID).SetVCoordMetrics(GsqrtV, zlev, G13, G23);
}

std::vector<Real> MeshBase3D::MakeFZ(int NeGZ, Real dom_zmin, Real dom_zmax, const std::vector<Real>& FZ)
{
    if (NeGZ < 1) throw std::invalid_argument("MeshBase3D: NeGZ must be >= 1");
    if (!(dom_zmin < dom_zmax)) throw std::invalid_argument("MeshBase3D: the domain must satisfy zmin < zmax");
    const std::size_t FZ_size = NeGZ + 1;
    if (!FZ.empty()) {
        if (FZ.size() != FZ_size) throw std::invalid_argument("MeshBase3D: FZ must be empty or have NeGZ + 1 entries");
        for (int k = 1; k <= NeGZ; ++k) {
            if (!(FZ[k - 1] < FZ[k])) throw std::invalid_argument("MeshBase3D: FZ must be strictly increasing");
        }
        return FZ;
    }
    std::vector<Real> z(FZ_size, dom_zmin);
    z[NeGZ] = dom_zmax;
    const Real dz = (dom_zmax - dom_zmin) / NeGZ;
    for (int k = 1; k < NeGZ; ++k) z[k] = z[k - 1] + dz;
    return z;
}

}  // namespace mesh
}  // namespace FElib
