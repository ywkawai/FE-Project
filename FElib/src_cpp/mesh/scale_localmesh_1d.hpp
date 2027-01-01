/*
 * @par Description
 * A local 1D mesh. Ported from FElib/src/mesh/scale_localmesh_1d.F90; the
 * generation (Fortran MeshBase1D_setupLocalDom and MeshBase1D_setGeometricInfo)
 * is done by the constructor.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "scale_localmesh_base.hpp"

namespace FElib {
namespace mesh {

//! LocalMeshBaseData plus the extent of a LocalMesh1D.
template <typename MemSpace>
struct LocalMesh1DData : LocalMeshBaseData<MemSpace> {
    Real xmin = 0.0;
    Real xmax = 0.0;
};

class LocalMesh1D : public LocalMeshBase {
public:
    //! Generates the local mesh of Ne = FX_lc.size() - 1 elements whose
    //! boundaries are at FX_lc (strictly increasing), with one halo element at
    //! each end (NeA = Ne + 2).
    //! @param lcdomID index of this local mesh in its process (0-based).
    //! @param refElem reference element; must outlive this object.
    //! @param myrank, tileID, panelID IDs of the process, the tile and the panel (0-based).
    //! @throws std::invalid_argument if FX_lc has fewer than 2 entries or is not strictly increasing.
    LocalMesh1D(int lcdomID, const element::ElementBase1D& refElem, int myrank, int tileID, int panelID,
                const std::vector<Real>& FX_lc);

    const element::ElementBase1D& RefElem1D() const noexcept { return *refElem1D_; }
    Real xmin() const noexcept { return xmin_; }
    Real xmax() const noexcept { return xmax_; }

    //! Sizes and device views of the arrays.
    LocalMesh1DData<utility::DeviceSpace> DeviceData() const;

private:
    //! Coordinates, Jacobians and normal vectors (Fortran MeshBase1D_setGeometricInfo).
    void SetGeometricInfo();

    const element::ElementBase1D* refElem1D_ = nullptr;
    Real xmin_ = 0.0;
    Real xmax_ = 0.0;
};

}  // namespace mesh
}  // namespace FElib
