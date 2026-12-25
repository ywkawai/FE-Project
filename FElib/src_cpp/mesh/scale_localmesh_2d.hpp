/*
 * @par Description
 * A local 2D mesh. Ported from FElib/src/mesh/scale_localmesh_2d.F90.
 *
 * The constructor generates the local mesh: the overload taking a
 * RectLocalDomain2D is the Fortran MeshRectDom2D_setupLocalDom (with
 * MeshBase2D_setGeometricInfo and the rectangle's coord_conv/calc_normal).
 * The horizontal metrics are those of the Cartesian coordinates; a mesh with other
 * coordinates computes its own and gives them to SetHorizontalMetrics.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "element/scale_element_base.hpp"
#include "scale_localmesh_base.hpp"

namespace FElib {
namespace mesh {

//! A rectangular local domain of NeX x NeY elements (element ke = i + j*NeX).
struct RectLocalDomain2D {
    int tileID = 0;
    int panelID = 0;
    int NeX = 0;
    int NeY = 0;
    Real xmin = 0.0, xmax = 0.0;
    Real ymin = 0.0, ymax = 0.0;
};

//! LocalMeshBaseData plus the arrays of a LocalMesh2D.
template <typename MemSpace>
struct LocalMesh2DData : LocalMeshBaseData<MemSpace> {
    std::size_t NeX = 0, NeY = 0;
    Real xmin = 0.0, xmax = 0.0, ymin = 0.0, ymax = 0.0;
    utility::View<const Real, 4, MemSpace> G_ij;  //< (Np, Ne, 2, 2)
    utility::View<const Real, 4, MemSpace> GIJ;   //< (Np, Ne, 2, 2)
    utility::View<const Real, 2, MemSpace> lon;   //< (Np, Ne)
    utility::View<const Real, 2, MemSpace> lat;   //< (Np, Ne)
};

class LocalMesh2D : public LocalMeshBase {
public:
    //! Generates a rectangular local mesh with one halo element along each
    //! boundary face (NeA = Ne + 2*(NeX + NeY)).
    //! @param lcdomID index of this local mesh in its process (0-based).
    //! @param refElem reference element (quadrilateral); must outlive this object.
    //! @throws std::invalid_argument if NeX or NeY < 1, or the extent is empty or reversed.
    LocalMesh2D(int lcdomID, const element::ElementBase2D& refElem, int myrank, const RectLocalDomain2D& dom);

    const element::ElementBase2D& RefElem2D() const noexcept { return *refElem2D_; }
    int NeX() const noexcept { return NeX_; }
    int NeY() const noexcept { return NeY_; }
    Real xmin() const noexcept { return xmin_; }
    Real xmax() const noexcept { return xmax_; }
    Real ymin() const noexcept { return ymin_; }
    Real ymax() const noexcept { return ymax_; }

    //! Covariant components of the metric tensor (Np, Ne, 2, 2); the identity on a rectangle.
    HostView<const Real, 4> G_ij() const { return G_ij_.HostView<4>(np(), ne(), std::size_t(2), std::size_t(2)); }
    //! Contravariant components of the metric tensor (Np, Ne, 2, 2); the identity on a rectangle.
    HostView<const Real, 4> GIJ() const { return GIJ_.HostView<4>(np(), ne(), std::size_t(2), std::size_t(2)); }
    //! Longitude / latitude of the nodes (Np, Ne): set only by the cubed-sphere
    //! meshes; zero on a rectangle (left undefined in Fortran).
    HostView<const Real, 2> lon() const { return lon_.HostView<2>(np(), ne()); }
    HostView<const Real, 2> lat() const { return lat_.HostView<2>(np(), ne()); }

    //! Replaces the metrics of the horizontal coordinates, given on the interior elements:
    //! Gsqrt, lon, lat (Np, Ne), G_ij, GIJ (Np, Ne, 2, 2). The halo nodes of Gsqrt get the
    //! values of the own side. Copies them to the device.
    //! @throws std::invalid_argument on a size mismatch.
    void SetHorizontalMetrics(HostView<const Real, 2> Gsqrt, HostView<const Real, 4> G_ij,
                              HostView<const Real, 4> GIJ, HostView<const Real, 2> lon, HostView<const Real, 2> lat);

    //! Sizes and device views of the arrays.
    LocalMesh2DData<utility::DeviceSpace> DeviceData() const;

private:
    //! Positions, Jacobians, normal vectors and metrics (Fortran MeshBase2D_setGeometricInfo).
    //! coord_conv(vx, vy, ke) fills the node positions x, y (Np) and the
    //! derivatives xr, xs, yr, ys (Np) of element ke with vertex coordinates vx, vy (4);
    //! calc_normal(Escale_f, normal) fills the (unnormalized) normal (NfpTot, 2)
    //! from Escale at the face nodes (NfpTot, 2, 2).
    template <typename CoordConv, typename CalcNormal>
    void SetGeometricInfo(CoordConv&& coord_conv, CalcNormal&& calc_normal);

    const element::ElementBase2D* refElem2D_ = nullptr;
    int NeX_ = 0, NeY_ = 0;
    Real xmin_ = 0.0, xmax_ = 0.0, ymin_ = 0.0, ymax_ = 0.0;
    utility::DualArray<Real> G_ij_, GIJ_, lon_, lat_;
};

}  // namespace mesh
}  // namespace FElib
