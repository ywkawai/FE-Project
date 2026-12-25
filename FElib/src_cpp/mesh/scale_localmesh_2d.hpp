/*
 * @par Description
 * A local 2D mesh. Ported from FElib/src/mesh/scale_localmesh_2d.F90.
 *
 * The constructor generates the local mesh: the overload taking a
 * RectLocalDomain2D is the Fortran MeshRectDom2D_setupLocalDom (with
 * MeshBase2D_setGeometricInfo and the rectangle's coord_conv/calc_normal).
 * A local mesh of the cubed sphere is generated in the same way in the plane of
 * the central angles (alpha, beta) of its panel; SetCubedSphereMetrics then
 * replaces the metrics.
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

    //! Sets Gsqrt (with the halo: the values of the own side), G_ij, GIJ, lon and lat of the
    //! equiangular gnomonic cubed-sphere projection on panel PanelID(), taking pos_en as
    //! (alpha, beta); copies them to the device. radius is the planetary radius.
    //! @throws std::invalid_argument if PanelID() is not in [0, 6).
    void SetCubedSphereMetrics(Real radius);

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
