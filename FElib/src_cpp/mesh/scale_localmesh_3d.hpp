/*
 * @par Description
 * A local 3D mesh. Ported from FElib/src/mesh/scale_localmesh_3d.F90.
 *
 * The constructor generates the local mesh: the overload taking a
 * CubeLocalDomain3D is the Fortran MeshCubeDom3D_setupLocalDom (with
 * MeshBase3D_setGeometricInfo and the box's coord_conv/calc_normal).
 * A local mesh of the cubed sphere is generated in the same way, with the central
 * angles (alpha, beta) as x and y; SetHorizontalMetrics then replaces the metrics.
 *
 * Differences from Fortran (see mesh/PORTING_STATUS.md):
 *  - The 2D local mesh of the horizontal plane (Fortran lcmesh2D, set by
 *    SetLocalMesh2D after the generation) is given to the constructor; it is
 *    a non-owning pointer (owned by the 2D mesh of the 3D mesh).
 *  - G_ij and GIJ (in LocalMeshBase in Fortran) are members of LocalMesh3D:
 *    their shape (Nfp_v, Ne2D, 2, 2) differs from the 2D one.
 *  - Sz and zS are not ported: they are allocated but never set nor used in Fortran.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "element/scale_element_base.hpp"
#include "scale_localmesh_2d.hpp"
#include "scale_localmesh_base.hpp"

namespace FElib {
namespace mesh {

//! A box local domain of NeX x NeY x NeZ elements (element ke = i + j*NeX + k*NeX*NeY).
struct CubeLocalDomain3D {
    int tileID = 0;
    int panelID = 0;
    int NeX = 0;
    int NeY = 0;
    Real xmin = 0.0, xmax = 0.0;
    Real ymin = 0.0, ymax = 0.0;
    std::vector<Real> FZ;  //< (NeZ+1) z of the element boundaries (strictly increasing); NeZ = FZ.size() - 1
};

//! LocalMeshBaseData plus the arrays of a LocalMesh3D.
template <typename MemSpace>
struct LocalMesh3DData : LocalMeshBaseData<MemSpace> {
    std::size_t NeX = 0, NeY = 0, NeZ = 0, Ne2D = 0, Ne2DA = 0;
    Real xmin = 0.0, xmax = 0.0, ymin = 0.0, ymax = 0.0, zmin = 0.0, zmax = 0.0;
    utility::View<const Real, 3, MemSpace> GI3;     //< (Np, NeA, 2)
    utility::View<const Real, 2, MemSpace> GsqrtH;  //< (Nfp_v, Ne2D)
    utility::View<const Real, 2, MemSpace> zlev;    //< (Np, Ne)
    utility::View<const Real, 2, MemSpace> gam;     //< (Np, NeA)
    utility::View<const Real, 4, MemSpace> G_ij;    //< (Nfp_v, Ne2D, 2, 2)
    utility::View<const Real, 4, MemSpace> GIJ;     //< (Nfp_v, Ne2D, 2, 2)
    utility::View<const Real, 2, MemSpace> lon2D;   //< (Nfp_v, Ne2D)
    utility::View<const Real, 2, MemSpace> lat2D;   //< (Nfp_v, Ne2D)
    utility::View<const int, 1, MemSpace> EMap3Dto2D;  //< (Ne)
};

class LocalMesh3D : public LocalMeshBase {
public:
    //! Generates a box local mesh with one halo element along each boundary
    //! face (NeA = Ne + 2*(NeX + NeY)*NeZ + 2*NeX*NeY).
    //! @param lcdomID index of this local mesh in its process (0-based).
    //! @param refElem reference element (hexahedral); must outlive this object.
    //! @param lcmesh2D 2D local mesh of the horizontal plane (NeX x NeY elements
    //!        of order PolyOrder_h), or nullptr; must outlive this object.
    //! @throws std::invalid_argument if NeX, NeY or NeZ < 1, the extent is empty
    //!         or reversed, FZ is not strictly increasing, or lcmesh2D does not match.
    LocalMesh3D(int lcdomID, const element::ElementBase3D& refElem, int myrank, const CubeLocalDomain3D& dom,
                const LocalMesh2D* lcmesh2D = nullptr);

    const element::ElementBase3D& RefElem3D() const noexcept { return *refElem3D_; }
    int NeX() const noexcept { return NeX_; }
    int NeY() const noexcept { return NeY_; }
    int NeZ() const noexcept { return NeZ_; }
    int Ne2D() const noexcept { return NeX_ * NeY_; }
    int Ne2DA() const noexcept { return NeX_ * NeY_ + 2 * (NeX_ + NeY_); }
    Real xmin() const noexcept { return xmin_; }
    Real xmax() const noexcept { return xmax_; }
    Real ymin() const noexcept { return ymin_; }
    Real ymax() const noexcept { return ymax_; }
    Real zmin() const noexcept { return zmin_; }
    Real zmax() const noexcept { return zmax_; }

    //! 2D local mesh of the horizontal plane (Fortran lcmesh2D); nullptr if not given.
    const LocalMesh2D* LcMesh2D() const noexcept { return lcmesh2D_; }

    //! Contravariant components G^13, G^23 of the metric tensor with the
    //! vertical general coordinate (Np, NeA, 2); zero until SetVCoordMetrics.
    HostView<const Real, 3> GI3() const { return GI3_.HostView<3>(np(), neA(), std::size_t(2)); }
    //! Jacobian of the horizontal transformation (Nfp_v, Ne2D); 1 on a box.
    HostView<const Real, 2> GsqrtH() const { return GsqrtH_.HostView<2>(nfp_v(), ne2D()); }
    //! Actual z of the nodes (Np, Ne).
    HostView<const Real, 2> zlev() const { return zlev_.HostView<2>(np(), ne()); }
    //! Factor for the approximation of a spherical shell (r/a) (Np, NeA); 1 on a box.
    HostView<const Real, 2> gam() const { return gam_.HostView<2>(np(), neA()); }
    //! Covariant / contravariant horizontal metric tensor (Nfp_v, Ne2D, 2, 2); the identity on a box.
    HostView<const Real, 4> G_ij() const { return G_ij_.HostView<4>(nfp_v(), ne2D(), std::size_t(2), std::size_t(2)); }
    HostView<const Real, 4> GIJ() const { return GIJ_.HostView<4>(nfp_v(), ne2D(), std::size_t(2), std::size_t(2)); }
    //! Longitude / latitude on the 2D mesh (Nfp_v, Ne2D): set only by the
    //! cubed-sphere meshes; zero on a box (left undefined in Fortran).
    HostView<const Real, 2> lon2D() const { return lon2D_.HostView<2>(nfp_v(), ne2D()); }
    HostView<const Real, 2> lat2D() const { return lat2D_.HostView<2>(nfp_v(), ne2D()); }
    //! 2D element (i + j*NeX) of each 3D element (Ne).
    HostView<const int, 1> EMap3Dto2D() const { return EMap3Dto2D_.HostView<1>(ne()); }

    //! Vertical maps of the face nodes of one column (Fortran GetVmapZ1D): for
    //! the elements ke_z of a column, VMapM(fp, ke_z) = Fmask(fp) + ke_z*Np, and
    //! VMapP is the matching node of the element below (bottom face, ke_z > 0)
    //! or above (top face, ke_z < NeZ-1), else VMapM.
    //! @param VMapM, VMapP (NfpTot, NeZ) (out).
    //! @throws std::invalid_argument on a size mismatch.
    void GetVmapZ1D(HostView<int, 2> VMapM, HostView<int, 2> VMapP) const;
    //! The same for all the elements (Fortran GetVmapZ3D): (NfpTot, Ne) (out).
    //! @throws std::invalid_argument on a size mismatch.
    void GetVmapZ3D(HostView<int, 2> VMapM, HostView<int, 2> VMapP) const;

    //! Sets the horizontal metrics from the 2D local mesh LcMesh2D() (for the cubed sphere;
    //! Fortran MeshCubedSphereDom3D_set_metric): GsqrtH, G_ij, GIJ, lon2D and lat2D, and
    //! Gsqrt = GsqrtH with the values of the own side on the halo nodes; copies them to
    //! the device. To be called before SetVCoordMetrics.
    //! @throws std::logic_error if there is no 2D local mesh.
    void SetHorizontalMetrics();

    //! Sets the metrics of the vertical general coordinate (Fortran
    //! Mesh*Dom3D_set_geometric_with_vcoord): zlev over the interior elements, GI3 and
    //! Gsqrt = GsqrtV * gam^2 * GsqrtH over all NeA elements; copies them to the device.
    //! It can be called again (Fortran multiplies the current Gsqrt on the cubed sphere).
    //! @param GsqrtV, zlev, G13, G23 (Np, NeA).
    //! @throws std::invalid_argument on a size mismatch.
    void SetVCoordMetrics(HostView<const Real, 2> GsqrtV, HostView<const Real, 2> zlev, HostView<const Real, 2> G13,
                          HostView<const Real, 2> G23);

    //! Sizes and device views of the arrays.
    LocalMesh3DData<utility::DeviceSpace> DeviceData() const;

private:
    //! Positions, Jacobians, normal vectors and metrics (Fortran MeshBase3D_setGeometricInfo).
    //! coord_conv(vx, vy, vz, ke, dxdr) fills the node positions of element ke
    //! with vertex coordinates vx, vy, vz (8), and dxdr (Np, 3, 3):
    //! dxdr(p, a, i) = d x_a / d xi_i (a, i = 0: x, 1: y, 2: z);
    //! calc_normal(Escale_f, normal) fills the (unnormalized) normal (NfpTot, 3)
    //! from Escale at the face nodes (NfpTot, 3, 3).
    template <typename CoordConv, typename CalcNormal>
    void SetGeometricInfo(CoordConv&& coord_conv, CalcNormal&& calc_normal);

    //! Gsqrt(p, ke) = f(p, ke) * gam^2 * GsqrtH over all NeA elements, with GsqrtH of the own
    //! side on the halo nodes (1 at the unused nodes of the halo elements), on the host.
    template <typename F>
    void SetGsqrt(F&& f);

    std::size_t nfp_v() const { return static_cast<std::size_t>(refElem3D_->Nfp_v()); }
    std::size_t ne2D() const { return static_cast<std::size_t>(NeX_ * NeY_); }

    const element::ElementBase3D* refElem3D_ = nullptr;
    const LocalMesh2D* lcmesh2D_ = nullptr;
    int NeX_ = 0, NeY_ = 0, NeZ_ = 0;
    Real xmin_ = 0.0, xmax_ = 0.0, ymin_ = 0.0, ymax_ = 0.0, zmin_ = 0.0, zmax_ = 0.0;
    utility::DualArray<Real> GI3_, GsqrtH_, zlev_, gam_, G_ij_, GIJ_, lon2D_, lat2D_;
    utility::DualArray<int> EMap3Dto2D_;
};

}  // namespace mesh
}  // namespace FElib
