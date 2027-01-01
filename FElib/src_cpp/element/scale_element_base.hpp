/*
 * @par Description
 * Base classes for finite elements. FElib/src/element/scale_element_base.F90
 * uses Fortran type extension (ElementBase <- ElementBase1D/2D/3D); this is
 * the first FElib C++ module that needs a real class hierarchy rather than a
 * single class or a free-function namespace.
 *
 * Ported: ElementBase, ElementBase1D (LineElement), ElementBase2D
 * (QuadrilateralElement), ElementBase3D (HexahedralElement). See PORTING_STATUS.md.
 *
 * Design notes:
 *  - ElementBase/ElementBase1D model an inheritance-friendly base: their
 *    constructors are protected (so only a concrete leaf element such as
 *    LineElement can be instantiated), and the destructor is virtual (so a
 *    concrete element can safely be owned/destroyed through a
 *    `ElementBase&`/`ElementBase*`, once more than one concrete element type
 *    exists). Neither base class declares any *other* virtual function:
 *    nothing here is overridden polymorphically by a subclass (matching the
 *    Fortran source, where e.g. IsLumpedMatrix is inherited unchanged, never
 *    redefined), so ordinary (non-virtual) member functions are used
 *    everywhere else to keep accessors trivially inlinable.
 *  - A concrete element is built by its constructor (e.g.
 *    HexahedralElement(p_h, p_v, lumped)); there is no Init() and no default
 *    constructor, so no uninitialized element exists (a moved-from element
 *    has empty arrays and must not be used). The Fortran `call elem%Init(...)` becomes the
 *    construction. The protected base constructors leave everything empty;
 *    the concrete constructor sets the sizes, calls AllocateBase*() and fills
 *    the arrays (the Fortran order, where the sizes are known only to the
 *    concrete element).
 *  - The owned matrices/arrays are `protected` data (not private-plus-a
 *    separate mutable-accessor pair): only this class family's own
 *    construction code (e.g. LineElement's element-construction step) ever
 *    writes to them, exactly as in the Fortran source, so protected direct
 *    access costs nothing extra at runtime while keeping the data closed to
 *    unrelated external code.
 *  - All arrays are utility::DualArray, present on the host and the device
 *    like the Fortran version's `!$acc enter data` of the element arrays.
 *    The construction code fills the host copies, then the concrete
 *    element's constructor copies everything to the device (SyncToDevice*()).
 *    Elements are therefore move-only.
 *  - Arrays are column-major (LayoutLeft) with the Fortran shapes and index
 *    order: V(Np,Np), M(Np,Np), Lift(Np,NfpTot), Fmask(Nfp,Nfaces), ... (0-based).
 *    Host access: the read-only HostView accessors (V(), M(), Dx1(), ...).
 *    Device access: DeviceData(), a trivially copyable bundle of the sizes and
 *    the DeviceViews of every array, captured by value in kernels (the
 *    counterpart of the Fortran `present(elem)`).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <vector>

#include "utility/device.hpp"
#include "utility/dual_array.hpp"
#include "utility/view.hpp"

namespace FElib {
namespace element {

using utility::DeviceView;
using utility::HostView;
using Real = double;

//! Sizes and arrays of an ElementBase, as views in memory space MemSpace.
//! Trivially copyable: capture by value in kernels.
template <typename MemSpace>
struct ElementBaseData {
    std::size_t Np = 0;
    std::size_t Nfaces = 0;
    std::size_t NfpTot = 0;
    std::size_t Nv = 0;
    utility::View<const Real, 2, MemSpace> V;             //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> invV;          //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> M;             //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> invM;          //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> Lift;          //!< (Np, NfpTot)
    utility::View<const Real, 1, MemSpace> IntWeightLgl;  //!< (Np)
};

//! ElementBaseData plus the arrays of an ElementBase1D.
template <typename MemSpace>
struct ElementBase1DData : ElementBaseData<MemSpace> {
    std::size_t PolyOrder = 0;
    std::size_t Nfp = 0;
    utility::View<const int, 2, MemSpace> Fmask;   //!< (Nfp, Nfaces), 0-based node indices
    utility::View<const Real, 1, MemSpace> x1;     //!< (Np)
    utility::View<const Real, 2, MemSpace> Dx1;    //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> Sx1;    //!< (Np, Np)
};

//! ElementBaseData plus the arrays of an ElementBase2D.
template <typename MemSpace>
struct ElementBase2DData : ElementBaseData<MemSpace> {
    std::size_t PolyOrder = 0;
    std::size_t Nfp = 0;
    utility::View<const int, 2, MemSpace> Fmask;   //!< (Nfp, Nfaces), 0-based node indices
    utility::View<const Real, 1, MemSpace> x1;     //!< (Np)
    utility::View<const Real, 1, MemSpace> x2;     //!< (Np)
    utility::View<const Real, 2, MemSpace> Dx1;    //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> Dx2;    //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> Sx1;    //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> Sx2;    //!< (Np, Np)
};

//! ElementBaseData plus the arrays of an ElementBase3D.
template <typename MemSpace>
struct ElementBase3DData : ElementBaseData<MemSpace> {
    std::size_t PolyOrder_h = 0, Nnode_h1D = 0, Nfaces_h = 0, Nfp_h = 0;
    std::size_t PolyOrder_v = 0, Nnode_v = 0, Nfaces_v = 0, Nfp_v = 0;
    utility::View<const int, 2, MemSpace> Fmask_h;          //!< (Nfp_h, Nfaces_h)
    utility::View<const int, 2, MemSpace> Fmask_v;          //!< (Nfp_v, Nfaces_v)
    utility::View<const int, 2, MemSpace> Colmask;          //!< (Nnode_v, Nfp_v)
    utility::View<const int, 2, MemSpace> Hslice;           //!< (Nfp_v, Nnode_v)
    utility::View<const int, 1, MemSpace> IndexH2Dto3D;     //!< (Np)
    utility::View<const int, 1, MemSpace> IndexH2Dto3D_bnd; //!< (NfpTot)
    utility::View<const int, 1, MemSpace> IndexZ1Dto3D;     //!< (Np)
    utility::View<const Real, 1, MemSpace> x1, x2, x3;      //!< (Np)
    utility::View<const Real, 2, MemSpace> Dx1, Dx2, Dx3;   //!< (Np, Np)
    utility::View<const Real, 2, MemSpace> Sx1, Sx2, Sx3;   //!< (Np, Np)
};

//! Common base for every finite element: the Vandermonde matrix and the
//! matrices/weights derived from it (mass, lift, LGL integration weights).
class ElementBase {
public:
    virtual ~ElementBase() = default;

    int Np() const noexcept { return Np_; }             //!< Number of nodes within the element.
    int Nfaces() const noexcept { return Nfaces_; }      //!< Number of faces.
    int NfpTot() const noexcept { return NfpTot_; }       //!< Total number of nodes on faces.
    int Nv() const noexcept { return Nv_; }              //!< Number of vertices.
    bool IsLumpedMatrix() const noexcept { return lumped_mat_flag_; }

    HostView<const Real, 2> V() const { return V_.HostView<2>(np(), np()); }
    HostView<const Real, 2> InvV() const { return invV_.HostView<2>(np(), np()); }
    HostView<const Real, 2> M() const { return M_.HostView<2>(np(), np()); }
    HostView<const Real, 2> InvM() const { return invM_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Lift() const { return Lift_.HostView<2>(np(), nfpTot()); }
    HostView<const Real, 1> IntWeightLgl() const { return IntWeightLgl_.HostView<1>(np()); }

    //! Sizes and device views of the arrays (valid once constructed).
    ElementBaseData<utility::DeviceSpace> DeviceData() const;

protected:
    ElementBase() = default;
    ElementBase(const ElementBase&) = delete;
    ElementBase& operator=(const ElementBase&) = delete;
    ElementBase(ElementBase&&) = default;
    ElementBase& operator=(ElementBase&&) = default;

    //! Allocates M_/invM_/V_/invV_/Lift_/IntWeightLgl_ (zero-filled). Np_/Nfaces_/NfpTot_/Nv_
    //! must already be set by the concrete element's constructor before this
    //! is called (mirrors the Fortran source's ElementBase_Init, which reads
    //! elem%Np/elem%NfpTot to size the allocations).
    void AllocateBase(bool lumped_mat_flag);

    //! Copies the arrays above from the host to the device.
    void SyncToDeviceBase();

    void FillDeviceData(ElementBaseData<utility::DeviceSpace>& d) const;

    //! Sets M_ and invM_ from V_, or from IntWeightLgl_ if the mass matrix is lumped.
    void SetMassMat();

    std::size_t np() const { return Np_; }
    std::size_t nfpTot() const { return NfpTot_; }

    int Np_ = 0;
    int Nfaces_ = 0;
    int NfpTot_ = 0;
    int Nv_ = 0;
    bool lumped_mat_flag_ = false;

    utility::DualArray<Real> V_;
    utility::DualArray<Real> invV_;
    utility::DualArray<Real> M_;
    utility::DualArray<Real> invM_;
    utility::DualArray<Real> Lift_;
    utility::DualArray<Real> IntWeightLgl_;
};

//! Base for a 1D (line) reference element.
class ElementBase1D : public ElementBase {
public:
    int PolyOrder() const noexcept { return PolyOrder_; }
    int Nfp() const noexcept { return Nfp_; }

    //! Fmask(k, f) = the 0-based node index of the k-th node on face f (k in [0,Nfp), f in [0,Nfaces)).
    HostView<const int, 2> Fmask() const { return Fmask_.HostView<2>(nfp(), nfaces()); }
    HostView<const Real, 1> x1() const { return x1_.HostView<1>(np()); }
    //! Elementwise differential matrix for the x1 direction (Dx1 = M^-1 Sx1).
    HostView<const Real, 2> Dx1() const { return Dx1_.HostView<2>(np(), np()); }
    //! Elementwise stiffness matrix for the x1 direction.
    HostView<const Real, 2> Sx1() const { return Sx1_.HostView<2>(np(), np()); }

    //! Sizes and device views of all the arrays, including ElementBase's (valid once constructed).
    ElementBase1DData<utility::DeviceSpace> DeviceData() const;

protected:
    ElementBase1D() = default;

    //! Calls AllocateBase(), then allocates x1_/Fmask_/Dx1_/Sx1_. PolyOrder_/Nfp_
    //! (in addition to Np_/Nfaces_/NfpTot_/Nv_) must already be set.
    void AllocateBase1D(bool lumped_mat_flag);

    //! Copies every array (ElementBase's and the ones above) from the host to the device.
    void SyncToDevice1D();

    std::size_t nfp() const { return Nfp_; }
    std::size_t nfaces() const { return Nfaces_; }

    int PolyOrder_ = 0;
    int Nfp_ = 0;
    utility::DualArray<int> Fmask_;

    utility::DualArray<Real> x1_;
    utility::DualArray<Real> Dx1_;
    utility::DualArray<Real> Sx1_;
};

//! Base for a 2D reference element (tensor product of 1D LGL nodes; node
//! n = i + j*Nfp has the coordinates (x1, x2) = (pts(i), pts(j)), and the
//! modal basis l = p1 + p2*Nfp is P_p1(x1) P_p2(x2), normalized).
class ElementBase2D : public ElementBase {
public:
    int PolyOrder() const noexcept { return PolyOrder_; }
    int Nfp() const noexcept { return Nfp_; }

    //! Fmask(k, f) = the 0-based node index of the k-th node on face f.
    HostView<const int, 2> Fmask() const { return Fmask_.HostView<2>(nfp(), nfaces()); }
    HostView<const Real, 1> x1() const { return x1_.HostView<1>(np()); }
    HostView<const Real, 1> x2() const { return x2_.HostView<1>(np()); }
    //! Elementwise differential matrices (Dxi = M^-1 Sxi).
    HostView<const Real, 2> Dx1() const { return Dx1_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Dx2() const { return Dx2_.HostView<2>(np(), np()); }
    //! Elementwise stiffness matrices.
    HostView<const Real, 2> Sx1() const { return Sx1_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Sx2() const { return Sx2_.HostView<2>(np(), np()); }

    //! Sizes and device views of all the arrays, including ElementBase's (valid once constructed).
    ElementBase2DData<utility::DeviceSpace> DeviceData() const;

    //! Matrix (Np, elem_in.Np()) of the L2 projection of nodal values on
    //! elem_in onto this element (p-restriction: PolyOrder() <= elem_in.PolyOrder()).
    //! @throws std::invalid_argument if PolyOrder() > elem_in.PolyOrder() or out has a wrong shape.
    void GenL2ProjMat(const ElementBase2D& elem_in, HostView<Real, 2> out) const;
    //! Matrix (Np, elem_in.Np()) interpolating nodal values on elem_in onto
    //! this element (p-prolongation: PolyOrder() >= elem_in.PolyOrder(); the
    //! higher modes are zero).
    //! @throws std::invalid_argument if PolyOrder() < elem_in.PolyOrder() or out has a wrong shape.
    void GenInterpMat(const ElementBase2D& elem_in, HostView<Real, 2> out) const;
    //! Matrix (Np, Np) removing the modes of degree > poly_order_tr in either direction.
    //! @throws std::invalid_argument unless 0 <= poly_order_tr <= PolyOrder(), or if out has a wrong shape.
    void GenModalTruncationMat(int poly_order_tr, HostView<Real, 2> out) const;

protected:
    ElementBase2D() = default;

    //! Calls AllocateBase(), then allocates the arrays above. PolyOrder_/Nfp_
    //! (in addition to Np_/Nfaces_/NfpTot_/Nv_) must already be set.
    void AllocateBase2D(bool lumped_mat_flag);

    //! Copies every array (ElementBase's and the ones above) from the host to the device.
    void SyncToDevice2D();

    std::size_t nfp() const { return Nfp_; }
    std::size_t nfaces() const { return Nfaces_; }

    int PolyOrder_ = 0;
    int Nfp_ = 0;
    utility::DualArray<int> Fmask_;

    utility::DualArray<Real> x1_, x2_;
    utility::DualArray<Real> Dx1_, Dx2_;
    utility::DualArray<Real> Sx1_, Sx2_;

private:
    //! out = V * S * invV_in: copies the modes of degree <= pmax (in each
    //! direction) from elem_in to this element, the others are zero
    //! (Fortran: ElementBase2D_gen_NodalTransferMat).
    void GenNodalTransferMat(const ElementBase2D& elem_in, int pmax, HostView<Real, 2> out, const char* who) const;
};

//! Base for a 3D reference element: the tensor product of 1D LGL nodes with
//! order PolyOrder_h in the two horizontal directions (x1, x2) and
//! PolyOrder_v in the vertical direction (x3). Node n = i + j*Nnode_h1D +
//! k*Nnode_h1D^2 is at (pts_h(i), pts_h(j), pts_v(k)); the modal basis
//! l = p1 + p2*Nnode_h1D + p3*Nnode_h1D^2 is P_p1(x1) P_p2(x2) P_p3(x3), normalized.
//!
//! Faces: the Nfaces_h = 4 "horizontal" faces (lateral faces, whose normal is
//! horizontal; Nfp_h = Nnode_h1D*Nnode_v nodes each) come first, then the
//! Nfaces_v = 2 "vertical" faces (bottom and top; Nfp_v = Nnode_h1D^2 nodes each).
//! All index arrays hold 0-based indices.
class ElementBase3D : public ElementBase {
public:
    int PolyOrder_h() const noexcept { return PolyOrder_h_; }
    int Nnode_h1D() const noexcept { return Nnode_h1D_; }   //!< Number of nodes along a horizontal direction.
    int Nfaces_h() const noexcept { return Nfaces_h_; }     //!< Number of horizontal (lateral) faces.
    int Nfp_h() const noexcept { return Nfp_h_; }           //!< Number of nodes on a horizontal face.
    int PolyOrder_v() const noexcept { return PolyOrder_v_; }
    int Nnode_v() const noexcept { return Nnode_v_; }       //!< Number of nodes along the vertical direction.
    int Nfaces_v() const noexcept { return Nfaces_v_; }     //!< Number of vertical (bottom/top) faces.
    int Nfp_v() const noexcept { return Nfp_v_; }           //!< Number of nodes on a vertical face.

    //! Fmask_h(k, f): node index of the k-th node on horizontal face f.
    HostView<const int, 2> Fmask_h() const { return Fmask_h_.HostView<2>(nfp_h(), nfaces_h()); }
    //! Fmask_v(k, f): node index of the k-th node on vertical face f (0: bottom, 1: top).
    HostView<const int, 2> Fmask_v() const { return Fmask_v_.HostView<2>(nfp_v(), nfaces_v()); }
    //! Colmask(k, n2): node index of the k-th node of the vertical column at horizontal node n2.
    HostView<const int, 2> Colmask() const { return Colmask_.HostView<2>(nnode_v(), nfp_v()); }
    //! Hslice(n2, k): node index of horizontal node n2 on the k-th horizontal plane.
    HostView<const int, 2> Hslice() const { return Hslice_.HostView<2>(nfp_v(), nnode_v()); }
    //! IndexH2Dto3D(n): horizontal (2D) node index of node n.
    HostView<const int, 1> IndexH2Dto3D() const { return IndexH2Dto3D_.HostView<1>(np()); }
    //! IndexH2Dto3D_bnd(fp): horizontal (2D) node index of face node fp (fp in [0, NfpTot)).
    HostView<const int, 1> IndexH2Dto3D_bnd() const { return IndexH2Dto3D_bnd_.HostView<1>(nfpTot()); }
    //! IndexZ1Dto3D(n): vertical (1D) node index of node n.
    HostView<const int, 1> IndexZ1Dto3D() const { return IndexZ1Dto3D_.HostView<1>(np()); }

    HostView<const Real, 1> x1() const { return x1_.HostView<1>(np()); }
    HostView<const Real, 1> x2() const { return x2_.HostView<1>(np()); }
    HostView<const Real, 1> x3() const { return x3_.HostView<1>(np()); }
    //! Elementwise differential matrices (Dxi = M^-1 Sxi).
    HostView<const Real, 2> Dx1() const { return Dx1_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Dx2() const { return Dx2_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Dx3() const { return Dx3_.HostView<2>(np(), np()); }
    //! Elementwise stiffness matrices.
    HostView<const Real, 2> Sx1() const { return Sx1_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Sx2() const { return Sx2_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Sx3() const { return Sx3_.HostView<2>(np(), np()); }

    //! Sizes and device views of all the arrays, including ElementBase's (valid once constructed).
    ElementBase3DData<utility::DeviceSpace> DeviceData() const;

    //! FaceIntWeight (Nfaces, NfpTot): row f holds the LGL integration weights
    //! of face f at its own face nodes, and 0 elsewhere.
    //! @throws std::invalid_argument if out has a wrong shape.
    void GenFaceIntWeight(HostView<Real, 2> out) const;

    //! L2 projection (Np, elem_in.Np()) from elem_in (p-restriction: both orders <= elem_in's).
    //! @throws std::invalid_argument if an order of this element is higher than elem_in's, or out has a wrong shape.
    void GenL2ProjMat(const ElementBase3D& elem_in, HostView<Real, 2> out) const;
    //! Interpolation (Np, elem_in.Np()) from elem_in (p-prolongation: both orders >= elem_in's).
    //! @throws std::invalid_argument if an order of this element is lower than elem_in's, or out has a wrong shape.
    void GenInterpMat(const ElementBase3D& elem_in, HostView<Real, 2> out) const;
    //! Matrix (Np, Np) removing the modes of degree > poly_order_h_tr (horizontal) or > poly_order_v_tr (vertical).
    //! @throws std::invalid_argument unless 0 <= poly_order_h_tr <= PolyOrder_h() and
    //!         0 <= poly_order_v_tr <= PolyOrder_v(), or if out has a wrong shape.
    void GenModalTruncationMat(int poly_order_h_tr, int poly_order_v_tr, HostView<Real, 2> out) const;

protected:
    ElementBase3D() = default;

    //! Calls AllocateBase(), then allocates the arrays above. The sizes
    //! (PolyOrder_h_ ... Nfp_v_, and Np_/Nfaces_/NfpTot_/Nv_) must already be set.
    void AllocateBase3D(bool lumped_mat_flag);

    //! Copies every array (ElementBase's and the ones above) from the host to the device.
    void SyncToDevice3D();

    std::size_t nnode_h1D() const { return Nnode_h1D_; }
    std::size_t nnode_v() const { return Nnode_v_; }
    std::size_t nfaces_h() const { return Nfaces_h_; }
    std::size_t nfaces_v() const { return Nfaces_v_; }
    std::size_t nfp_h() const { return Nfp_h_; }
    std::size_t nfp_v() const { return Nfp_v_; }

    int PolyOrder_h_ = 0, Nnode_h1D_ = 0, Nfaces_h_ = 0, Nfp_h_ = 0;
    int PolyOrder_v_ = 0, Nnode_v_ = 0, Nfaces_v_ = 0, Nfp_v_ = 0;
    utility::DualArray<int> Fmask_h_, Fmask_v_;
    utility::DualArray<int> Colmask_, Hslice_;
    utility::DualArray<int> IndexH2Dto3D_, IndexH2Dto3D_bnd_, IndexZ1Dto3D_;

    utility::DualArray<Real> x1_, x2_, x3_;
    utility::DualArray<Real> Dx1_, Dx2_, Dx3_;
    utility::DualArray<Real> Sx1_, Sx2_, Sx3_;

private:
    //! out = V * S * invV_in: copies the modes of degree <= pmax_h (horizontal)
    //! and <= pmax_v (vertical) from elem_in, the others are zero
    //! (Fortran: ElementBase3D_gen_NodalTransferMat).
    void GenNodalTransferMat(const ElementBase3D& elem_in, int pmax_h, int pmax_v, HostView<Real, 2> out,
                             const char* who) const;
};

//! MassMat = inv(V V^T); InvMassMat = V V^T. Unlike the Fortran source
//! (where invMassMat is an optional output), this always computes and writes
//! both -- invMassMat is already computed as an internal step regardless of
//! whether the Fortran caller asks for it, so there is nothing to save by
//! making it optional (same simplification already applied to
//! LineElement::GenIntGaussLegendreIntrpMat's formerly-optional outputs).
//! @throws std::invalid_argument if V is not square, or mass_mat's/inv_mass_mat's shape doesn't match V's.
//! @throws std::runtime_error if V V^T is singular.
void ConstructMassMat(HostView<const Real, 2> V, HostView<Real, 2> mass_mat, HostView<Real, 2> inv_mass_mat);

//! StiffMat = InvMassMat * (MassMat * DMat)^T.
//! @throws std::invalid_argument on a shape mismatch between the arguments.
void ConstructStiffMat(HostView<const Real, 2> mass_mat, HostView<const Real, 2> inv_mass_mat,
                       HostView<const Real, 2> d_mat, HostView<Real, 2> stiff_mat);

//! The mass matrix of a face (Fortran: MassEdge) from its Vandermonde matrix V (Nfp, Nfp), or the
//! lumped one from its integration weights w (Nfp).
void ConstructFaceMassMat(bool lumped, HostView<const Real, 2> V, const std::vector<Real>& w,
                          HostView<Real, 2> mass_edge);

//! Emat(Fmask(:,f), is + f*Nfp : is + (f+1)*Nfp) = mass_edge for the faces f of Fmask (Nfp, number of the faces).
//! @param is index of the first node of these faces in the NfpTot face nodes.
void SetFacesOfEMat(HostView<const int, 2> Fmask, HostView<const Real, 2> mass_edge, int is, HostView<Real, 2> Emat);

//! LiftMat = InvMassMat * EMat.
//! @throws std::invalid_argument on a shape mismatch between the arguments.
void ConstructLiftMat(HostView<const Real, 2> inv_mass_mat, HostView<const Real, 2> e_mat,
                      HostView<Real, 2> lift_mat);

}  // namespace element
}  // namespace FElib
