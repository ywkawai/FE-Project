/*
 * @par Description
 * Base classes for finite elements. FElib/src/element/scale_element_base.F90
 * uses Fortran type extension (ElementBase <- ElementBase1D/2D/3D); this is
 * the first FElib C++ module that needs a real class hierarchy rather than a
 * single class or a free-function namespace.
 *
 * Only ElementBase and ElementBase1D are ported so far -- the part needed by
 * FElib/src_cpp/element/scale_element_line.hpp's LineElement.
 * ElementBase2D/ElementBase3D (and their L2-projection / interpolation /
 * modal-truncation machinery) are not ported yet: with no concrete 2D/3D
 * element (Quadrilateral/Hexahedral) implemented, there is nothing to
 * exercise or test them against. See PORTING_STATUS.md.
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
 *  - The owned matrices/arrays are `protected` data (not private-plus-a
 *    separate mutable-accessor pair): only this class family's own
 *    construction code (e.g. LineElement's element-construction step) ever
 *    writes to them, exactly as in the Fortran source, so protected direct
 *    access costs nothing extra at runtime while keeping the data closed to
 *    unrelated external code.
 *  - All arrays are utility::DualArray, present on the host and the device
 *    like the Fortran version's `!$acc enter data` of the element arrays.
 *    The construction code fills the host copies, then the concrete
 *    element's Init() copies everything to the device (SyncToDevice*()).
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
    utility::View<const Real, 2, MemSpace> V;             //< (Np, Np)
    utility::View<const Real, 2, MemSpace> invV;          //< (Np, Np)
    utility::View<const Real, 2, MemSpace> M;             //< (Np, Np)
    utility::View<const Real, 2, MemSpace> invM;          //< (Np, Np)
    utility::View<const Real, 2, MemSpace> Lift;          //< (Np, NfpTot)
    utility::View<const Real, 1, MemSpace> IntWeightLgl;  //< (Np)
};

//! ElementBaseData plus the arrays of an ElementBase1D.
template <typename MemSpace>
struct ElementBase1DData : ElementBaseData<MemSpace> {
    std::size_t PolyOrder = 0;
    std::size_t Nfp = 0;
    utility::View<const int, 2, MemSpace> Fmask;   //< (Nfp, Nfaces), 0-based node indices
    utility::View<const Real, 1, MemSpace> x1;     //< (Np)
    utility::View<const Real, 2, MemSpace> Dx1;    //< (Np, Np)
    utility::View<const Real, 2, MemSpace> Sx1;    //< (Np, Np)
};

//! Common base for every finite element: the Vandermonde matrix and the
//! matrices/weights derived from it (mass, lift, LGL integration weights).
class ElementBase {
public:
    virtual ~ElementBase() = default;

    int Np() const noexcept { return Np_; }             //< Number of nodes within the element.
    int Nfaces() const noexcept { return Nfaces_; }      //< Number of faces.
    int NfpTot() const noexcept { return NfpTot_; }       //< Total number of nodes on faces.
    int Nv() const noexcept { return Nv_; }              //< Number of vertices.
    bool IsLumpedMatrix() const noexcept { return lumped_mat_flag_; }

    HostView<const Real, 2> V() const { return V_.HostView<2>(np(), np()); }
    HostView<const Real, 2> InvV() const { return invV_.HostView<2>(np(), np()); }
    HostView<const Real, 2> M() const { return M_.HostView<2>(np(), np()); }
    HostView<const Real, 2> InvM() const { return invM_.HostView<2>(np(), np()); }
    HostView<const Real, 2> Lift() const { return Lift_.HostView<2>(np(), nfpTot()); }
    HostView<const Real, 1> IntWeightLgl() const { return IntWeightLgl_.HostView<1>(np()); }

    //! Sizes and device views of the arrays (valid after Init()).
    ElementBaseData<utility::DeviceSpace> DeviceData() const;

protected:
    ElementBase() = default;
    ElementBase(const ElementBase&) = delete;
    ElementBase& operator=(const ElementBase&) = delete;
    ElementBase(ElementBase&&) = default;
    ElementBase& operator=(ElementBase&&) = default;

    //! Allocates M_/invM_/V_/invV_/Lift_/IntWeightLgl_ (zero-filled). Np_/Nfaces_/NfpTot_/Nv_
    //! must already be set by the concrete element's own Init() before this
    //! is called (mirrors the Fortran source's ElementBase_Init, which reads
    //! elem%Np/elem%NfpTot to size the allocations).
    void InitBase(bool lumped_mat_flag);

    //! Copies the arrays above from the host to the device.
    void SyncToDeviceBase();

    void FillDeviceData(ElementBaseData<utility::DeviceSpace>& d) const;

    std::size_t np() const { return static_cast<std::size_t>(Np_); }
    std::size_t nfpTot() const { return static_cast<std::size_t>(NfpTot_); }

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

    //! Sizes and device views of all the arrays, including ElementBase's (valid after Init()).
    ElementBase1DData<utility::DeviceSpace> DeviceData() const;

protected:
    ElementBase1D() = default;

    //! Calls InitBase(), then allocates x1_/Fmask_/Dx1_/Sx1_. PolyOrder_/Nfp_
    //! (in addition to Np_/Nfaces_/NfpTot_/Nv_) must already be set.
    void InitBase1D(bool lumped_mat_flag);

    //! Copies every array (ElementBase's and the ones above) from the host to the device.
    void SyncToDevice1D();

    std::size_t nfp() const { return static_cast<std::size_t>(Nfp_); }
    std::size_t nfaces() const { return static_cast<std::size_t>(Nfaces_); }

    int PolyOrder_ = 0;
    int Nfp_ = 0;
    utility::DualArray<int> Fmask_;

    utility::DualArray<Real> x1_;
    utility::DualArray<Real> Dx1_;
    utility::DualArray<Real> Sx1_;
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

//! LiftMat = InvMassMat * EMat.
//! @throws std::invalid_argument on a shape mismatch between the arguments.
void ConstructLiftMat(HostView<const Real, 2> inv_mass_mat, HostView<const Real, 2> e_mat,
                      HostView<Real, 2> lift_mat);

}  // namespace element
}  // namespace FElib
