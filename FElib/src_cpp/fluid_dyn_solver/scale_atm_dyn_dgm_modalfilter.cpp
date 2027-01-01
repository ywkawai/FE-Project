#include "scale_atm_dyn_dgm_modalfilter.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using std::size_t;

namespace {

template <typename DeviceOp>
void CheckFilter(const std::string& caller, const DeviceOp& op, size_t Np)
{
    if (op.Np() != Np) throw std::invalid_argument(caller + ": the filter does not match the element");
}

//! The fields of ApplyTracer, and the formulas at node i of them as 1D arrays.
struct TracerFilterFields {
    Real* QTRC;
    const Real *DENS_hyd, *DDENS0, *DDENS;
    const Real* Gsqrt;
    const Real* IntWeight_lgl;  //!< (Np)

    Real Weight(size_t i) const { return Gsqrt[i] * (DENS_hyd[i] + DDENS0[i]); }
    //! The part that is not filtered: the mean of the element with the density after the filter.
    Real GsqrtRHOQ_ref(size_t i, Real qtrc_avg) const { return Gsqrt[i] * (DENS_hyd[i] + DDENS[i]) * qtrc_avg; }
    //! The part that is filtered: the deviation from the mean.
    Real GsqrtRHOQ_dev(size_t i, Real qtrc_avg) const { return Weight(i) * (QTRC[i] - qtrc_avg); }
};
TracerFilterFields GetTracerFilterFields(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd,
                                         const LocalMeshField3D& DDENS0, const LocalMeshField3D& DDENS)
{
    const mesh::LocalMesh3D& lmesh = QTRC.Mesh();
    return {QTRC.DeviceVal().data(),   DENS_hyd.DeviceVal().data(),
            DDENS0.DeviceVal().data(), DDENS.DeviceVal().data(),
            lmesh.DeviceData().Gsqrt.data(), lmesh.RefElem3D().DeviceData().IntWeightLgl.data()};
}

constexpr Real kRElemVolume = 0.125;  //!< 1 / the volume of the reference element (8)

}  // namespace

// ---------------------------------------------------------------------------
// Host: element by element, so that the fields are read and written once and the
// work arrays stay in the cache (as in Fortran)
// ---------------------------------------------------------------------------
#ifndef _OPENACC
namespace {

//! The work arrays of a thread for one element.
struct HostWork {
    explicit HostWork(size_t Np)
        : tmp(element::operation_detail::HostThreadBuffer(5 * Np)), tmp_out(tmp + Np), ref(tmp + 2 * Np),
          work(tmp + 3 * Np)
    {
    }
    Real *tmp, *tmp_out, *ref;  //!< (Np)
    Real* work;                 //!< (2 Np)
};

//! Calls func(op, work, ke) for every element. op is the operator with the extents known at compile time.
template <typename DeviceOp, typename Func>
void ForEachElement(const DeviceOp& device_op, size_t Ne, Func func)
{
    element::DispatchExtents(device_op, [&](const auto& op) {
        FELIB_OMP(omp parallel)
        {
            const HostWork work(op.Np());
            FELIB_OMP(omp for)
            for (size_t ke = 0; ke < Ne; ++ke) func(op, work, ke);
        }
    });
}

//! c = a * b
inline void Multiply(size_t Np, const Real* __restrict a, const Real* __restrict b, Real* __restrict c)
{
    FELIB_OMP_SIMD(omp simd)
    for (size_t p = 0; p < Np; ++p) c[p] = a[p] * b[p];
}

//! c = a / b
inline void Divide(size_t Np, const Real* __restrict a, const Real* __restrict b, Real* __restrict c)
{
    FELIB_OMP_SIMD(omp simd)
    for (size_t p = 0; p < Np; ++p) c[p] = a[p] / b[p];
}

//! Filters a variable var (Np) of one element, with the weight Gsqrt if do_weight_gsqrt.
template <typename Op>
inline void FilterElement(const Op& op, const HostWork& w, const Real* Gsqrt, bool do_weight_gsqrt, Real* var)
{
    if (do_weight_gsqrt) {
        Multiply(op.Np(), Gsqrt, var, w.tmp);
        element::operation_detail::ModalFilterElementHost(op, w.tmp, w.work, w.tmp_out);
        Divide(op.Np(), w.tmp_out, Gsqrt, var);
    } else {
        element::operation_detail::ModalFilterElementHost(op, var, w.work, w.tmp_out);
        std::copy(w.tmp_out, w.tmp_out + op.Np(), var);
    }
}

//! ApplyTracer for one element, whose first node is i0. f is passed by value: through a reference, the compiler
//! would read its pointers again after every store.
template <typename Op>
inline void FilterTracerElement(const Op& op, const HostWork& w, TracerFilterFields f, size_t i0)
{
    const size_t Np = op.Np();
    Real *const __restrict ref = w.ref, *const __restrict tmp = w.tmp;
    const Real* const __restrict tmp_out = w.tmp_out;

    Real qtrc_avg = 0.0;
    for (size_t p = 0; p < Np; ++p) qtrc_avg += f.IntWeight_lgl[p] * f.QTRC[i0 + p];
    qtrc_avg *= kRElemVolume;

    FELIB_OMP_SIMD(omp simd)
    for (size_t p = 0; p < Np; ++p) {
        ref[p] = f.GsqrtRHOQ_ref(i0 + p, qtrc_avg);
        tmp[p] = f.GsqrtRHOQ_dev(i0 + p, qtrc_avg);
    }
    element::operation_detail::ModalFilterElementHost(op, w.tmp, w.work, w.tmp_out);
    FELIB_OMP_SIMD(omp simd)
    for (size_t p = 0; p < Np; ++p) f.QTRC[i0 + p] = (ref[p] + tmp_out[p]) / f.Weight(i0 + p);
}

}  // namespace
#endif

// ---------------------------------------------------------------------------
// Dynamical core
// ---------------------------------------------------------------------------

template <typename Filter>
void AtmDynModalFilter::Apply(LocalMeshField3D& DDENS, LocalMeshField3D& MOMX, LocalMeshField3D& MOMY,
                              LocalMeshField3D& MOMZ, LocalMeshField3D& THERM, const Filter& filter,
                              bool do_weight_gsqrt)
{
    nonhydro3d::CheckFields("AtmDynModalFilter::Apply", {&DDENS, &MOMX, &MOMY, &MOMZ, &THERM});
    const mesh::LocalMesh3D& lmesh = DDENS.Mesh();
    const size_t Np = lmesh.RefElem3D().Np(), Ne = lmesh.Ne();
    const auto device_op = filter.DeviceOp();
    CheckFilter("AtmDynModalFilter::Apply", device_op, Np);
    if (Ne == 0) return;

    const Real* const Gsqrt = lmesh.DeviceData().Gsqrt.data();
    Real* const vars[] = {DDENS.DeviceVal().data(), MOMX.DeviceVal().data(), MOMY.DeviceVal().data(),
                          MOMZ.DeviceVal().data(), THERM.DeviceVal().data()};
#ifndef _OPENACC
    ForEachElement(device_op, Ne, [&](const auto& op, const HostWork& work, size_t ke) {
        const size_t i0 = op.Np() * ke;
        for (Real* const var : vars) FilterElement(op, work, Gsqrt + i0, do_weight_gsqrt, var + i0);
    });
#else
    const auto tmp = nonhydro3d::ReserveView<2>(tmp_, Np, Ne);
    const auto tmp_out = nonhydro3d::ReserveView<2>(tmp_out_, Np, Ne);
    const auto work = nonhydro3d::ReserveView<2>(work_, Np, Ne);
    Real* const in = tmp.data();
    const Real* const out = tmp_out.data();
    for (Real* const var : vars) {
        if (do_weight_gsqrt) {
            utility::ParallelFor(Np * Ne, [=](size_t i) { in[i] = Gsqrt[i] * var[i]; });
            element::ApplyModalFilter(device_op, nonhydro3d::ConstView2D(tmp), tmp_out, work);
            utility::ParallelFor(Np * Ne, [=](size_t i) { var[i] = out[i] / Gsqrt[i]; });
        } else {
            element::ApplyModalFilter(device_op, nonhydro3d::ConstView2D(var, Np, Ne), tmp_out, work);
            utility::ParallelFor(Np * Ne, [=](size_t i) { var[i] = out[i]; });
        }
    }
    utility::Fence();
#endif
}

// ---------------------------------------------------------------------------
// Tracers
// ---------------------------------------------------------------------------

template <typename Filter>
void AtmDynModalFilter::ApplyTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd,
                                    const LocalMeshField3D& DDENS0, const LocalMeshField3D& DDENS, const Filter& filter)
{
    nonhydro3d::CheckFields("AtmDynModalFilter::ApplyTracer", {&QTRC, &DENS_hyd, &DDENS0, &DDENS});
    const size_t Np = QTRC.Mesh().RefElem3D().Np(), Ne = QTRC.Mesh().Ne();
    const auto device_op = filter.DeviceOp();
    CheckFilter("AtmDynModalFilter::ApplyTracer", device_op, Np);
    if (Ne == 0) return;

    const TracerFilterFields f = GetTracerFilterFields(QTRC, DENS_hyd, DDENS0, DDENS);
#ifndef _OPENACC
    ForEachElement(device_op, Ne, [&](const auto& op, const HostWork& work, size_t ke) {
        FilterTracerElement(op, work, f, op.Np() * ke);
    });
#else
    const auto tmp = nonhydro3d::ReserveView<2>(tmp_, Np, Ne);
    const auto tmp_out = nonhydro3d::ReserveView<2>(tmp_out_, Np, Ne);
    const auto work = nonhydro3d::ReserveView<2>(work_, Np, Ne);
    const auto ref = nonhydro3d::ReserveView<2>(ref_, Np, Ne);
    utility::ParallelForWithSums(
        Np, Ne, [=](size_t p, size_t ke, Real& sum, Real&) { sum = f.IntWeight_lgl[p] * f.QTRC[p + Np * ke]; },
        [=](size_t p, size_t ke, Real sum, Real) {
            const Real qtrc_avg = kRElemVolume * sum;
            ref(p, ke) = f.GsqrtRHOQ_ref(p + Np * ke, qtrc_avg);
            tmp(p, ke) = f.GsqrtRHOQ_dev(p + Np * ke, qtrc_avg);
        });
    element::ApplyModalFilter(device_op, nonhydro3d::ConstView2D(tmp), tmp_out, work);
    utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
        const size_t i = p + Np * ke;
        f.QTRC[i] = (ref(p, ke) + tmp_out(p, ke)) / f.Weight(i);
    });
    utility::Fence();
#endif
}

void AtmDynModalFilter::AdjustTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd,
                                     const LocalMeshField3D& DDENS0, const LocalMeshField3D& DDENS)
{
    nonhydro3d::CheckFields("AtmDynModalFilter::AdjustTracer", {&QTRC, &DENS_hyd, &DDENS0, &DDENS});
    const size_t Np = QTRC.Mesh().RefElem3D().Np(), Ne = QTRC.Mesh().Ne();
    if (Ne == 0) return;

    const TracerFilterFields f = GetTracerFilterFields(QTRC, DENS_hyd, DDENS0, DDENS);
    utility::ParallelForWithSums(
        Np, Ne, [=](size_t p, size_t ke, Real& sum, Real&) { sum = f.IntWeight_lgl[p] * f.QTRC[p + Np * ke]; },
        [=](size_t p, size_t ke, Real sum, Real) {
            const size_t i = p + Np * ke;
            const Real qtrc_avg = kRElemVolume * sum;
            // ApplyTracer without the filter; Gsqrt cancels.
            const Real DENS0 = f.DENS_hyd[i] + f.DDENS0[i], DENS = f.DENS_hyd[i] + f.DDENS[i];
            f.QTRC[i] = (DENS * qtrc_avg + DENS0 * (f.QTRC[i] - qtrc_avg)) / DENS0;
        });
    utility::Fence();
}

template void AtmDynModalFilter::Apply<element::ModalFilter3DTensorProd>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DTensorProd&, bool);
template void AtmDynModalFilter::Apply<element::ModalFilter3DGeneral>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DGeneral&, bool);
template void AtmDynModalFilter::ApplyTracer<element::ModalFilter3DTensorProd>(
    LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ModalFilter3DTensorProd&);
template void AtmDynModalFilter::ApplyTracer<element::ModalFilter3DGeneral>(
    LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&, const LocalMeshField3D&,
    const element::ModalFilter3DGeneral&);

}  // namespace fluid_dyn_solver
}  // namespace FElib
