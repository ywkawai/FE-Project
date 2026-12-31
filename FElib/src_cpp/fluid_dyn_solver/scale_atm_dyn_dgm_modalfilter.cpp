#include "scale_atm_dyn_dgm_modalfilter.hpp"

#include <algorithm>
#include <initializer_list>
#include <stdexcept>
#include <string>

#include "mesh/scale_localmesh_3d.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

namespace {

void CheckTracerFields(const char* who, std::initializer_list<const LocalMeshField3D*> fields)
{
    const mesh::LocalMesh3D* const m = &(*fields.begin())->Mesh();
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != m || f->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(std::string("AtmDynModalFilter::") + who +
                                        ": the fields must be kNodesVal fields on one local mesh");
        }
    }
}

}  // namespace

#ifndef _OPENACC
namespace {

//! The work arrays of a thread for one element (in, out, ref: np reals; work: 2 np).
struct HostWork {
    explicit HostWork(std::size_t np)
        : in(element::operation_detail::HostThreadBuffer(5 * np)), out(in + np), ref(in + 2 * np), work(in + 3 * np)
    {
    }
    Real *in, *out, *ref, *work;
};

//! c = a * b
inline void Multiply(std::size_t np, const Real* __restrict a, const Real* __restrict b, Real* __restrict c)
{
    FELIB_OMP_SIMD(omp simd)
    for (std::size_t p = 0; p < np; ++p) c[p] = a[p] * b[p];
}

//! c = a / b
inline void Divide(std::size_t np, const Real* __restrict a, const Real* __restrict b, Real* __restrict c)
{
    FELIB_OMP_SIMD(omp simd)
    for (std::size_t p = 0; p < np; ++p) c[p] = a[p] / b[p];
}

//! ApplyTracer, one element: the part that is not filtered (ref) and the rest (a).
inline void TracerToFilter(std::size_t np, const Real* __restrict w, const Real* __restrict gsqrt,
                           const Real* __restrict dens_hyd, const Real* __restrict ddens0,
                           const Real* __restrict ddens, const Real* __restrict q, Real* __restrict ref,
                           Real* __restrict a)
{
    Real avg = 0.0;
    for (std::size_t p = 0; p < np; ++p) avg += w[p] * q[p];
    avg *= 0.125;  // the volume of the reference element is 8
    FELIB_OMP_SIMD(omp simd)
    for (std::size_t p = 0; p < np; ++p) {
        ref[p] = gsqrt[p] * (dens_hyd[p] + ddens[p]) * avg;
        a[p] = gsqrt[p] * (dens_hyd[p] + ddens0[p]) * (q[p] - avg);
    }
}

//! ApplyTracer, one element: the filtered mixing ratio from ref and the filtered part o.
inline void TracerFromFilter(std::size_t np, const Real* __restrict gsqrt, const Real* __restrict dens_hyd,
                             const Real* __restrict ddens0, const Real* __restrict ref, const Real* __restrict o,
                             Real* __restrict q)
{
    FELIB_OMP_SIMD(omp simd)
    for (std::size_t p = 0; p < np; ++p) q[p] = (ref[p] + o[p]) / (gsqrt[p] * (dens_hyd[p] + ddens0[p]));
}

}  // namespace
#endif

void AtmDynModalFilter::AdjustTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd,
                                     const LocalMeshField3D& DDENS0, const LocalMeshField3D& DDENS)
{
    CheckTracerFields("AdjustTracer", {&QTRC, &DENS_hyd, &DDENS0, &DDENS});
    const mesh::LocalMesh3D& lc = QTRC.Mesh();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem3D().Np()), ne = static_cast<std::size_t>(lc.Ne());
    if (ne == 0) return;
    Real* const q = QTRC.DeviceData().val.data();
    const Real* const w = lc.RefElem3D().DeviceData().IntWeightLgl.data();
    const Real* const dens_hyd = DENS_hyd.DeviceData().val.data();
    const Real* const ddens0 = DDENS0.DeviceData().val.data();
    const Real* const ddens = DDENS.DeviceData().val.data();
    utility::ParallelForWithSums(
        np, ne, [=](std::size_t p, std::size_t ke, Real& sum, Real&) { sum = w[p] * q[p + np * ke]; },
        [=](std::size_t p, std::size_t ke, Real sum, Real) {
            const Real avg = 0.125 * sum;  // the volume of the reference element is 8
            const std::size_t i = p + np * ke;
            const Real dens0 = dens_hyd[i] + ddens0[i];
            q[i] = ((dens_hyd[i] + ddens[i]) * avg + dens0 * (q[i] - avg)) / dens0;
        });
    utility::Fence();
}

void AtmDynModalFilter::Reserve(std::size_t n)
{
    if (in_.size() < n) in_ = utility::DualArray<Real>(n);
    if (out_.size() < n) out_ = utility::DualArray<Real>(n);
    if (work_.size() < n) work_ = utility::DualArray<Real>(n);
}

template <typename Filter>
void AtmDynModalFilter::Apply(LocalMeshField3D& DDENS, LocalMeshField3D& MOMX, LocalMeshField3D& MOMY,
                              LocalMeshField3D& MOMZ, LocalMeshField3D& THERM, const Filter& filter,
                              bool do_weight_gsqrt)
{
    const mesh::LocalMesh3D& lc = DDENS.Mesh();
    LocalMeshField3D* const vars[] = {&DDENS, &MOMX, &MOMY, &MOMZ, &THERM};
    for (const LocalMeshField3D* f : vars) {
        if (&f->Mesh() != &lc || f->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(
                "AtmDynModalFilter::Apply: the fields must be kNodesVal fields on one local mesh");
        }
    }
    const auto op = filter.DeviceOp();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem3D().Np()), ne = static_cast<std::size_t>(lc.Ne());
    if (op.Np() != np) throw std::invalid_argument("AtmDynModalFilter::Apply: the filter does not match the element");
    if (ne == 0) return;

    const Real* const gsqrt = lc.DeviceData().Gsqrt.data();
#ifndef _OPENACC
    // On the host, element by element for the five variables, so that the fields are read and
    // written once and the work arrays stay in the cache (as in Fortran).
    Real* const q[] = {DDENS.DeviceData().val.data(), MOMX.DeviceData().val.data(), MOMY.DeviceData().val.data(),
                       MOMZ.DeviceData().val.data(), THERM.DeviceData().val.data()};
    element::DispatchExtents(op, [&](const auto& o) {
        FELIB_OMP(omp parallel)
        {
            const HostWork w(o.Np());
            FELIB_OMP(omp for)
            for (std::size_t ke = 0; ke < ne; ++ke) {
                const Real* const g = gsqrt + o.Np() * ke;
                for (Real* const qv : q) {
                    Real* const qe = qv + o.Np() * ke;
                    if (do_weight_gsqrt) {
                        Multiply(o.Np(), g, qe, w.in);
                        element::operation_detail::ModalFilterElementHost(o, w.in, w.work, w.out);
                        Divide(o.Np(), w.out, g, qe);
                    } else {
                        element::operation_detail::ModalFilterElementHost(o, qe, w.work, w.out);
                        std::copy(w.out, w.out + o.Np(), qe);
                    }
                }
            }
        }
    });
#else
    Reserve(np * ne);
    const auto in = in_.DeviceView<2>(np, ne);
    const auto out = out_.DeviceView<2>(np, ne);
    const auto work = work_.DeviceView<2>(np, ne);

    for (LocalMeshField3D* f : vars) {
        Real* const q = f->DeviceData().val.data();
        utility::DeviceView<const Real, 2> src(q, np, ne);  // the interior elements
        if (do_weight_gsqrt) {
            Real* const w = in.data();
            utility::ParallelFor(np * ne, [=](std::size_t i) { w[i] = gsqrt[i] * q[i]; });
            src = in;
        }
        element::ApplyModalFilter(op, src, out, work);
        const Real* const o = out.data();
        if (do_weight_gsqrt) {
            utility::ParallelFor(np * ne, [=](std::size_t i) { q[i] = o[i] / gsqrt[i]; });
        } else {
            utility::ParallelFor(np * ne, [=](std::size_t i) { q[i] = o[i]; });
        }
    }
    utility::Fence();
#endif
}

template <typename Filter>
void AtmDynModalFilter::ApplyTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd,
                                    const LocalMeshField3D& DDENS0, const LocalMeshField3D& DDENS, const Filter& filter)
{
    const mesh::LocalMesh3D& lc = QTRC.Mesh();
    CheckTracerFields("ApplyTracer", {&QTRC, &DENS_hyd, &DDENS0, &DDENS});
    const auto op = filter.DeviceOp();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem3D().Np()), ne = static_cast<std::size_t>(lc.Ne());
    if (op.Np() != np) {
        throw std::invalid_argument("AtmDynModalFilter::ApplyTracer: the filter does not match the element");
    }
    if (ne == 0) return;

    Real* const q = QTRC.DeviceData().val.data();
    const Real* const gsqrt = lc.DeviceData().Gsqrt.data();
    const Real* const w = lc.RefElem3D().DeviceData().IntWeightLgl.data();
    const Real* const dens_hyd = DENS_hyd.DeviceData().val.data();
    const Real* const ddens0 = DDENS0.DeviceData().val.data();
    const Real* const ddens = DDENS.DeviceData().val.data();

#ifndef _OPENACC
    element::DispatchExtents(op, [&](const auto& o) {  // element by element, as in Apply
        FELIB_OMP(omp parallel)
        {
            const HostWork b(o.Np());
            FELIB_OMP(omp for)
            for (std::size_t ke = 0; ke < ne; ++ke) {
                const std::size_t i0 = o.Np() * ke;
                TracerToFilter(o.Np(), w, gsqrt + i0, dens_hyd + i0, ddens0 + i0, ddens + i0, q + i0, b.ref, b.in);
                element::operation_detail::ModalFilterElementHost(o, b.in, b.work, b.out);
                TracerFromFilter(o.Np(), gsqrt + i0, dens_hyd + i0, ddens0 + i0, b.ref, b.out, q + i0);
            }
        }
    });
#else
    Reserve(np * ne);
    if (ref_.size() < np * ne) ref_ = utility::DualArray<Real>(np * ne);
    const auto in = in_.DeviceView<2>(np, ne);
    const auto out = out_.DeviceView<2>(np, ne);
    const auto work = work_.DeviceView<2>(np, ne);
    Real *const a = in.data(), *const ref = ref_.DeviceData();
    const Real* const o = out.data();
    utility::ParallelForWithSums(
        np, ne, [=](std::size_t p, std::size_t ke, Real& sum, Real&) { sum = w[p] * q[p + np * ke]; },
        [=](std::size_t p, std::size_t ke, Real sum, Real) {
            const Real avg = 0.125 * sum;  // the volume of the reference element is 8
            const std::size_t i = p + np * ke;
            ref[i] = gsqrt[i] * (dens_hyd[i] + ddens[i]) * avg;
            a[i] = gsqrt[i] * (dens_hyd[i] + ddens0[i]) * (q[i] - avg);
        });
    element::ApplyModalFilter(op, utility::DeviceView<const Real, 2>(in), out, work);
    utility::ParallelFor(np * ne, [=](std::size_t i) {
        q[i] = (ref[i] + o[i]) / (gsqrt[i] * (dens_hyd[i] + ddens0[i]));
    });
    utility::Fence();
#endif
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
