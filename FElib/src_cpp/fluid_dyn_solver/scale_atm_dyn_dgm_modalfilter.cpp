#include "scale_atm_dyn_dgm_modalfilter.hpp"

#include <stdexcept>

#include "mesh/scale_localmesh_3d.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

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

    Reserve(np * ne);
    const auto in = in_.DeviceView<2>(np, ne);
    const auto out = out_.DeviceView<2>(np, ne);
    const auto work = work_.DeviceView<2>(np, ne);
    const Real* const gsqrt = lc.DeviceData().Gsqrt.data();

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
}

template <typename Filter>
void AtmDynModalFilter::ApplyTracer(LocalMeshField3D& QTRC, const LocalMeshField3D& DENS_hyd,
                                    const LocalMeshField3D& DDENS0, const LocalMeshField3D& DDENS, const Filter& filter)
{
    const mesh::LocalMesh3D& lc = QTRC.Mesh();
    const LocalMeshField3D* const fields[] = {&QTRC, &DENS_hyd, &DDENS0, &DDENS};
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != &lc || f->DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(
                "AtmDynModalFilter::ApplyTracer: the fields must be kNodesVal fields on one local mesh");
        }
    }
    const auto op = filter.DeviceOp();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem3D().Np()), ne = static_cast<std::size_t>(lc.Ne());
    if (op.Np() != np) {
        throw std::invalid_argument("AtmDynModalFilter::ApplyTracer: the filter does not match the element");
    }
    if (ne == 0) return;

    Reserve(np * ne);
    if (ref_.size() < np * ne) ref_ = utility::DualArray<Real>(np * ne);
    const auto in = in_.DeviceView<2>(np, ne);
    const auto out = out_.DeviceView<2>(np, ne);
    const auto work = work_.DeviceView<2>(np, ne);
    Real *const q = QTRC.DeviceData().val.data(), *const a = in.data(), *const ref = ref_.DeviceData();
    const Real* const o = out.data();
    const Real* const gsqrt = lc.DeviceData().Gsqrt.data();
    const Real* const w = lc.RefElem3D().DeviceData().IntWeightLgl.data();
    const Real* const dens_hyd = DENS_hyd.DeviceData().val.data();
    const Real* const ddens0 = DDENS0.DeviceData().val.data();
    const Real* const ddens = DDENS.DeviceData().val.data();

    utility::ParallelFor(ne, [=](std::size_t ke) {
        Real avg = 0.0;
        for (std::size_t p = 0; p < np; ++p) avg += w[p] * q[p + np * ke];
        avg *= 0.125;  // the volume of the reference element is 8
        for (std::size_t p = 0; p < np; ++p) {
            const std::size_t i = p + np * ke;
            ref[i] = gsqrt[i] * avg * (dens_hyd[i] + ddens[i] - ddens0[i]);
            a[i] = gsqrt[i] * (dens_hyd[i] + ddens0[i]) * q[i] - ref[i];
        }
    });
    element::ApplyModalFilter(op, utility::DeviceView<const Real, 2>(in), out, work);
    utility::ParallelFor(np * ne, [=](std::size_t i) {
        q[i] = (ref[i] + o[i]) / (gsqrt[i] * (dens_hyd[i] + ddens0[i]));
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
