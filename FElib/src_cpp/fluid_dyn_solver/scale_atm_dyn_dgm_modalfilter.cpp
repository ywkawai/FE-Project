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

template void AtmDynModalFilter::Apply<element::ModalFilter3DTensorProd>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DTensorProd&, bool);
template void AtmDynModalFilter::Apply<element::ModalFilter3DGeneral>(
    LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&, LocalMeshField3D&,
    const element::ModalFilter3DGeneral&, bool);

}  // namespace fluid_dyn_solver
}  // namespace FElib
