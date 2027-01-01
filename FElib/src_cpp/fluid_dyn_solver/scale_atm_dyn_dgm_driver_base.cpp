#include "scale_atm_dyn_dgm_driver_base.hpp"

#include <array>
#include <stdexcept>

#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using std::size_t;

void SetupModalFilter(ModalFilterVariant& filter, ElemOpRef op, const mesh::MeshBase3D& mesh,
                      const element::ModalFilterParams& mf_h, const element::ModalFilterParams& mf_v)
{
    std::visit(
        [&](const auto* elem_op) {
            using Filter = ModalFilterOf<std::decay_t<decltype(*elem_op)>>;
            filter.template emplace<Filter>(mesh.RefElem3D(), mf_h, mf_v);
        },
        op);
}

void CheckDriverArgs(const std::string& caller, const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                     ElemOpRef op, double dt)
{
    if (!(dt > 0.0)) throw std::invalid_argument(caller + ": dt must be positive");
    CheckDriverArgs(caller, proc, mesh, op);
}

void CheckDriverArgs(const std::string& caller, const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                     ElemOpRef op)
{
    const auto require = [&](bool ok, const char* msg) {
        if (!ok) throw std::invalid_argument(caller + ": " + msg);
    };
    require(proc.comm != MPI_COMM_NULL && proc.nprocs == mesh.PrcNum() && proc.myrank == mesh.PrcMyrank(),
            "the process context does not match the mesh (nprocs, myrank)");
    std::visit(
        [&](const auto* elem_op) {
            require(elem_op != nullptr, "the element operation is null");
            const size_t Np = mesh.RefElem3D().Np(), NfpTot = mesh.RefElem3D().NfpTot();
            const auto device_op = elem_op->DeviceOp();
            require(device_op.Np() == Np && device_op.NfpTot() == NfpTot,
                    "the element operation does not match the element");
        },
        op);
}

std::vector<common::TimeIntRK<2>> MakeTimeInt(const std::string& tint_type, double dt, int var_num,
                                              const mesh::MeshBase3D& mesh)
{
    std::vector<common::TimeIntRK<2>> tint;
    tint.reserve(mesh.LocalMeshNum());
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const size_t Np = mesh.RefElem3D().Np(), NeA = mesh.LocalMesh(n).NeA();
        tint.emplace_back(tint_type, dt, var_num, std::array<size_t, 2>{Np, NeA});
    }
    return tint;
}

common::BoxRange<2> InteriorNodes(const mesh::MeshBase3D& mesh, int n)
{
    const size_t Np = mesh.RefElem3D().Np(), Ne = mesh.LocalMesh(n).Ne();
    return {{0, 0}, {Np, Ne}};
}

void CopyInterior(MeshField3D& dst, const MeshField3D& src, int n)
{
    const mesh::LocalMesh3D& lmesh = src.Mesh().LocalMesh(n);
    const auto out = dst.Local(n).DeviceVal();
    const utility::DeviceView<const double, 2> in = src.Local(n).DeviceVal();
    utility::ParallelFor(lmesh.RefElem3D().Np(), lmesh.Ne(), [=](size_t p, size_t ke) { out(p, ke) = in(p, ke); });
}

void ExchangeHalo(data::MeshFieldCommBase& comm, const std::vector<data::MeshFieldBase*>& fields)
{
    comm.Put({fields.begin(), fields.end()}, 0);
    comm.Exchange();
    comm.Get(fields, 0);
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
