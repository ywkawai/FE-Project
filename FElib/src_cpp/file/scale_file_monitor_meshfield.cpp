#include "scale_file_monitor_meshfield.hpp"

#include <type_traits>
#include <vector>

#include "utility/dual_array.hpp"
#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

// bind(C) routines in FElib/src/file/scale_cbind_file_monitor.F90
extern "C" {
void felib_cbind_monitor_setup(double dt);
void felib_cbind_monitor_set_dim(const char* dim_type, double total_area);
void felib_cbind_monitor_reg(const char* name, const char* desc, const char* unit, const char* dim_type,
                             int is_tendency, int* itemid);
void felib_cbind_monitor_put(int itemid, double total);
void felib_cbind_monitor_write(const char* memo, int nowstep);
void felib_cbind_monitor_finalize();
}

namespace FElib {
namespace file {

static_assert(std::is_same_v<Real, double>, "the C binding passes double");

namespace {

#ifdef _OPENACC
//! The integral of a field over the local meshes: the sums over the nodes of each element on the device,
//! then over the elements on the host (the field is up to date on the device only). The sums of all
//! local meshes are in one array, so that there is one allocation, one wait and one transfer.
//! The order of the summation in an element is not fixed (see ParallelForWithSums).
template <typename FieldT>
Real Integral(const FieldT& field)
{
    const int nmesh = field.LocalMeshNum();
    std::vector<std::size_t> offset(static_cast<std::size_t>(nmesh) + 1, 0);
    for (int n = 0; n < nmesh; ++n) {
        const auto i = static_cast<std::size_t>(n);
        offset[i + 1] = offset[i] + static_cast<std::size_t>(field.Mesh().LocalMesh(n).Ne());
    }
    const std::size_t ne_all = offset.back();
    utility::DualArray<Real> part(ne_all);
    const auto part_d = part.template DeviceView<1>(ne_all);
    for (int n = 0; n < nmesh; ++n) {
        const auto& lc = field.Mesh().LocalMesh(n);
        const std::size_t np = static_cast<std::size_t>(lc.RefElem().Np());
        const std::size_t ne = static_cast<std::size_t>(lc.Ne());
        const std::size_t os = offset[static_cast<std::size_t>(n)];
        const auto e = lc.RefElem().DeviceData();
        const auto m = lc.DeviceData();
        const auto val = field.Local(n).DeviceData().val;
        utility::ParallelForWithSums(
            np, ne,
            [=](std::size_t p, std::size_t ke, double& s, double&) {
                s = e.IntWeightLgl(p) * m.J(p, ke) * m.Gsqrt(p, ke) * val(p, ke);
            },
            [=](std::size_t p, std::size_t ke, double s, double) {
                if (p == 0) part_d(os + ke) = s;
            });
    }
    utility::Fence();
    part.UpdateHost();
    const auto part_h = part.template HostView<1>(ne_all);
    // the sum over the local meshes (FILE_monitor_meshfield_put2D/3D)
    Real total = 0.0;
    for (std::size_t n = 0; n + 1 < offset.size(); ++n) {
        Real total_lc = 0.0;
        for (std::size_t ke = offset[n]; ke < offset[n + 1]; ++ke) total_lc = total_lc + part_h(ke);
        total = total + total_lc;
    }
    return total;
}
#else
//! The integral of a field over a local mesh (Fortran cal_total_lc with field_val):
//! sum of IntWeight_lgl(p) * J(p,ke) * Gsqrt(p,ke) * val(p,ke). One running sum, element by element and
//! node by node, as in Fortran (with OpenMP, a reduction over the elements, also as in Fortran).
Real LocalMeshIntegral(const mesh::LocalMeshBase& lc, const data::LocalMeshFieldBase& field)
{
    const std::size_t np = static_cast<std::size_t>(lc.RefElem().Np());
    const std::size_t ne = static_cast<std::size_t>(lc.Ne());
    const auto w = lc.RefElem().IntWeightLgl();
    const auto J = lc.J();
    const auto G = lc.Gsqrt();
    const auto val = field.val();
    Real total = 0.0;
    FELIB_OMP(omp parallel for reduction(+ : total))
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) total = total + w(p) * J(p, ke) * G(p, ke) * val(p, ke);
    }
    return total;
}

template <typename FieldT>
Real Integral(const FieldT& field)
{
    // the sum over the local meshes (FILE_monitor_meshfield_put2D/3D)
    Real total = 0.0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        total = total + LocalMeshIntegral(field.Mesh().LocalMesh(n), field.Local(n));
    }
    return total;
}
#endif

//! The area or the volume of a local mesh (Fortran cal_total_lc without
//! field_val): the sum over the nodes of each element (Fortran sum), added
//! element by element. Computed on the host, as in Fortran.
Real LocalMeshMeasure(const mesh::LocalMeshBase& lc)
{
    const std::size_t np = static_cast<std::size_t>(lc.RefElem().Np());
    const std::size_t ne = static_cast<std::size_t>(lc.Ne());
    const auto w = lc.RefElem().IntWeightLgl();
    const auto J = lc.J();
    const auto G = lc.Gsqrt();
    Real total = 0.0;
    FELIB_OMP(omp parallel for reduction(+ : total))
    for (std::size_t ke = 0; ke < ne; ++ke) {
        Real s = 0.0;
        for (std::size_t p = 0; p < np; ++p) s = s + w(p) * J(p, ke) * G(p, ke);
        total = total + s;
    }
    return total;
}

template <typename MeshT>
Real Measure(const MeshT& mesh)
{
    // the sum over the local meshes (FILE_monitor_meshfield_set_dim2D/3D)
    Real total = 0.0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) total = total + LocalMeshMeasure(mesh.LocalMesh(n));
    return total;
}

}  // namespace

void FileMonitorMeshField::Setup(double dt) { felib_cbind_monitor_setup(dt); }

void FileMonitorMeshField::SetDim(const mesh::MeshBase2D& mesh, const std::string& dim_type)
{
    felib_cbind_monitor_set_dim(dim_type.c_str(), Measure(mesh));
}

void FileMonitorMeshField::SetDim(const mesh::MeshBase3D& mesh, const std::string& dim_type)
{
    felib_cbind_monitor_set_dim(dim_type.c_str(), Measure(mesh));
}

int FileMonitorMeshField::Reg(const std::string& name, const std::string& desc, const std::string& unit,
                              const std::string& dim_type, bool is_tendency)
{
    int itemid = -1;
    felib_cbind_monitor_reg(name.c_str(), desc.c_str(), unit.c_str(), dim_type.c_str(), is_tendency ? 1 : 0,
                            &itemid);
    return itemid;
}

void FileMonitorMeshField::Put(int itemid, const data::MeshField2D& field)
{
    if (itemid <= 0) return;
    felib_cbind_monitor_put(itemid, Integral(field));
}

void FileMonitorMeshField::Put(int itemid, const data::MeshField3D& field)
{
    if (itemid <= 0) return;
    felib_cbind_monitor_put(itemid, Integral(field));
}

void FileMonitorMeshField::Write(const std::string& memo, int nowstep)
{
    felib_cbind_monitor_write(memo.c_str(), nowstep);
}

void FileMonitorMeshField::Finalize() { felib_cbind_monitor_finalize(); }

Real FileMonitorMeshField::LocalIntegral(const data::MeshField2D& field) { return Integral(field); }
Real FileMonitorMeshField::LocalIntegral(const data::MeshField3D& field) { return Integral(field); }
Real FileMonitorMeshField::LocalMeasure(const mesh::MeshBase2D& mesh) { return Measure(mesh); }
Real FileMonitorMeshField::LocalMeasure(const mesh::MeshBase3D& mesh) { return Measure(mesh); }

}  // namespace file
}  // namespace FElib
