/*
 * @par Description
 * See mesh_params.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "admin/mesh_params.hpp"

#include <stdexcept>

namespace ScaleDG {

using namespace FElib;

namespace {

[[noreturn]] void Invalid(const MeshNamelist& nml, const std::string& msg)
{
    throw std::invalid_argument(nml.group + ": " + msg);
}

//! Reads vars and the parameters common to the two modes, and checks the latter.
void ReadCommon(const std::string& conf, const MeshNamelist& nml, common::NamelistVars vars, MeshParams& p)
{
#define NML(v) {#v, p.v}
    vars.insert(vars.end(), {NML(dom_zmin), NML(dom_zmax), NML(FZ), NML(isPeriodicZ), NML(NeZ), NML(PolyOrder_h),
                             NML(PolyOrder_v), NML(LumpedMassMatFlag), NML(Element_operation_type),
                             NML(SpMV_storage_format), NML(TOPO_IN_BASENAME), NML(TOPO_IN_VARNAME),
                             NML(VERTICAL_COORD_NAME), NML(COMM_USE_MPI_PC), NML(COMM_USE_MPI_PC_FUJITSU_EXT)});
#undef NML
    common::ReadNamelist(conf, nml.group, vars, nml.log_label);
    if (!p.FZ.empty()) {
        if (p.FZ.size() < static_cast<std::size_t>(p.NeZ) + 1) Invalid(nml, "FZ must have NeZ+1 values");
        p.FZ.resize(static_cast<std::size_t>(p.NeZ) + 1);
    }
    if (p.Element_operation_type != "TensorProd3D" && p.Element_operation_type != "General") {
        Invalid(nml, "unknown Element_operation_type " + p.Element_operation_type);
    }
}

}  // namespace

MeshParamsRM ReadMeshParamsRM(const std::string& conf, const MeshNamelist& nml, int nprocs)
{
    MeshParamsRM p;
#define NML(v) {#v, p.v}
    ReadCommon(conf, nml, {NML(dom_xmin), NML(dom_xmax), NML(dom_ymin), NML(dom_ymax), NML(isPeriodicX),
                           NML(isPeriodicY), NML(NeX), NML(NeY), NML(NprcX), NML(NprcY)}, p);
#undef NML
    if (p.NprcX * p.NprcY != nprocs) Invalid(nml, "NprcX * NprcY must be the number of processes");
    return p;
}

MeshParamsGM ReadMeshParamsGM(const std::string& conf, const MeshNamelist& nml, int nprocs)
{
    MeshParamsGM p;
#define NML(v) {#v, p.v}
    ReadCommon(conf, nml, {{nml.shallow_flag.c_str(), p.shallow_approx}, NML(NeGX), NML(NeGY), NML(NLocalMeshPerPrc),
                           NML(Nprc)}, p);
#undef NML
    if (!p.shallow_approx) Invalid(nml, nml.shallow_flag + " = .false. is not supported");
    if (p.isPeriodicZ) Invalid(nml, "isPeriodicZ is not supported on the sphere");
    if (p.Nprc != nprocs) Invalid(nml, "Nprc must be the number of processes");
    return p;
}

mesh::MeshCubeDom3D MakeMesh(const MeshParamsRM& p, const element::HexahedralElement& elem,
                             const common::ProcContext& proc)
{
    return mesh::MeshCubeDom3D(p.NprcX * p.NeX, p.NprcY * p.NeY, p.NeZ, p.dom_xmin, p.dom_xmax, p.dom_ymin, p.dom_ymax,
                               p.dom_zmin, p.dom_zmax, p.isPeriodicX, p.isPeriodicY, p.isPeriodicZ, elem, 1, p.NprcX,
                               p.NprcY, proc.nprocs, proc.myrank, p.FZ);
}

mesh::MeshCubedSphereDom3D MakeMesh(const MeshParamsGM& p, const element::HexahedralElement& elem,
                                    const common::ProcContext& proc)
{
    return mesh::MeshCubedSphereDom3D(p.NeGX, p.NeGY, p.NeZ, common::Const().RADIUS, p.dom_zmin, p.dom_zmax, elem,
                                      p.NLocalMeshPerPrc, proc.nprocs, proc.myrank, p.FZ);
}

}  // namespace ScaleDG
