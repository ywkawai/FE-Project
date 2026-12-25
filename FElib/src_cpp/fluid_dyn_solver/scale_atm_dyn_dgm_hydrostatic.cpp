#include "scale_atm_dyn_dgm_hydrostatic.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "common/scale_const.hpp"
#include "mesh/scale_localmesh_3d.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"
#include "utility/simd_math.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace hydrostatic {

namespace {

void CheckFields(const char* who, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd)
{
    if (&DENS_hyd.Mesh() != &PRES_hyd.Mesh() || DENS_hyd.DataType() != data::LocalMeshFieldType::kNodesVal ||
        PRES_hyd.DataType() != data::LocalMeshFieldType::kNodesVal) {
        throw std::invalid_argument(std::string("hydrostatic::") + who +
                                    ": the fields must be kNodesVal fields on one local mesh");
    }
}
void CheckFields(const char* who, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd)
{
    if (&DENS_hyd.Mesh() != &PRES_hyd.Mesh()) {
        throw std::invalid_argument(std::string("hydrostatic::") + who + ": the fields are on different meshes");
    }
}

//! z (Np, Ne) on the device. A view, not a branch in the kernels, which stay as they are for the vectorization.
auto ZView(const mesh::LocalMesh3D& lcmesh, ZCoord zcoord)
{
    const auto m = lcmesh.DeviceData();
    if (zcoord == ZCoord::kHeight) return m.zlev;
    const std::size_t np = m.pos_en.extent(0), ne = m.pos_en.extent(1);
    // pos_en(:, :, 2): pos_en is column-major and contiguous.
    return decltype(m.zlev)(m.pos_en.data() + 2 * np * ne, np, ne);
}

}  // namespace

void CalcBasicStateConstT(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real temp0, Real pres_sfc,
                          ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstT", DENS_hyd, PRES_hyd);
    const auto m = DENS_hyd.Mesh().DeviceData();
    const auto z = ZView(DENS_hyd.Mesh(), zcoord);
    const std::size_t np = static_cast<std::size_t>(DENS_hyd.Mesh().RefElem3D().Np());
    const Real rdry_temp0 = common::Const().Rdry * temp0;
    const Real h0 = rdry_temp0 / common::Const().GRAV;
    const auto dens = DENS_hyd.DeviceData().val;
    const auto pres = PRES_hyd.DeviceData().val;
    utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        pres(p, ke) = pres_sfc * std::exp(-z(p, ke) / h0);
        dens(p, ke) = pres(p, ke) / rdry_temp0;
    });
    utility::Fence();
}

void CalcBasicStateConstT(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real temp0, Real pres_sfc, ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstT", DENS_hyd, PRES_hyd);
    for (int n = 0; n < DENS_hyd.LocalMeshNum(); ++n) {
        CalcBasicStateConstT(DENS_hyd.Local(n), PRES_hyd.Local(n), temp0, pres_sfc, zcoord);
    }
}

void CalcBasicStateConstPT(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real pt0, Real pres_sfc,
                           ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstPT", DENS_hyd, PRES_hyd);
    const auto m = DENS_hyd.Mesh().DeviceData();
    const auto z = ZView(DENS_hyd.Mesh(), zcoord);
    const std::size_t np = static_cast<std::size_t>(DENS_hyd.Mesh().RefElem3D().Np());
    const auto c = common::Const();
    const Real grav = c.GRAV, rdry = c.Rdry, cpdry = c.CPdry, pre00 = c.PRE00;
    const Real rovcp = rdry / cpdry, cpovr = cpdry / rdry;
    const Real exner_sfc = std::pow(pres_sfc / pre00, rovcp);
    const auto dens = DENS_hyd.DeviceData().val;
    const auto pres = PRES_hyd.DeviceData().val;
    utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        const Real exner = exner_sfc - grav / (cpdry * pt0) * z(p, ke);
        pres(p, ke) = pre00 * std::pow(exner, cpovr);
        dens(p, ke) = pres(p, ke) / (rdry * exner * pt0);
    });
    utility::Fence();
}

void CalcBasicStateConstPT(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real pt0, Real pres_sfc,
                           ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstPT", DENS_hyd, PRES_hyd);
    for (int n = 0; n < DENS_hyd.LocalMeshNum(); ++n) {
        CalcBasicStateConstPT(DENS_hyd.Local(n), PRES_hyd.Local(n), pt0, pres_sfc, zcoord);
    }
}

void CalcBasicStateConstBVFreq(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real bv_freq, Real pt0,
                               Real pres_sfc, ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstBVFreq", DENS_hyd, PRES_hyd);
    const auto m = DENS_hyd.Mesh().DeviceData();
    const auto z = ZView(DENS_hyd.Mesh(), zcoord);
    const std::size_t np = static_cast<std::size_t>(DENS_hyd.Mesh().RefElem3D().Np());
    const auto c = common::Const();
    const Real grav = c.GRAV, rdry = c.Rdry, cpdry = c.CPdry, pre00 = c.PRE00;
    const Real rovcp = rdry / cpdry, cpovr = cpdry / rdry;
    const Real exner_sfc = std::pow(pres_sfc / pre00, rovcp);
    const Real n2 = bv_freq * bv_freq;
    const auto dens = DENS_hyd.DeviceData().val;
    const auto pres = PRES_hyd.DeviceData().val;
    utility::ParallelFor(np, m.Ne, [=](std::size_t p, std::size_t ke) {
        const Real pt = pt0 * std::exp(n2 / grav * z(p, ke));
        const Real exner = exner_sfc + grav * grav / (cpdry * n2) * (1.0 / pt - 1.0 / pt0);
        pres(p, ke) = pre00 * std::pow(exner, cpovr);
        dens(p, ke) = pres(p, ke) / (rdry * exner * pt);
    });
    utility::Fence();
}

void CalcBasicStateConstBVFreq(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real bv_freq, Real pt0, Real pres_sfc,
                               ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstBVFreq", DENS_hyd, PRES_hyd);
    for (int n = 0; n < DENS_hyd.LocalMeshNum(); ++n) {
        CalcBasicStateConstBVFreq(DENS_hyd.Local(n), PRES_hyd.Local(n), bv_freq, pt0, pres_sfc, zcoord);
    }
}

}  // namespace hydrostatic
}  // namespace fluid_dyn_solver
}  // namespace FElib
