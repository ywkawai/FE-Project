#include "scale_atm_dyn_dgm_hydrostatic.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "common/scale_linalgebra.hpp"
#include "mesh/scale_localmesh_2d.hpp"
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

void CalcBasicStateConstPTLAPS(LocalMeshField3D& DENS_hyd, LocalMeshField3D& PRES_hyd, Real ptlaps, Real pt0,
                               Real pres_sfc, ZCoord zcoord)
{
    if (ptlaps == 0.0) return CalcBasicStateConstPT(DENS_hyd, PRES_hyd, pt0, pres_sfc, zcoord);
    CheckFields("CalcBasicStateConstPTLAPS", DENS_hyd, PRES_hyd);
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
        const Real pt = pt0 + ptlaps * z(p, ke);
        const Real exner = exner_sfc - grav / (cpdry * ptlaps) * std::log(1.0 + ptlaps / pt0 * z(p, ke));
        pres(p, ke) = pre00 * std::pow(exner, cpovr);
        dens(p, ke) = pres(p, ke) / (rdry * exner * pt);
    });
    utility::Fence();
}

void CalcBasicStateConstPTLAPS(MeshField3D& DENS_hyd, MeshField3D& PRES_hyd, Real ptlaps, Real pt0, Real pres_sfc,
                               ZCoord zcoord)
{
    CheckFields("CalcBasicStateConstPTLAPS", DENS_hyd, PRES_hyd);
    for (int n = 0; n < DENS_hyd.LocalMeshNum(); ++n) {
        CalcBasicStateConstPTLAPS(DENS_hyd.Local(n), PRES_hyd.Local(n), ptlaps, pt0, pres_sfc, zcoord);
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

namespace {

//! BuildRhoXYZ of the dry air (Rtot and CPtot_ov_CVtot are nullptr) or the moist air.
void BuildRho(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
              const LocalMeshField3D& PT, const LocalMeshField3D* Rtot, const LocalMeshField3D* CPtot_ov_CVtot,
              const LocalMeshField2D* SFC_PRES)
{
    for (const LocalMeshField3D* f : {&DENS_hyd, &PRES_hyd, &PT, Rtot, CPtot_ov_CVtot}) {
        if (f) CheckFields("BuildRhoXYZ", DDENS, *f);
    }
    if (SFC_PRES && (&SFC_PRES->Mesh() != DDENS.Mesh().LcMesh2D() ||
                     SFC_PRES->DataType() != data::LocalMeshFieldType::kNodesVal)) {
        throw std::invalid_argument("hydrostatic::BuildRhoXYZ: SFC_PRES must be a kNodesVal field on the 2D mesh");
    }
    using std::size_t;
    const auto& lc = DDENS.Mesh();
    const auto& elem = lc.RefElem3D();
    const auto u = [](int i) { return static_cast<size_t>(i); };
    const size_t nv = u(elem.Nnode_v()), nh = u(elem.Nfp_v()), np = u(elem.Np());
    const size_t ne2d = u(lc.NeX()) * u(lc.NeY()), nez = u(lc.NeZ());
    const auto col = elem.Colmask();
    const auto escale = lc.Escale();
    const auto fscale = lc.Fscale();
    const auto normal = lc.normal_fn();
    const auto gsqrt = lc.Gsqrt();
    const auto gsqrtH = lc.GsqrtH();
    const auto h2d = elem.IndexH2Dto3D();

    // The matrices of a vertical line, the same for all the horizontal nodes: the derivative, the
    // lifting of the bottom face, and I.
    const size_t fp_btm = u(elem.Nfp_h()) * u(elem.Nfaces_h());
    std::vector<Real> dz(nv * nv), lift(nv), intrp(nv * nv, 0.0);
    for (size_t j = 0; j < nv; ++j) {
        for (size_t i = 0; i < nv; ++i) {
            const size_t pi = u(col(i, 0)), pj = u(col(j, 0));
            dz[i + nv * j] = elem.Dx3()(pi, pj);
            for (size_t l = 0; l < np - nh; ++l) intrp[i + nv * j] += elem.V()(pi, l) * elem.InvV()(l, pj);
        }
    }
    for (size_t i = 0; i < nv; ++i) lift[i] = elem.Lift()(u(col(i, 0)), fp_btm);

    const auto c = common::Const();
    const auto dens_hyd = DENS_hyd.val(), pres_hyd = PRES_hyd.val(), pt = PT.val();
    const auto ddens = DDENS.val();
    std::vector<Real> r(nv), p(nv), b(nv), a(nv * nv), rgas(nv, c.Rdry), gamma(nv, c.CPdry / c.CVdry);
    for (size_t ke2 = 0; ke2 < ne2d; ++ke2) {
        for (size_t n = 0; n < nh; ++n) {
            Real p_below = SFC_PRES ? SFC_PRES->val()(n, ke2) : pres_hyd(u(col(0, n)), ke2);
            for (size_t kz = 0; kz < nez; ++kz) {
                const size_t ke = ke2 + kz * ne2d;
                const Real nz = normal(fp_btm + n, ke, 2), fs = fscale(fp_btm + n, ke);
                const auto pres = [&](size_t i) {
                    return c.PRE00 * std::pow(rgas[i] / c.PRE00 * r[i] * pt(u(col(i, n)), ke), gamma[i]);
                };
                for (size_t i = 0; i < nv; ++i) {
                    const size_t q = u(col(i, n));
                    r[i] = dens_hyd(q, ke);
                    if (Rtot) rgas[i] = Rtot->val()(q, ke);
                    if (CPtot_ov_CVtot) gamma[i] = CPtot_ov_CVtot->val()(q, ke);
                }
                Real change = 1.0;
                for (int itr = 0; itr < 20 && change > 1e-13; ++itr) {
                    for (size_t i = 0; i < nv; ++i) p[i] = pres(i);
                    for (size_t i = 0; i < nv; ++i) {
                        const size_t q = u(col(i, n));
                        const Real rgv = gsqrtH(u(h2d(q)), ke2) / gsqrt(q, ke);
                        const Real es = escale(q, ke, 2, 2) * rgv, lf = lift[i] * fs * nz * rgv;
                        b[i] = -lf * (p_below - p[0]);
                        for (size_t j = 0; j < nv; ++j) {
                            const Real dpdr = gamma[j] * p[j] / r[j];
                            b[i] -= es * dz[i + nv * j] * p[j] + c.GRAV * intrp[i + nv * j] * r[j];
                            a[i + nv * j] = (es * dz[i + nv * j] - (j == 0 ? lf : 0.0)) * dpdr +
                                            c.GRAV * intrp[i + nv * j];
                        }
                    }
                    const utility::HostView<Real, 1> bv(b.data(), nv);
                    common::linalgebra::SolveLinEq(utility::HostView<const Real, 2>(a.data(), nv, nv), bv, bv);
                    change = 0.0;
                    for (size_t i = 0; i < nv; ++i) {
                        change = std::max(change, std::abs(b[i] / r[i]));
                        r[i] += b[i];
                    }
                }
                if (!(change <= 1e-10)) {
                    throw std::runtime_error("hydrostatic::BuildRhoXYZ: the iteration did not converge");
                }
                for (size_t i = 0; i < nv; ++i) {
                    const size_t q = u(col(i, n));
                    ddens(q, ke) = r[i] - dens_hyd(q, ke);
                }
                p_below = pres(nv - 1);
            }
        }
    }
}

}  // namespace

void BuildRhoXYZ(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& PT, const LocalMeshField2D* SFC_PRES)
{
    BuildRho(DDENS, DENS_hyd, PRES_hyd, PT, nullptr, nullptr, SFC_PRES);
}

void BuildRhoXYZ(LocalMeshField3D& DDENS, const LocalMeshField3D& DENS_hyd, const LocalMeshField3D& PRES_hyd,
                 const LocalMeshField3D& PT, const LocalMeshField3D& Rtot, const LocalMeshField3D& CPtot_ov_CVtot,
                 const LocalMeshField2D* SFC_PRES)
{
    BuildRho(DDENS, DENS_hyd, PRES_hyd, PT, &Rtot, &CPtot_ov_CVtot, SFC_PRES);
}

void BuildRhoXYZ(MeshField3D& DDENS, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd, const MeshField3D& PT,
                 const MeshField2D* SFC_PRES)
{
    for (const MeshField3D* f : {&DENS_hyd, &PRES_hyd, &PT}) CheckFields("BuildRhoXYZ", DDENS, *f);
    for (int n = 0; n < DDENS.LocalMeshNum(); ++n) {
        BuildRhoXYZ(DDENS.Local(n), DENS_hyd.Local(n), PRES_hyd.Local(n), PT.Local(n),
                    SFC_PRES ? &SFC_PRES->Local(n) : nullptr);
    }
}

void BuildRhoXYZ(MeshField3D& DDENS, const MeshField3D& DENS_hyd, const MeshField3D& PRES_hyd, const MeshField3D& PT,
                 const MeshField3D& Rtot, const MeshField3D& CPtot_ov_CVtot, const MeshField2D* SFC_PRES)
{
    for (const MeshField3D* f : {&DENS_hyd, &PRES_hyd, &PT, &Rtot, &CPtot_ov_CVtot}) {
        CheckFields("BuildRhoXYZ", DDENS, *f);
    }
    for (int n = 0; n < DDENS.LocalMeshNum(); ++n) {
        BuildRhoXYZ(DDENS.Local(n), DENS_hyd.Local(n), PRES_hyd.Local(n), PT.Local(n), Rtot.Local(n),
                    CPtot_ov_CVtot.Local(n), SFC_PRES ? &SFC_PRES->Local(n) : nullptr);
    }
}

}  // namespace hydrostatic
}  // namespace fluid_dyn_solver
}  // namespace FElib
