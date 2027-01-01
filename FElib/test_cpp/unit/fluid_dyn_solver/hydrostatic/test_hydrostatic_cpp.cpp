/*
 * @par Description
 * Unit test of fluid_dyn_solver::hydrostatic (scale_atm_dyn_dgm_hydrostatic):
 * the hydrostatic states with a constant Brunt-Vaisala frequency
 * (CalcBasicStateConstBVFreq), a constant potential temperature
 * (CalcBasicStateConstPT), a constant temperature (CalcBasicStateConstT) and a constant lapse rate of the
 * potential temperature (CalcBasicStateConstPTLAPS). For each:
 *  - The values at the nodes of the interior elements are those of the formulas of
 *    the Fortran version evaluated on the host; the halos are left untouched.
 *  - The state is hydrostatic: in each element, the volume integral of DENS_hyd * g
 *    equals the horizontal area times the difference of PRES_hyd between the
 *    bottom and the top of the element (the box has a flat bottom).
 *  - With ZCoord::kHeight, z of the formulas is zlev instead of pos_en.
 *  - Fields on different meshes are rejected.
 * BuildRhoXYZ: from the reference state of a constant potential temperature and PT of a constant
 * Brunt-Vaisala frequency, the density is that of CalcBasicStateConstBVFreq up to the error of the
 * discretization, and in each vertical line of an element the difference of the pressure from the
 * top of the element below equals the integral of DENS g. The pressure at the surface is that of
 * PRES_hyd or an argument. For the moist air of a constant specific humidity and a constant potential
 * temperature, the density is that of the formula up to the error of the discretization, and Rtot and
 * CPtot/CVtot of the dry air give the same values as the version without them.
 * The comparison with the Fortran version is in test_cpp/compare/nh3d_igw, and that of BuildRhoXYZ in
 * test_cpp/compare/moist_thermodyn.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>

#include "common/scale_const.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"

using namespace FElib::test;
using FElib::common::Const;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace hs = FElib::fluid_dyn_solver::hydrostatic;
using Real = double;
using std::size_t;

namespace {

constexpr Real kN = 1.0e-2, kPT0 = 300.0, kPsfc = 9.8e4, kLaps = 4.0e-3;
constexpr Real kLx = 2000.0, kLy = 1000.0, kZtop = 10000.0;

std::string Str(Real v)
{
    std::ostringstream os;
    os.precision(3);
    os << std::scientific << v;
    return os.str();
}

enum class State { kConstBVFreq, kConstPT, kConstT, kConstPTLAPS };
const char* Name(State s)
{
    if (s == State::kConstPTLAPS) return "const PTLAPS: ";
    return s == State::kConstT ? "const T: " : s == State::kConstPT ? "const PT: " : "const BVFreq: ";
}

struct Setup {
    HexahedralElement elem{5, 5, true};
    // 2 x 1 x 4 elements, two local meshes along x
    MeshCubeDom3D mesh{2, 1, 4, 0.0, kLx, 0.0, kLy, 0.0, kZtop, false, false, false, elem, 2, 2, 1, 1, 0};
    MeshField3D dens{"DENS_hyd", "kg/m3", mesh}, pres{"PRES_hyd", "Pa", mesh};

    explicit Setup(State state, hs::ZCoord zcoord = hs::ZCoord::kComputational)
    {
        if (zcoord == hs::ZCoord::kHeight) SetZlev();
        if (state == State::kConstT) {
            hs::CalcBasicStateConstT(dens, pres, kPT0, kPsfc, zcoord);
        } else if (state == State::kConstPT) {
            hs::CalcBasicStateConstPT(dens, pres, kPT0, kPsfc, zcoord);
        } else if (state == State::kConstPTLAPS) {
            hs::CalcBasicStateConstPTLAPS(dens, pres, kLaps, kPT0, kPsfc, zcoord);
        } else {
            hs::CalcBasicStateConstBVFreq(dens, pres, kN, kPT0, kPsfc, zcoord);
        }
        dens.UpdateHost();
        pres.UpdateHost();
    }

    //! zlev = 500 + 0.95 z (the other metrics are not used).
    void SetZlev()
    {
        MeshField3D zlev("zlev", "m", mesh), zero("zero", "1", mesh);
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto pos = mesh.LocalMesh(n).pos_en();
            const auto z = zlev.Local(n).val(), o = zero.Local(n).val();
            for (size_t ke = 0; ke < pos.extent(1); ++ke) {
                for (size_t q = 0; q < pos.extent(0); ++q) z(q, ke) = 500.0 + 0.95 * pos(q, ke, 2);
            }
            mesh.SetGeometricWithVCoord(n, o, z, o, o);
        }
    }
};

void TestValues(State state, hs::ZCoord zcoord = hs::ZCoord::kComputational)
{
    const bool height = (zcoord == hs::ZCoord::kHeight);
    const std::string name = std::string(Name(state)) + (height ? "z = zlev: " : "");
    Setup s(state, zcoord);
    const auto& c = Const();
    Real err = 0.0, halo = 0.0;
    for (int n = 0; n < s.mesh.LocalMeshNum(); ++n) {
        const auto& lc = s.mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const auto d = s.dens.Local(n).val(), p = s.pres.Local(n).val();
        const size_t np = pos.extent(0), ne = static_cast<size_t>(lc.Ne());
        for (size_t ke = 0; ke < ne; ++ke) {
            for (size_t q = 0; q < np; ++q) {
                const Real z = height ? 500.0 + 0.95 * pos(q, ke, 2) : pos(q, ke, 2);
                const Real exner_sfc = std::pow(kPsfc / c.PRE00, c.Rdry / c.CPdry);
                const bool const_pt = (state == State::kConstPT);
                const bool laps = (state == State::kConstPTLAPS);
                const Real pt = const_pt ? kPT0 : laps ? kPT0 + kLaps * z : kPT0 * std::exp(kN * kN / c.GRAV * z);
                const Real exner =
                    const_pt ? exner_sfc - c.GRAV / (c.CPdry * kPT0) * z
                    : laps   ? exner_sfc - c.GRAV / (c.CPdry * kLaps) * std::log(pt / kPT0)
                             : exner_sfc + c.GRAV * c.GRAV / (c.CPdry * kN * kN) * (1.0 / pt - 1.0 / kPT0);
                const bool const_t = (state == State::kConstT);
                const Real pref = const_t ? kPsfc * std::exp(-c.GRAV * z / (c.Rdry * kPT0))
                                          : c.PRE00 * std::pow(exner, c.CPdry / c.Rdry);
                const Real dref = const_t ? pref / (c.Rdry * kPT0) : pref / (c.Rdry * exner * pt);
                err = std::max({err, std::abs(p(q, ke) - pref) / pref, std::abs(d(q, ke) - dref) / dref});
            }
        }
        for (size_t ke = ne; ke < static_cast<size_t>(lc.NeA()); ++ke) {
            for (size_t q = 0; q < np; ++q) halo = std::max({halo, std::abs(p(q, ke)), std::abs(d(q, ke))});
        }
    }
    Check(err <= 1e-14,
          name + std::string("values at the nodes: max relative difference from the host formulas ") + Str(err));
    Check(halo == 0.0, name + std::string("halos untouched"));
}

void TestHydrostaticBalance(State state)
{
    Setup s(state);
    const Real g = Const().GRAV;
    const auto w = s.elem.IntWeightLgl();
    Real err = 0.0, psfc_err = 0.0;
    for (int n = 0; n < s.mesh.LocalMeshNum(); ++n) {
        const auto& lc = s.mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const auto J = lc.J();
        const auto d = s.dens.Local(n).val(), p = s.pres.Local(n).val();
        const size_t np = pos.extent(0);
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            Real mass = 0.0, zb = pos(0, ke, 2), zt = zb, pb = p(0, ke), pt = pb;
            Real xmin = pos(0, ke, 0), xmax = xmin, ymin = pos(0, ke, 1), ymax = ymin;
            for (size_t q = 0; q < np; ++q) {
                mass += w(q) * J(q, ke) * d(q, ke) * g;
                if (pos(q, ke, 2) < zb) zb = pos(q, ke, 2), pb = p(q, ke);
                if (pos(q, ke, 2) > zt) zt = pos(q, ke, 2), pt = p(q, ke);
                xmin = std::min(xmin, pos(q, ke, 0)), xmax = std::max(xmax, pos(q, ke, 0));
                ymin = std::min(ymin, pos(q, ke, 1)), ymax = std::max(ymax, pos(q, ke, 1));
            }
            const Real dp = (pb - pt) * (xmax - xmin) * (ymax - ymin);
            err = std::max(err, std::abs(mass - dp) / dp);
            if (zb == 0.0) psfc_err = std::max(psfc_err, std::abs(pb - kPsfc) / kPsfc);
        }
    }
    Check(err <= 1e-12,
          Name(state) + std::string("hydrostatic balance in each element: max relative error ") + Str(err));
    Check(psfc_err <= 1e-14,
          Name(state) + std::string("PRES_hyd at the bottom = pres_sfc: max relative difference ") + Str(psfc_err));
}

//! With height, z = zlev = 500 + 0.95 z (GsqrtV = 0.95).
//! With sfc_pres, the pressure at the surface is given as the argument, and PRES_hyd is that of ref.
void TestBuildRho(bool height, bool sfc_pres = false)
{
    const std::string name =
        std::string("BuildRhoXYZ: ") + (height ? "z = zlev: " : "") + (sfc_pres ? "SFC_PRES: " : "");
    const auto zc = height ? hs::ZCoord::kHeight : hs::ZCoord::kComputational;
    Setup ref(State::kConstPT, zc), sol(State::kConstBVFreq, zc);
    const auto& c = Const();
    const Real gv = height ? 0.95 : 1.0;
    if (height) {
        MeshField3D g("GsqrtV", "1", ref.mesh), z("zlev", "m", ref.mesh), o("zero", "1", ref.mesh);
        for (int n = 0; n < ref.mesh.LocalMeshNum(); ++n) {
            const auto v = g.Local(n).val(), zv = z.Local(n).val();
            const auto zl = ref.mesh.LocalMesh(n).zlev();
            for (size_t i = 0; i < v.extent(0) * v.extent(1); ++i) v.data()[i] = gv, zv.data()[i] = zl.data()[i];
            ref.mesh.SetGeometricWithVCoord(n, v, zv, o.Local(n).val(), o.Local(n).val());
        }
    }
    MeshField3D PT("PT", "K", ref.mesh), DDENS("DDENS", "kg/m3", ref.mesh);
    FElib::data::MeshField2D SFC_PRES("SFC_PRES", "Pa", ref.mesh.Mesh2D());
    for (int n = 0; n < ref.mesh.LocalMeshNum(); ++n) {
        const auto pt = PT.Local(n).val(), p = sol.pres.Local(n).val(), d = sol.dens.Local(n).val();
        // the pressure at the surface is that of the solution
        const auto pref = ref.pres.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(ref.mesh.LocalMesh(n).Ne()); ++ke) {
            for (size_t q = 0; q < pt.extent(0); ++q) {
                pt(q, ke) = p(q, ke) / (c.Rdry * d(q, ke)) * std::pow(c.PRE00 / p(q, ke), c.Rdry / c.CPdry);
                if (!sfc_pres) pref(q, ke) = p(q, ke);
            }
        }
    }
    if (sfc_pres) {
        // different from PRES_hyd: ref with a higher pressure at the surface
        hs::CalcBasicStateConstPT(ref.dens, ref.pres, kPT0, kPsfc + 500.0, zc);
        ref.dens.UpdateHost();
        ref.pres.UpdateHost();
        for (int n = 0; n < ref.mesh.LocalMeshNum(); ++n) {
            const auto s2 = SFC_PRES.Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(ref.mesh.LocalMesh(n).Ne2D()); ++ke) {
                for (size_t h = 0; h < s2.extent(0); ++h) {
                    s2(h, ke) = sol.pres.Local(n).val()(static_cast<size_t>(ref.elem.Hslice()(h, 0)), ke);
                }
            }
        }
    }
    hs::BuildRhoXYZ(DDENS, ref.dens, ref.pres, PT, sfc_pres ? &SFC_PRES : nullptr);

    Real err = 0.0, err_b = 0.0;
    const auto col = ref.elem.Colmask();
    const size_t nv = col.extent(0);
    const auto w = ref.elem.IntWeightLgl();
    for (int n = 0; n < ref.mesh.LocalMeshNum(); ++n) {
        const auto& lc = ref.mesh.LocalMesh(n);
        const auto pos = lc.pos_en();
        const size_t ne2d = static_cast<size_t>(lc.NeX() * lc.NeY());
        const auto dens = [&](size_t q, size_t ke) {
            return ref.dens.Local(n).val()(q, ke) + DDENS.Local(n).val()(q, ke);
        };
        const auto pres = [&](size_t q, size_t ke) {
            return c.PRE00 * std::pow(c.Rdry / c.PRE00 * dens(q, ke) * PT.Local(n).val()(q, ke), c.CPdry / c.CVdry);
        };
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            for (size_t h = 0; h < col.extent(1); ++h) {
                const auto node = [&](size_t k) { return static_cast<size_t>(col(k, h)); };
                Real mass = 0.0, sum = 0.0;
                for (size_t k = 0; k < nv; ++k) {
                    const Real d0 = sol.dens.Local(n).val()(node(k), ke);
                    err = std::max(err, std::abs(dens(node(k), ke) - d0) / d0);
                    mass += w(node(k)) * dens(node(k), ke);
                    sum += w(node(k));
                }
                const Real dz = gv * (pos(node(nv - 1), ke, 2) - pos(node(0), ke, 2));
                const auto& sfc = (sfc_pres ? sol : ref).pres;
                const Real pb = ke < ne2d ? sfc.Local(n).val()(node(0), ke) : pres(node(nv - 1), ke - ne2d);
                const Real dp = pb - pres(node(nv - 1), ke);
                err_b = std::max(err_b, std::abs(dp - c.GRAV * mass / sum * dz) / dp);
            }
        }
    }
    Check(err <= 1e-5, name + "max relative difference from the density of the constant BV frequency " + Str(err));
    Check(err_b <= 1e-10, name + "hydrostatic balance in each vertical line: max relative error " + Str(err_b));
}

void TestBuildRhoMoist()
{
    const auto& c = Const();
    const Real qv = 0.02, cp_vap = 1846.0;
    const Real rtot = c.Rdry * (1.0 - qv) + c.Rvap * qv, cptot = c.CPdry * (1.0 - qv) + cp_vap * qv;
    Setup ref(State::kConstPT);
    MeshField3D PT("PT", "K", ref.mesh), Rtot("Rtot", "J/kg/K", ref.mesh), gamma("CPtot_ov_CVtot", "1", ref.mesh);
    MeshField3D dry("DDENS", "kg/m3", ref.mesh), moist("DDENS", "kg/m3", ref.mesh);
    const auto fill = [&](MeshField3D& f, Real v) {
        for (int n = 0; n < ref.mesh.LocalMeshNum(); ++n) {
            const auto a = f.Local(n).val();
            std::fill_n(a.data(), a.extent(0) * a.extent(1), v);
        }
    };
    //! max |f(d(q, ke), n, q, ke)| of the interior
    const auto max_abs = [&](const auto& f) {
        Real err = 0.0;
        for (int n = 0; n < ref.mesh.LocalMeshNum(); ++n) {
            for (size_t ke = 0; ke < static_cast<size_t>(ref.mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t q = 0; q < static_cast<size_t>(ref.elem.Np()); ++q) {
                    err = std::max(err, std::abs(f(moist.Local(n).val()(q, ke), n, q, ke)));
                }
            }
        }
        return err;
    };
    fill(PT, kPT0 + 2.0);
    fill(Rtot, c.Rdry);
    fill(gamma, c.CPdry / c.CVdry);
    hs::BuildRhoXYZ(dry, ref.dens, ref.pres, PT);
    hs::BuildRhoXYZ(moist, ref.dens, ref.pres, PT, Rtot, gamma);
    Check(max_abs([&](Real d, int n, size_t q, size_t ke) { return d - dry.Local(n).val()(q, ke); }) == 0.0,
          "BuildRhoXYZ: Rtot and CPtot/CVtot of the dry air: the same as the dry version");

    fill(Rtot, rtot);
    fill(gamma, cptot / (cptot - rtot));
    hs::BuildRhoXYZ(moist, ref.dens, ref.pres, PT, Rtot, gamma);
    const Real err = max_abs([&](Real d, int n, size_t q, size_t ke) {
        const Real z = ref.mesh.LocalMesh(n).pos_en()(q, ke, 2), pt = kPT0 + 2.0;
        const Real exner = std::pow(kPsfc / c.PRE00, rtot / cptot) - c.GRAV / (cptot * pt) * z;
        const Real dens = c.PRE00 * std::pow(exner, cptot / rtot) / (rtot * pt * exner);
        return (ref.dens.Local(n).val()(q, ke) + d) / dens - 1.0;
    });
    Check(err <= 1e-5, "BuildRhoXYZ: moist air: max relative difference from the formula " + Str(err));
}

//! PTLAPS = 0 is the state of the constant potential temperature.
void TestZeroLapse()
{
    Setup a(State::kConstPT), b(State::kConstPT);
    hs::CalcBasicStateConstPTLAPS(b.dens, b.pres, 0.0, kPT0, kPsfc);
    b.dens.UpdateHost();
    b.pres.UpdateHost();
    Real diff = 0.0;
    for (int n = 0; n < a.mesh.LocalMeshNum(); ++n) {
        const auto d0 = a.dens.Local(n).val(), d1 = b.dens.Local(n).val();
        const auto p0 = a.pres.Local(n).val(), p1 = b.pres.Local(n).val();
        for (size_t i = 0; i < d0.extent(0) * d0.extent(1); ++i) {
            diff = std::max({diff, std::abs(d0.data()[i] - d1.data()[i]), std::abs(p0.data()[i] - p1.data()[i])});
        }
    }
    Check(diff == 0.0, "const PTLAPS: the same as const PT with PTLAPS = 0");
}

void TestArgs()
{
    Setup a(State::kConstBVFreq), b(State::kConstBVFreq);
    CheckThrows([&] { hs::CalcBasicStateConstBVFreq(a.dens, b.pres, kN, kPT0, kPsfc); },
                "fields on different meshes");
    CheckThrows([&] { hs::CalcBasicStateConstBVFreq(a.dens.Local(0), a.pres.Local(1), kN, kPT0, kPsfc); },
                "local fields on different local meshes");
    CheckThrows([&] { hs::CalcBasicStateConstPT(a.dens, b.pres, kPT0, kPsfc); },
                "const PT: fields on different meshes");
    CheckThrows([&] { hs::CalcBasicStateConstPT(a.dens.Local(0), a.pres.Local(1), kPT0, kPsfc); },
                "const PT: local fields on different local meshes");
    CheckThrows([&] { hs::CalcBasicStateConstT(a.dens, b.pres, kPT0, kPsfc); }, "const T: fields on different meshes");
    CheckThrows([&] { hs::CalcBasicStateConstT(a.dens.Local(0), a.pres.Local(1), kPT0, kPsfc); },
                "const T: local fields on different local meshes");
    CheckThrows([&] { hs::CalcBasicStateConstPTLAPS(a.dens, b.pres, kLaps, kPT0, kPsfc); },
                "const PTLAPS: fields on different meshes");
    CheckThrows([&] { hs::BuildRhoXYZ(a.dens, a.dens, a.pres, b.pres); }, "BuildRhoXYZ: fields on different meshes");
    const FElib::data::MeshField2D sfc("SFC_PRES", "Pa", b.mesh.Mesh2D());
    CheckThrows([&] { hs::BuildRhoXYZ(a.dens, a.dens, a.pres, a.pres, &sfc); },
                "BuildRhoXYZ: SFC_PRES on a different mesh");
    CheckThrows([&] { hs::BuildRhoXYZ(a.dens, a.dens, a.pres, a.pres, b.pres, a.pres); },
                "BuildRhoXYZ: Rtot on a different mesh");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_hydrostatic_cpp", argc, argv, [] {
        for (const State state : {State::kConstBVFreq, State::kConstPT, State::kConstT, State::kConstPTLAPS}) {
            TestValues(state);
            TestValues(state, hs::ZCoord::kHeight);
            TestHydrostaticBalance(state);
        }
        TestBuildRho(false);
        TestBuildRho(true);
        TestBuildRho(false, true);
        TestBuildRhoMoist();
        TestZeroLapse();
        TestArgs();
    });
}
