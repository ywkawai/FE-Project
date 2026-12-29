/*
 * @par Description
 * Comparison with the Fortran version of the sub-grid scale turbulence schemes on the regional and
 * global domains (turbulence::AtmPhyTbDGMDriver; Fortran scale_atm_phy_tb_dgm_{driver,common,dns,smg,globalsmg}),
 * with a C++ main program. The tendencies are calculated by Fortran (compare_turbulence_f.F90, bind(C))
 * and by C++ from the same random fields, discontinuous across the elements, and all the outputs
 * (the tendencies, the stress tensor and the heat flux, TKE, Nu and Kh) are compared. The box is
 * periodic in x only, split into two local meshes along x (one process), over a topography that
 * jumps across the elements. The boundary conditions are those of test.conf (read by the Fortran
 * AtmDynBnd), set to the same values on the C++ side: SLIP and NOSLIP walls, with the fixed
 * temperature, the adiabatic condition or no thermal condition. The cases cover the two schemes and
 * their options, for the tensor-product and the general element operations. On the global domain (SMAGORINSKY_GLOBAL;
 * a small cubed sphere with a topography, one local mesh for each panel), the conditions of the bottom and the top of
 * test.conf are used.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
#include "common/scale_proc_context.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_driver.hpp"

extern "C" {
void felib_cmp_tb_f_init(int porder_h, int porder_v, int NeGX, int NeGY, int NeGZ, double xmin, double xmax,
                         double ymin, double ymax, double zmin, double zmax, int perx, int pery, int perz, int nlocal,
                         double RPlanet, int smg, double dns_nu, double dns_mu, double Cs, double nu_max,
                         double filter_fac, int consistent_tke, int mfilter_flag, double etac_h, double alpha_h,
                         int order_h, double alpha_v, int order_v, int* ok);
void felib_cmp_tb_f_final();
void felib_cmp_tb_f_set_vcoord(int lcdomID, int Np, int NeA, const double* GsqrtV, const double* zlev,
                               const double* G13, const double* G23);
void felib_cmp_tb_f_set(int lcdomID, int group, int id, int Np, int Ne, const double* v);
void felib_cmp_tb_f_get(int lcdomID, int group, int id, int Np, int Ne, double* v);
void felib_cmp_tb_f_tendency();
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshBase3D;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshCubedSphereDom3D;
namespace fd = FElib::fluid_dyn_solver;
namespace tb = FElib::turbulence;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-12;  //< relative to the largest |value| of the Fortran result
constexpr int kNLocal = 2;       //< of the box
constexpr Real kRadius = 2.0e3;  //< of the sphere

//! The boundary conditions of test.conf.
fd::AtmDynBndParams TestConfParams()
{
    fd::AtmDynBndParams p;
    p.vel_bc[fd::kDomBndBtm] = "NOSLIP";
    p.vel_bc[fd::kDomBndTop] = "SLIP";
    p.vel_bc[fd::kDomBndNorth] = "SLIP";
    p.vel_bc[fd::kDomBndSouth] = "NOSLIP";
    p.thermal_bc[fd::kDomBndBtm] = "FIXVAL";
    p.thermal_fixval[fd::kDomBndBtm] = 320.0;
    p.thermal_bc[fd::kDomBndTop] = "ADIABATIC";
    p.thermal_bc[fd::kDomBndNorth] = "ADIABATIC";
    return p;
}

//! Deterministic pseudo-random values in [lo, hi) in the interior of every local mesh of f.
void FillRandom(MeshField3D& f, unsigned seed, double lo, double hi)
{
    unsigned s = seed * 2654435761u + 12345u;
    for (int n = 0; n < f.LocalMeshNum(); ++n) {
        auto v = f.Local(n).val();
        const size_t ne = static_cast<size_t>(f.Local(n).Mesh().Ne());
        for (size_t i = 0; i < v.extent(0) * ne; ++i) {
            s = s * 1664525u + 1013904223u;
            v.data()[i] = lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
        }
    }
}

template <typename Mesh>
void Exchange3D(const Mesh& mesh, const std::vector<MeshField3D*>& f)
{
    using Comm = std::conditional_t<std::is_same_v<Mesh, MeshCubeDom3D>, FElib::data::MeshFieldCommCubeDom3D,
                                    FElib::data::MeshFieldCommCubedSphereDom3D>;
    for (auto* x : f) x->UpdateDevice();
    Comm comm(MPI_COMM_SELF, static_cast<int>(f.size()), 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    for (auto* x : f) x->UpdateHost();
}

//! Sets a topography that jumps across the elements, and the metrics to both meshes.
//! xmax, ymax: the lengths of its waves in the coordinates of the mesh (y: a half of the wave).
template <typename Mesh>
void SetTopography(Mesh& mesh, Real xmax, Real ymax, Real zTop)
{
    const auto& mesh2D = [&]() -> const auto& {
        if constexpr (std::is_same_v<Mesh, MeshCubeDom3D>) {
            return mesh.MeshRect2D();
        } else {
            return mesh.MeshCubedSphere2D();
        }
    }();
    using Comm2D = std::conditional_t<std::is_same_v<Mesh, MeshCubeDom3D>, FElib::data::MeshFieldCommRectDom2D,
                                      FElib::data::MeshFieldCommCubedSphereDom2D>;
    const int nlocal = mesh.LocalMeshNum();
    const Real pi = std::acos(-1.0);
    MeshField2D topo("topo", "m", mesh2D);
    for (int n = 0; n < nlocal; ++n) {
        const auto pos = mesh2D.LocalMesh(n).pos_en();
        auto v = topo.Local(n).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                v(p, ke) = 150.0 + 200.0 * std::sin(2.0 * pi * pos(p, ke, 0) / xmax) *
                                       std::cos(pi * pos(p, ke, 1) / ymax) +
                           20.0 * std::sin(1.7 * static_cast<Real>(ke + 5 * n) + 0.3);
            }
        }
    }
    topo.UpdateDevice();
    Comm2D comm(MPI_COMM_SELF, 1, 0, 0, mesh2D);
    comm.Put({&topo}, 0);
    comm.Exchange();
    comm.Get({&topo}, 0);
    topo.UpdateHost();

    MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
    for (int n = 0; n < nlocal; ++n) {
        const auto& lc = mesh.LocalMesh(n);
        vc::GetMetric(G13.Local(n).val(), G23.Local(n).val(), zlev.Local(n).val(), GsqrtV.Local(n).val(),
                      topo.Local(n).val(), zTop, vc::kTerrainFollowingID, lc, *lc.LcMesh2D());
    }
    Exchange3D(mesh, {&G13, &G23, &zlev, &GsqrtV});
    for (int n = 0; n < nlocal; ++n) {
        mesh.SetGeometricWithVCoord(n, GsqrtV.Local(n).val(), zlev.Local(n).val(), G13.Local(n).val(),
                                    G23.Local(n).val());
        const int np = mesh.RefElem3D().Np(), nea = mesh.LocalMesh(n).NeA();
        felib_cmp_tb_f_set_vcoord(n, np, nea, GsqrtV.Local(n).val().data(), zlev.Local(n).val().data(),
                                   G13.Local(n).val().data(), G23.Local(n).val().data());
    }
}

//! The groups of the fields and the Fortran IDs (minus 1) of the inputs (compare_turbulence_f.F90).
enum Group { kPrg, kAux, kTrc, kTend, kTbAux, kTbDiag };
struct Input {
    std::string name;
    int group, id;
    double lo, hi;
};
const std::vector<Input> kInputs = {
    {"DDENS", kPrg, 0, -0.02, 0.02},  {"MOMX", kPrg, 3, -5.0, 5.0},  {"MOMY", kPrg, 4, -5.0, 5.0},
    {"MOMZ", kPrg, 2, -3.0, 3.0},     {"DRHOT", kPrg, 1, -3.0, 3.0}, {"PRES", kAux, 3, 0.95e5, 1.05e5},
    {"DENS_hyd", kAux, 1, 0.9, 1.2},  {"PT", kAux, 4, 280.0, 320.0}, {"Rtot", kAux, 5, 287.0, 290.0},
    {"CPtot", kAux, 7, 1000.0, 1010.0}, {"TRC1", kTrc, 0, 0.0, 1.0}, {"FIXED", kTrc, 1, 0.0, 1.0},
    {"TRC2", kTrc, 2, 0.0, 0.1}};

std::vector<MeshField3D> MakeFields(const std::vector<FElib::data::VariableInfo>& info, const MeshBase3D& mesh)
{
    std::vector<MeshField3D> f;
    f.reserve(info.size());
    for (const auto& v : info) f.emplace_back(v.NAME, v.UNIT, mesh);
    return f;
}

constexpr Real kXmax = 4000.0, kYmax = 2000.0, kZTop = 2000.0;

template <typename Op, typename Mesh>
void RunOnMesh(int porder_h, int porder_v, const tb::DriverTbParams& p, const HexahedralElement& elem, Mesh& mesh,
               int NeGX, int NeGY, int NeGZ, Real topo_x, Real topo_y)
{
    constexpr bool global = std::is_same_v<Mesh, MeshCubedSphereDom3D>;
    const int nlocal = mesh.LocalMeshNum();
    const Op op(elem);
    int ok;
    felib_cmp_tb_f_init(porder_h, porder_v, NeGX, NeGY, NeGZ, 0.0, kXmax, 0.0, kYmax, 0.0, kZTop, 1, 0, 0, nlocal,
                        global ? kRadius : 0.0, p.tb_type != "DNS", p.dns.nu, p.dns.mu, p.smg.Cs, p.smg.nu_max,
                        p.smg.filter_fac, p.smg.consistent_tke, p.modal_filter_flag, p.mf_h.etac, p.mf_h.alpha,
                        p.mf_h.order, p.mf_v.alpha, p.mf_v.order, &ok);
    Check(ok == 1, "Fortran init (RP = double)");
    if (ok != 1) return;
    SetTopography(mesh, topo_x, topo_y, kZTop);

    const int np = elem.Np();
    std::vector<MeshField3D> f;
    f.reserve(kInputs.size());
    for (size_t i = 0; i < kInputs.size(); ++i) {
        const auto& in = kInputs[i];
        f.emplace_back(in.name, "1", mesh);
        // the components of the momentum along the angles
        const Real c = global && (in.name == "MOMX" || in.name == "MOMY") ? 1.0 / kRadius : 1.0;
        FillRandom(f.back(), static_cast<unsigned>(i + 1), c * in.lo, c * in.hi);
        for (int n = 0; n < nlocal; ++n) {
            felib_cmp_tb_f_set(n, in.group, in.id, np, mesh.LocalMesh(n).Ne(), f[i].Local(n).val().data());
        }
    }
    std::vector<MeshField3D*> all;
    for (auto& x : f) all.push_back(&x);
    Exchange3D(mesh, all);

    const auto aux_info = tb::TbAuxInfo(), diag_info = tb::TbDiagInfo();
    const auto tend_info = tb::TbTendInfo({{0, "TRC1", "", "1"}, {1, "FIXED", "", "1"}, {2, "TRC2", "", "1"}});
    auto aux = MakeFields(aux_info, mesh), diag = MakeFields(diag_info, mesh), tend = MakeFields(tend_info, mesh);
    tb::TbVars vars;
    for (size_t i = 0; i < aux.size(); ++i) vars.aux[i] = &aux[i];
    for (size_t i = 0; i < diag.size(); ++i) vars.diag[i] = &diag[i];
    std::vector<MeshField3D*> tends;
    for (auto& x : tend) tends.push_back(&x);

    const fd::AtmDynBnd bnd(TestConfParams(), mesh);
    tb::AtmPhyTbDGMDriver driver(FElib::common::ProcContext::FromComm(MPI_COMM_SELF), mesh, &op, bnd, p,
                                 {{"TRC1"}, {"FIXED", false}, {"TRC2"}});
    const tb::TbInput in{{f[0], f[1], f[2], f[3], f[4]}, f[7], f[5], f[6], f[8], f[9]};
    driver.CalcTendency(tends, vars, in, {&f[10], &f[11], &f[12]});
    felib_cmp_tb_f_tendency();

    const auto compare = [&](std::vector<MeshField3D>& cpp, int group) {
        for (size_t i = 0; i < cpp.size(); ++i) {
            cpp[i].UpdateHost();
            double d = 0.0, val = 0.0;
            for (int n = 0; n < nlocal; ++n) {
                const int ne = mesh.LocalMesh(n).Ne();
                const Real* const v = cpp[i].Local(n).val().data();
                std::vector<Real> fv(static_cast<size_t>(np * ne));
                felib_cmp_tb_f_get(n, group, static_cast<int>(i), np, ne, fv.data());
                for (size_t k = 0; k < fv.size(); ++k) {
                    d = std::max(d, v[k] == fv[k] ? 0.0 : std::abs(v[k] - fv[k]));
                    val = std::max(val, std::abs(fv[k]));
                }
            }
            const bool zero = cpp[i].VarName() == "TB_FIXED_t" || (p.tb_type == "DNS" && cpp[i].VarName() == "TKE");
            std::ostringstream m;
            m << cpp[i].VarName() << ": max " << val << ", relative difference " << (val > 0.0 ? d / val : d);
            Check(zero ? d == 0.0 && val == 0.0 : d <= kTol * val && val > 0.0, m.str());
        }
    };
    compare(aux, kTbAux);
    compare(diag, kTbDiag);
    compare(tend, kTend);
    if (p.tb_type != "DNS" && !p.modal_filter_flag) {
        // the three regimes of the stability are all in the test
        size_t strong = 0, limited = 0, num = 0;
        for (int n = 0; n < nlocal; ++n) {
            const Real* const nu = diag[tb::kNu].Local(n).val().data();
            for (size_t k = 0; k < static_cast<size_t>(np * mesh.LocalMesh(n).Ne()); ++k, ++num) {
                strong += nu[k] == 0.0;
                limited += nu[k] == p.smg.nu_max;
            }
        }
        std::ostringstream m;
        m << strong << " strongly stable nodes and " << limited << " nodes limited by NU_MAX of " << num;
        Check(strong > num / 20 && strong < num - num / 20 && (limited > 0 || p.smg.nu_max >= 1e4), m.str());
    }
    felib_cmp_tb_f_final();
}

template <typename Op>
void RunCase(const std::string& name, int porder_h, int porder_v, const tb::DriverTbParams& p)
{
    std::cout << "Case: " << name << "\n";
    const HexahedralElement elem(porder_h, porder_v, true);
    if (p.tb_type == "SMAGORINSKY_GLOBAL") {
        const int NeG = 2, NeGZ = 3;
        MeshCubedSphereDom3D mesh(NeG, NeG, NeGZ, kRadius, 0.0, kZTop, elem, 6, 1, 0);
        // the angles; the ranges of alpha and beta are pi / 2
        RunOnMesh<Op>(porder_h, porder_v, p, elem, mesh, NeG, NeG, NeGZ, 3.0, 2.0);
    } else {
        const int NeGX = 4, NeGY = 2, NeGZ = 3;
        MeshCubeDom3D mesh(NeGX, NeGY, NeGZ, 0.0, kXmax, 0.0, kYmax, 0.0, kZTop, true, false, false, elem, kNLocal,
                           kNLocal, 1, 1, 0);
        RunOnMesh<Op>(porder_h, porder_v, p, elem, mesh, NeGX, NeGY, NeGZ, kXmax, kYmax);
    }
}
}  // namespace

int main()
{
    FElib::common::ScaleSetup("compare_turbulence", "test.conf");
    FElib::common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_turbulence", [] {
        using TP = FElib::element::ElementOperationTensorProd3D;
        using GE = FElib::element::ElementOperationGeneral;
        FElib::common::TracerAttr fixed;
        fixed.advc = 0;
        FElib::common::TracerRegist("TRC1", "tracer 1", "1");
        FElib::common::TracerRegist("FIXED", "tracer which is not advected", "1", fixed);
        FElib::common::TracerRegist("TRC2", "tracer 2", "1");

        tb::DriverTbParams dns;
        dns.tb_type = "DNS";
        dns.dns = {1.5, 2.0};
        RunCase<TP>("DNS, p = 3", 3, 3, dns);
        tb::DriverTbParams smg;
        RunCase<TP>("SMAGORINSKY, p = 7", 7, 7, smg);
        smg.smg = {0.2, 50.0, 1.0, false};
        RunCase<TP>("SMAGORINSKY, NU_MAX = 50 m2/s, without the isotropic part, p_h = 3, p_v = 4", 3, 4, smg);
        smg = tb::DriverTbParams();
        smg.modal_filter_flag = true;
        smg.mf_h = {0.2, 1.0, 4};
        smg.mf_v = {0.0, 0.5, 2};
        RunCase<TP>("SMAGORINSKY, modal filter, p = 3", 3, 3, smg);
        RunCase<GE>("SMAGORINSKY, modal filter, general operation, p_h = 3, p_v = 2", 3, 2, smg);

        smg = tb::DriverTbParams();
        smg.tb_type = "SMAGORINSKY_GLOBAL";
        RunCase<TP>("SMAGORINSKY_GLOBAL, p = 7", 7, 7, smg);
        smg.smg = {0.2, 50.0, 1.0, false};
        RunCase<TP>("SMAGORINSKY_GLOBAL, NU_MAX = 50 m2/s, without the isotropic part, p_h = 3, p_v = 4", 3, 4, smg);
        smg.modal_filter_flag = true;
        smg.mf_h = {0.2, 1.0, 4};
        smg.mf_v = {0.0, 0.5, 2};
        RunCase<GE>("SMAGORINSKY_GLOBAL, modal filter, general operation, p_h = 3, p_v = 2", 3, 2, smg);
        FElib::common::TracerFinalize();
    });
    FElib::common::ScaleFinalize();
    return ret;
}
