/*
 * @par Description
 * Comparison of the boundary layer turbulence with the Fortran version, on the same random state over a topography
 * which jumps across the elements, on the regional and global domains: the vertical eddy viscosity, the
 * diffusivity and the turbulent kinetic energy of the MYNN Level 2 closure (AtmPhyBlDgmMynnLv2), for stable,
 * nearly neutral and unstable stratifications.
 * The Fortran side is called through compare_bl_turbulence_f.F90 in the same process.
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

#include "bl_turbulence/scale_atm_phy_bl_dgm_mynn_lv2.hpp"
#include "common/scale_cbind_scalelib.hpp"
#include "common/scale_const.hpp"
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

extern "C" {
void felib_cmp_bl_f_init(int porder_h, int porder_v, int NeGX, int NeGY, int NeGZ, double xmax, double ymax, double zmax,
                         int nlocal, double RPlanet, int* ok);
void felib_cmp_bl_f_final();
void felib_cmp_bl_f_set_vcoord(int lcdomID, int Np, int NeA, const double* GsqrtV, const double* zlev,
                               const double* G13, const double* G23);
void felib_cmp_bl_f_coef(int lcdomID, int Np, int Ne, int NeA, const double* DDENS, const double* MOMX,
                         const double* MOMY, const double* DENS_hyd, const double* PT, const double* Rtot, double* Nu,
                         double* Kh, double* TKE);
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshCubedSphereDom3D;
namespace bl = FElib::bl_turbulence;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

//! Relative to the largest |value| of the Fortran result. Where the gradients of the wind and PT are small, the rounding
//! errors of d(rho PT)/dz - PT drho/dz are amplified: a change of PT by 2e-16 of it changes Nu by 2e-12 of its
//! maximum (nearly neutral, p = 7).
constexpr double kTol = 2.0e-11;
constexpr Real kXmax = 4000.0, kYmax = 2000.0, kZTop = 12000.0, kRadius = 2.0e4;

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
                v(p, ke) = 600.0 + 500.0 * std::sin(2.0 * pi * pos(p, ke, 0) / xmax) *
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
        felib_cmp_bl_f_set_vcoord(n, np, nea, GsqrtV.Local(n).val().data(), zlev.Local(n).val().data(),
                                   G13.Local(n).val().data(), G23.Local(n).val().data());
    }
}

//! The largest difference and the largest |value| of the Fortran result.
struct Diff {
    double d = 0.0, val = 0.0;
    void Add(const double* cpp, const std::vector<double>& f)
    {
        for (size_t i = 0; i < f.size(); ++i) {
            const double x = f[i];
            d = std::max(d, cpp[i] == x ? 0.0 : std::isfinite(cpp[i] - x) ? std::abs(cpp[i] - x) : 1e300);
            val = std::max(val, std::abs(x));
        }
    }
    void Report(const std::string& name) const
    {
        std::ostringstream m;
        m << name << ": max " << val << ", relative difference " << (val > 0.0 ? d / val : d);
        Check(d <= kTol * val && val > 0.0, m.str());
    }
};

template <typename Op, typename Mesh>
void RunOnMesh(int porder_h, int porder_v, const HexahedralElement& elem, Mesh& mesh, int NeGX, int NeGY, int NeGZ,
               int nlocal_f, Real topo_x, Real topo_y)
{
    constexpr bool global = std::is_same_v<Mesh, MeshCubedSphereDom3D>;
    int ok;
    felib_cmp_bl_f_init(porder_h, porder_v, NeGX, NeGY, NeGZ, kXmax, kYmax, kZTop, nlocal_f, global ? kRadius : 0.0,
                        &ok);
    Check(ok == 1, "Fortran init (RP = double)");
    if (ok != 1) return;
    SetTopography(mesh, topo_x, topo_y, kZTop);

    const Op op(elem);
    MeshField3D DDENS("DDENS", "1", mesh), DENS_hyd("DENS_hyd", "1", mesh), MOMX("MOMX", "1", mesh),
        MOMY("MOMY", "1", mesh), PT("PT", "K", mesh), Rtot("Rtot", "1", mesh);
    MeshField3D Nu("Nu", "m2/s", mesh), Kh("Kh", "m2/s", mesh), TKE("TKE", "m2/s2", mesh);
    bl::MynnLv2Params prm;
    prm.L_INF = 80.0;  // as test.conf
    bl::AtmPhyBlDgmMynnLv2 scheme(mesh, prm);

    unsigned s = 12345u;
    const auto rnd = [&](Real lo, Real hi) {
        s = s * 1664525u + 1013904223u;
        return lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
    };
    struct Strat {
        const char* name;
        Real dptdz, noise;  // [K/m], [K]
    };
    for (const Strat st : {Strat{"stable", 4.0e-3, 0.2}, Strat{"nearly neutral", 0.0, 0.02},
                           Strat{"unstable", -4.0e-3, 0.2}}) {
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
                for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) {
                    const Real z = lc.zlev()(p, ke), hyd = 1.2 * std::exp(-z / 8.0e3), dens = hyd * rnd(0.98, 1.02);
                    DENS_hyd.Local(n).val()(p, ke) = hyd;
                    DDENS.Local(n).val()(p, ke) = dens - hyd;
                    MOMX.Local(n).val()(p, ke) = dens * (20.0 * std::sin(z / 3.0e3) + rnd(-1.0, 1.0));
                    MOMY.Local(n).val()(p, ke) = dens * (5.0 * std::cos(z / 2.0e3) + rnd(-1.0, 1.0));
                    PT.Local(n).val()(p, ke) = 300.0 + st.dptdz * z + rnd(-st.noise, st.noise);
                    Rtot.Local(n).val()(p, ke) = 287.0 * (1.0 + 0.6 * 0.016 * std::exp(-z / 3.0e3) * rnd(0.99, 1.0));
                }
            }
        }
        Exchange3D(mesh, {&DDENS, &DENS_hyd, &MOMX, &MOMY, &PT, &Rtot});
        scheme.CalVViscDiffCoef(Nu, Kh, TKE, {DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot}, &op);

        Diff diff[3];
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const size_t len = static_cast<size_t>(elem.Np()) * static_cast<size_t>(lc.Ne());
            std::vector<double> f[3] = {std::vector<double>(len), std::vector<double>(len), std::vector<double>(len)};
            const auto v = [n](const auto& x) { return x.Local(n).val().data(); };
            felib_cmp_bl_f_coef(n, elem.Np(), lc.Ne(), lc.NeA(), v(DDENS), v(MOMX), v(MOMY), v(DENS_hyd), v(PT), v(Rtot),
                                f[0].data(), f[1].data(), f[2].data());
            size_t i = 0;
            for (auto* x : {&Nu, &Kh, &TKE}) {
                x->Local(n).UpdateHost();
                diff[i].Add(v(*x), f[i]);
                ++i;
            }
        }
        const char* names[3] = {": Nu", ": Kh", ": TKE"};
        for (size_t i = 0; i < 3; ++i) diff[i].Report(std::string(st.name) + names[i]);
    }
    felib_cmp_bl_f_final();
}

template <typename Op>
void RunRegional(const std::string& name, int porder_h, int porder_v)
{
    std::cout << "Case: regional, " << name << "\n";
    const HexahedralElement elem(porder_h, porder_v, true);
    MeshCubeDom3D mesh(4, 2, 4, 0.0, kXmax, 0.0, kYmax, 0.0, kZTop, true, true, false, elem, 2, 2, 1, 1, 0);
    RunOnMesh<Op>(porder_h, porder_v, elem, mesh, 4, 2, 4, 2, kXmax, kYmax);
}

template <typename Op>
void RunGlobal(const std::string& name, int porder_h, int porder_v)
{
    std::cout << "Case: global, " << name << "\n";
    const HexahedralElement elem(porder_h, porder_v, true);
    MeshCubedSphereDom3D mesh(2, 2, 3, kRadius, 0.0, kZTop, elem, 6, 1, 0);
    RunOnMesh<Op>(porder_h, porder_v, elem, mesh, 2, 2, 3, 6, 3.0, 2.0);  // the angles
}
}  // namespace

int main()
{
    FElib::common::ScaleSetup("compare_bl_turbulence", "test.conf");
    FElib::common::ConstSyncFromFortran();
    const int ret = RunTestMain("compare_bl_turbulence", [] {
        using TP = FElib::element::ElementOperationTensorProd3D;
        using GE = FElib::element::ElementOperationGeneral;
        RunRegional<TP>("p = 7", 7, 7);
        RunRegional<GE>("general operation, p_h = 3, p_v = 4", 3, 4);
        RunGlobal<TP>("p = 3", 3, 3);
        RunGlobal<GE>("general operation, p_h = 3, p_v = 2", 3, 2);
    });
    FElib::common::ScaleFinalize();
    return ret;
}
