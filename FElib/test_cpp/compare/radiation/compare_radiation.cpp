/*
 * @par Description
 * Comparison of the radiation with the Fortran version, on the same random state over a topography which jumps
 * across the elements, on the regional and global domains:
 *  - the latitude and the insolation (radiation::SolarInsSimple and GetSolarOrbit) of all the types;
 *  - the net flux at the nodes, the fluxes at the surface and the top (RdSimple), and the heating
 *    (CalcRadiativeHeating), for both schemes and the types of the parameters.
 * The Fortran side is called through compare_radiation_f.F90 in the same process.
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
#include "radiation/scale_atm_phy_rd_dgm_common.hpp"
#include "radiation/scale_atm_phy_rd_dgm_simple.hpp"
#include "radiation/scale_cbind_atmos_solarins.hpp"

extern "C" {
void felib_cmp_rd_f_init(int porder_h, int porder_v, int NeGX, int NeGY, int NeGZ, double xmax, double ymax, double zmax,
                         int nlocal, double RPlanet, int tensorprod, int* ok);
void felib_cmp_rd_f_final();
void felib_cmp_rd_f_set_vcoord(int lcdomID, int Np, int NeA, const double* GsqrtV, const double* zlev,
                               const double* G13, const double* G23);
void felib_cmp_rd_f_solarins(int lcdomID, int Np2D, int Ne2D, const char* nml, double* lat, double* solins);
void felib_cmp_rd_f_flux(int lcdomID, int Np, int Ne, int Nh, int Nv, int Ne2D, int NeZ, const char* nml,
                         const double* DDENS, const double* DENS_hyd, const double* PRES, const double* Rtot,
                         const double* QV, const double* SOLINS, const double* SFC_TEMP, const double* SFC_ALB,
                         double* FLX_net, double* RHOH, double* flux2d);
}

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
using FElib::mesh::MeshCubedSphereDom3D;
namespace rd = FElib::radiation;
namespace vc = FElib::mesh::meshutil_vcoord;
using Real = double;
using std::size_t;

namespace {

constexpr double kTol = 1.0e-12;  //< relative to the largest |value| of the Fortran result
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
        felib_cmp_rd_f_set_vcoord(n, np, nea, GsqrtV.Local(n).val().data(), zlev.Local(n).val().data(),
                                   G13.Local(n).val().data(), G23.Local(n).val().data());
    }
}

//! The namelist for compare_radiation_f.F90. All the items are given, because the variables of the Fortran version
//! keep the values of the previous case.
std::string Namelist(const rd::RdSimpleParams& p)
{
    std::ostringstream m;
    m.precision(17);
    const auto list = [&](const char* name, const auto& a) {
        m << "V2018_" << name << "=";
        for (const Real x : a) m << x << ",";
        m << "|";
    };
    m << "&PARAM_ATMOS_PHY_RD_DGM_SIMPLE|SIMPLE_RD_TYPE='" << p.simple_rd_type << "',|"
      << "V2018_GRAY_OPTDEPTH_PARAMS_TYPE='" << p.gray_params_type << "',|"
      << "V2018_LWbnd2SWbnd1_OPTDEPTH_PARAMS_TYPE='" << p.bnd_params_type << "',|";
    list("GRAY_OPTDEPTH_LW_PARAMS", p.gray_optdepth_lw);
    list("LWbnd2SWbnd1_OPTDEPTH_SW_PARAMS", p.bnd_optdepth_sw);
    list("LWbnd2SWbnd1_OPTDEPTH_LW_PARAMS", p.bnd_optdepth_lw);
    list("LWbnd2SWbnd1_OPTDEPTH_LW_window_PARAMS", p.bnd_optdepth_lw_window);
    m << "V2018_LWbnd2SWbnd1_LW_window_FRAC=" << p.bnd_lw_window_frac
      << ",|V2018_LWbnd2SWbnd1_OPTDEPTH_SW_kadd=" << p.bnd_sw_kadd
      << ",|V2018_LWbnd2SWbnd1_OPTDEPTH_SW_QV_above_MOT=" << p.bnd_sw_qv_above_mot
      << ",|DiffusivityFactor=" << p.diffusivity_factor << ",|pCO2=" << p.pCO2 << ",|/|";
    return m.str();
}

struct RdCase {
    std::string name;
    rd::RdSimpleParams prm;
};

std::vector<RdCase> RdCases()
{
    std::vector<RdCase> c(5);
    c[0].name = "Gray, V2018";
    c[1].name = "Gray, BO2013";
    c[1].prm.gray_params_type = "BO2013";
    c[2].name = "Gray, USER, CO2, diffusivity factor";
    c[2].prm.gray_params_type = "USER";
    c[2].prm.gray_optdepth_lw = {0.2, 1.5, 1500.0, 0.2};
    c[2].prm.diffusivity_factor = 1.66;
    c[2].prm.pCO2 = 720.0;
    c[3].name = "LWbnd2+SWbnd1, V2018, CO2";
    c[3].prm.simple_rd_type = "LWbnd2+SWbnd1";
    c[3].prm.pCO2 = 560.0;
    c[4].name = "LWbnd2+SWbnd1, USER";
    auto& u = c[4].prm;
    u.simple_rd_type = "LWbnd2+SWbnd1";
    u.bnd_params_type = "USER";
    u.bnd_optdepth_sw = {0.05, 0.003};
    u.bnd_optdepth_lw = {0.2, 20.0, 200.0, 0.1};
    u.bnd_optdepth_lw_window = {0.3, 100.0, 9000.0, 0.05};
    u.bnd_lw_window_frac = 0.3;
    u.bnd_sw_kadd = 7;
    u.bnd_sw_qv_above_mot = 2.0e-3;
    u.pCO2 = 280.0;
    return c;
}

//! The largest difference and the largest |value| of the Fortran result.
struct Diff {
    double d = 0.0, val = 0.0;
    void Add(const double* cpp, const std::vector<double>& f, size_t offset, size_t num)
    {
        for (size_t i = 0; i < num; ++i) {
            const double x = f[offset + i];
            d = std::max(d, cpp[i] == x ? 0.0 : std::isfinite(cpp[i] - x) ? std::abs(cpp[i] - x) : 1e300);
            val = std::max(val, std::abs(x));
        }
    }
    void Report(const std::string& name, bool zero = false) const
    {
        std::ostringstream m;
        m << name << ": max " << val << ", relative difference " << (val > 0.0 ? d / val : d);
        Check(zero ? d == 0.0 && val == 0.0 : d <= kTol * val && val > 0.0, m.str());
    }
};

template <typename Mesh>
void CompareInsolation(const Mesh& mesh, bool global, MeshField2D& SOLINS)
{
    const auto run = [&](const std::string& type, const rd::SolarInsParams& p, const std::string& items) {
        const rd::SolarInsSimple solar(p, rd::GetSolarOrbit(p));
        solar.Get(SOLINS);
        const std::string nml = "&PARAM_ATMOS_SOLARINS_SIMPLE|SOLARINS_TYPE='" + type + "',|" + items + "/|";
        Diff lat, sol;
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = *mesh.LocalMesh(n).LcMesh2D();
            const size_t len = lc.lat().extent(0) * static_cast<size_t>(lc.Ne());
            std::vector<double> flat(len), fsol(len);
            felib_cmp_rd_f_solarins(n, static_cast<int>(lc.lat().extent(0)), lc.Ne(), nml.c_str(), flat.data(),
                                    fsol.data());
            lat.Add(lc.lat().data(), flat, 0, len);
            sol.Add(SOLINS.Local(n).val().data(), fsol, 0, len);
        }
        lat.Report("latitude", !global);
        sol.Report("insolation, " + type);
    };
    rd::SolarInsParams p;
    p.solarins_type = "CONST";
    p.const_flux = 300.0;
    run("CONST", p, "CONST_FLUX=300.0D0,|");
    p.solarins_type = "FRIERSON2006";
    p.frierson2006_delta_s = 1.2;
    run("FRIERSON2006", p, "FRIERSON2006_DELTA_s=1.2D0,|");
    p.solarins_type = "ANNUAL_MEAN";
    p.annual_mean_year = 2001;
    p.orbit_reference_year = 1990;
    p.annual_samples_per_day = 2;
    run("ANNUAL_MEAN", p, "ANNUAL_MEAN_YEAR=2001,|ORBIT_REFERENCE_YEAR=1990,|ANNUAL_SAMPLES_PER_DAY=2,|");
}

template <typename Op, typename Mesh>
void RunOnMesh(int porder_h, int porder_v, const HexahedralElement& elem, Mesh& mesh, int NeGX, int NeGY, int NeGZ,
               int nlocal_f, Real topo_x, Real topo_y)
{
    constexpr bool global = std::is_same_v<Mesh, MeshCubedSphereDom3D>;
    int ok;
    felib_cmp_rd_f_init(porder_h, porder_v, NeGX, NeGY, NeGZ, kXmax, kYmax, kZTop, nlocal_f, global ? kRadius : 0.0,
                        std::is_same_v<Op, FElib::element::ElementOperationTensorProd3D>, &ok);
    Check(ok == 1, "Fortran init (RP = double)");
    if (ok != 1) return;
    SetTopography(mesh, topo_x, topo_y, kZTop);

    const Op op(elem);
    const auto& mesh2D = mesh.Mesh2D();
    MeshField2D SOLINS("SOLINS", "W/m2", mesh2D), SFC_TEMP("SFC_TEMP", "K", mesh2D), SFC_ALB("SFC_ALB", "1", mesh2D);
    CompareInsolation(mesh, global, SOLINS);

    MeshField3D DDENS("DDENS", "1", mesh), DENS_hyd("DENS_hyd", "1", mesh), PRES("PRES", "1", mesh),
        Rtot("Rtot", "1", mesh), QV("QV", "1", mesh), FLX("FLX", "1", mesh), RHOH("RHOH", "1", mesh);
    unsigned s = 12345u;
    const auto rnd = [&](Real lo, Real hi) {
        s = s * 1664525u + 1013904223u;
        return lo + (hi - lo) * static_cast<double>(s >> 8) / static_cast<double>(1u << 24);
    };
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto& lc = mesh.LocalMesh(n);
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            for (size_t p = 0; p < static_cast<size_t>(elem.Np()); ++p) {
                const Real z = lc.zlev()(p, ke), pres = 1.0e5 * std::exp(-z / 8.0e3) * rnd(0.99, 1.01);
                const Real t = 295.0 - 6.0e-3 * z + rnd(-3.0, 3.0), r = rnd(287.0, 290.0);
                PRES.Local(n).val()(p, ke) = pres;
                Rtot.Local(n).val()(p, ke) = r;
                DENS_hyd.Local(n).val()(p, ke) = 1.2 * std::exp(-z / 8.0e3);
                DDENS.Local(n).val()(p, ke) = pres / (r * t) - DENS_hyd.Local(n).val()(p, ke);
                QV.Local(n).val()(p, ke) = 0.016 * std::exp(-z / 3.0e3) * rnd(0.5, 1.0);
            }
        }
        for (size_t i = 0; i < static_cast<size_t>(elem.Nfp_v()) * static_cast<size_t>(lc.Ne2D()); ++i) {
            SFC_TEMP.Local(n).val().data()[i] = rnd(285.0, 305.0);
            SFC_ALB.Local(n).val().data()[i] = rnd(0.0, 0.5);
        }
    }
    for (auto* f : {&DDENS, &DENS_hyd, &PRES, &Rtot, &QV}) f->UpdateDevice();
    for (auto* f : {&SFC_TEMP, &SFC_ALB}) f->UpdateDevice();

    std::vector<MeshField2D> f2d;
    for (int i = 0; i < 8; ++i) f2d.emplace_back("f2d", "W/m2", mesh2D);
    for (const RdCase& c : RdCases()) {
        rd::RdSimple scheme(mesh, c.prm);
        scheme.CalcFlux(FLX, {f2d[0], f2d[1], f2d[2], f2d[3]}, {f2d[4], f2d[5], f2d[6], f2d[7]},
                        {DDENS, DENS_hyd, PRES, Rtot, &QV}, SOLINS, SFC_TEMP, SFC_ALB);
        rd::CalcRadiativeHeating(RHOH, FLX, &op);
        FLX.UpdateHost();
        RHOH.UpdateHost();
        for (auto& f : f2d) f.UpdateHost();

        Diff net, heat, flux[8];
        for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
            const auto& lc = mesh.LocalMesh(n);
            const size_t len = static_cast<size_t>(elem.Np()) * static_cast<size_t>(lc.Ne());
            const size_t len2d = static_cast<size_t>(elem.Nfp_v()) * static_cast<size_t>(lc.Ne2D());
            std::vector<double> fnet(len), fheat(len), f8(len2d * 8);
            const auto v = [n](const auto& f) { return f.Local(n).val().data(); };
            felib_cmp_rd_f_flux(n, elem.Np(), lc.Ne(), elem.Nfp_v(), elem.Nnode_v(), lc.Ne2D(), lc.NeZ(),
                                Namelist(c.prm).c_str(), v(DDENS), v(DENS_hyd), v(PRES), v(Rtot), v(QV), v(SOLINS), v(SFC_TEMP),
                                v(SFC_ALB), fnet.data(), fheat.data(), f8.data());
            net.Add(v(FLX), fnet, 0, len);
            heat.Add(v(RHOH), fheat, 0, len);
            for (size_t i = 0; i < 8; ++i) flux[i].Add(v(f2d[i]), f8, i * len2d, len2d);
        }
        net.Report(c.name + ": net flux");
        heat.Report(c.name + ": RHOH");
        const char* names[8] = {"SFLX_LW_up",   "SFLX_LW_dn",   "SFLX_SW_up",   "SFLX_SW_dn",
                                "TOMFLX_LW_up", "TOMFLX_LW_dn", "TOMFLX_SW_up", "TOMFLX_SW_dn"};
        for (size_t i = 0; i < 8; ++i) flux[i].Report(c.name + ": " + names[i], i == 5);
    }
    felib_cmp_rd_f_final();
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
    FElib::common::ScaleSetup("compare_radiation", "test.conf");
    FElib::common::ConstSyncFromFortran();
    FElib::common::CalendarSetup();
    const int ret = RunTestMain("compare_radiation", [] {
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
