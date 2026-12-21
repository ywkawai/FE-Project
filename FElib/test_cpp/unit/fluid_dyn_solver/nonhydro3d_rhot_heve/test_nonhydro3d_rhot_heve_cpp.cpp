/*
 * @par Description
 * Unit test of the HEVE tendency of the regional nonhydrostatic 3D dynamical
 * core with the RHOT scheme (fluid_dyn_solver::nonhydro3d::RhotHeve and
 * GetEbndFlux, FElib/src_cpp/fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.*),
 * without the Fortran version (the comparison with it is
 * FElib/test_cpp/compare/heve_tend):
 *  - a constant state on a flat box: the fluxes have no divergence and no jump,
 *    so the tendencies reduce to the closed forms of the source terms (gravity
 *    through VFilterPM1, Coriolis, DPhydDx/y and the tendencies of physical
 *    processes, with the heating RHOH_p);
 *  - conservation: with pseudo-random fields over a topography that jumps across
 *    the elements (periodic box), the integrals of Gsqrt * X_dt vanish for DENS,
 *    RHOT, MOMX and MOMY when the source terms are zero (the flux form with a
 *    single-valued numerical flux and the LGL quadrature);
 *  - the tensor-product and the general element operators give the same tendencies;
 *  - the face normals of a box mesh pass CheckFaceNormal, and the argument checks.
 * The fields are filled on the host, copied to the device, processed there and
 * copied back; the halos are filled by the halo exchange (MPI_COMM_SELF).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/scale_const.hpp"
#include "cpp_test_harness_mpi.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "element/scale_element_operation.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_rhot_heve.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_meshutil_vcoord.hpp"
#include "utility/dual_array.hpp"

using namespace FElib::test;
using FElib::data::MeshField2D;
using FElib::data::MeshField3D;
using FElib::element::ElementOperationGeneral;
using FElib::element::ElementOperationTensorProd3D;
using FElib::element::HexahedralElement;
using FElib::mesh::MeshCubeDom3D;
namespace nh = FElib::fluid_dyn_solver::nonhydro3d;
using Real = double;
using std::size_t;

namespace {

// The inputs of CalTend, in its order (CORIOLIS apart).
enum In { DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, DPhydDx, DPhydDy,
          DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, kNumIn };
enum Out { DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, kNumOut };

//! The fields of one CalTend call on a mesh.
struct Fields {
    std::vector<MeshField3D> in, out;
    MeshField2D coriolis;

    explicit Fields(const MeshCubeDom3D& mesh) : coriolis("CORIOLIS", "1/s", mesh.MeshRect2D())
    {
        in.reserve(kNumIn);
        out.reserve(kNumOut);
        for (int i = 0; i < kNumIn; ++i) in.emplace_back("in" + std::to_string(i), "1", mesh);
        for (int i = 0; i < kNumOut; ++i) out.emplace_back("out" + std::to_string(i), "1", mesh);
    }
    const nh::LocalMeshField3D& I(int i) const { return in[static_cast<size_t>(i)].Local(0); }

    template <typename Op>
    void CalTend(nh::RhotHeve& s, const Op& op)
    {
        s.CalTend(out[0].Local(0), out[1].Local(0), out[2].Local(0), out[3].Local(0), out[4].Local(0), I(DDENS),
                  I(MOMX), I(MOMY), I(MOMZ), I(DRHOT), I(DPRES), I(DENS_hyd), I(PRES_hyd), I(THERM_hyd),
                  coriolis.Local(0), I(Rtot), I(CPtot), I(DPhydDx), I(DPhydDy), I(DENS_tp), I(MOMX_tp), I(MOMY_tp),
                  I(MOMZ_tp), I(RHOT_tp), I(RHOH_p), op);
        for (auto& f : out) f.UpdateHost();
    }
};

//! Fills the whole field (with the halo) with c.
void FillConst(MeshField3D& f, Real c)
{
    auto v = f.Local(0).val();
    for (size_t i = 0; i < v.extent(0) * v.extent(1); ++i) v.data()[i] = c;
}

//! Deterministic pseudo-random values in [lo, hi) in the interior of f.
void FillRandom(MeshField3D& f, unsigned seed, Real lo, Real hi)
{
    auto v = f.Local(0).val();
    const size_t ne = static_cast<size_t>(f.Local(0).Mesh().Ne());
    unsigned s = seed * 2654435761u + 12345u;
    for (size_t i = 0; i < v.extent(0) * ne; ++i) {
        s = s * 1664525u + 1013904223u;
        v.data()[i] = lo + (hi - lo) * static_cast<Real>(s >> 8) / static_cast<Real>(1u << 24);
    }
}

//! Copies the fields to the device and fills their halos by the halo exchange.
void Exchange(const MeshCubeDom3D& mesh, std::vector<MeshField3D*> f)
{
    for (auto* x : f) x->UpdateDevice();
    FElib::data::MeshFieldCommCubeDom3D comm(MPI_COMM_SELF, static_cast<int>(f.size()), 0, 0, mesh);
    comm.Put(std::vector<const FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    comm.Exchange();
    comm.Get(std::vector<FElib::data::MeshFieldBase*>(f.begin(), f.end()), 0);
    for (auto* x : f) x->UpdateHost();
}

void TestFaceNormal()
{
    std::cout << "TestFaceNormal\n";
    const HexahedralElement elem(2, 3, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, false, true, false, elem, 1, 1, 1, 1, 0);
    bool ok = true;
    try {
        nh::CheckFaceNormal(mesh);
        nh::RhotHeve s(mesh);
    } catch (const std::exception&) {
        ok = false;
    }
    Check(ok, "a box mesh passes CheckFaceNormal (RhotHeve constructor)");
}

//! A constant state on a flat periodic box: the tendencies are the source terms.
template <typename Op>
void CheckConstantState(const std::string& name, int ph, int pv)
{
    const HexahedralElement elem(ph, pv, true);
    const MeshCubeDom3D mesh(3, 2, 2, 0.0, 3000.0, 0.0, 2000.0, 0.0, 2000.0, true, true, true, elem, 1, 1, 1, 1, 0);
    Fields f(mesh);
    const Real v[kNumIn] = {0.01, 5.0,    -3.0,   2.0,  1.0,  50.0, 1.1,  9.0e4, 300.0, 287.0,
                            1004.0, 0.02, -0.03, 1e-5, 1e-3, -2e-3, 3e-3, 4e-3, 0.5};
    for (int i = 0; i < kNumIn; ++i) {
        FillConst(f.in[static_cast<size_t>(i)], v[i]);
        f.in[static_cast<size_t>(i)].UpdateDevice();
    }
    const Real cor = 1.0e-4;
    {
        auto c = f.coriolis.Local(0).val();
        for (size_t i = 0; i < c.extent(0) * c.extent(1); ++i) c.data()[i] = cor;
        f.coriolis.UpdateDevice();
    }
    nh::RhotHeve s(mesh);
    f.CalTend(s, Op(elem));

    const Real grav = FElib::common::Const().GRAV;
    const Real want[kNumOut] = {
        v[DENS_tp], -v[DPhydDx] + cor * v[MOMY] + v[MOMX_tp], -v[DPhydDy] - cor * v[MOMX] + v[MOMY_tp],
        -grav * v[DDENS] + v[MOMZ_tp],
        v[RHOT_tp] + v[RHOH_p] * v[Rtot] * (v[THERM_hyd] + v[DRHOT]) / (v[CPtot] * (v[PRES_hyd] + v[DPRES]))};
    const char* oname[kNumOut] = {"DENS_dt", "MOMX_dt", "MOMY_dt", "MOMZ_dt", "RHOT_dt"};
    for (int o = 0; o < kNumOut; ++o) {
        const auto val = f.out[static_cast<size_t>(o)].Local(0).val();
        Real err = 0.0;
        for (size_t i = 0; i < val.extent(0) * static_cast<size_t>(mesh.LocalMesh(0).Ne()); ++i) {
            err = std::max(err, std::abs(val.data()[i] - want[o]));
        }
        std::ostringstream m;
        m << name << ": constant state, " << oname[o] << " = closed form (err " << err << ")";
        Check(err <= 1e-10, m.str());
    }
}

void TestConstantState()
{
    std::cout << "TestConstantState\n";
    CheckConstantState<ElementOperationTensorProd3D>("tensor-product p=3", 3, 3);
    CheckConstantState<ElementOperationGeneral>("general p_h=3 p_v=2", 3, 2);
}

//! Random fields over a topography on a periodic box (no source terms).
struct RandomCase {
    HexahedralElement elem;
    MeshCubeDom3D mesh;
    Fields f;

    RandomCase(int ph, int pv)
        : elem(ph, pv, true),
          mesh(3, 2, 2, 0.0, 3000.0, 0.0, 2000.0, 0.0, 2000.0, true, true, true, elem, 1, 1, 1, 1, 0),
          f(mesh)
    {
        SetTopography();
        const Real range[kNumIn][2] = {{-0.01, 0.01}, {-10.0, 10.0}, {-10.0, 10.0}, {-5.0, 5.0}, {-1.0, 1.0},
                                       {-100.0, 100.0}, {0.9, 1.2}, {8.0e4, 1.0e5}, {280.0, 340.0}, {287.0, 290.0},
                                       {1004.0, 1010.0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {0, 0},
                                       {0, 0}};
        std::vector<MeshField3D*> all;
        for (int i = 0; i < kNumIn; ++i) {
            FillRandom(f.in[static_cast<size_t>(i)], static_cast<unsigned>(i + 7), range[i][0], range[i][1]);
            all.push_back(&f.in[static_cast<size_t>(i)]);
        }
        Exchange(mesh, all);
        f.coriolis.UpdateDevice();  // zero
    }

    //! A smooth topography plus an offset per element (the metrics jump across the faces).
    void SetTopography()
    {
        const Real zTop = 2000.0, pi = std::acos(-1.0);
        MeshField2D topo("topo", "m", mesh.MeshRect2D());
        const auto& lc2 = mesh.MeshRect2D().LocalMesh(0);
        const auto pos = lc2.pos_en();
        auto v = topo.Local(0).val();
        for (size_t ke = 0; ke < pos.extent(1); ++ke) {
            for (size_t p = 0; p < pos.extent(0); ++p) {
                v(p, ke) = 150.0 + 200.0 * std::sin(2.0 * pi * pos(p, ke, 0) / 3000.0) *
                                       std::cos(2.0 * pi * pos(p, ke, 1) / 2000.0) +
                           20.0 * std::sin(1.7 * static_cast<Real>(ke) + 0.3);
            }
        }
        topo.UpdateDevice();
        FElib::data::MeshFieldCommRectDom2D comm(MPI_COMM_SELF, 1, 0, 0, mesh.MeshRect2D());
        comm.Put({&topo}, 0);
        comm.Exchange();
        comm.Get({&topo}, 0);
        topo.UpdateHost();

        MeshField3D G13("G13", "1", mesh), G23("G23", "1", mesh), zlev("zlev", "m", mesh), GsqrtV("GsqrtV", "1", mesh);
        const auto& lc = mesh.LocalMesh(0);
        FElib::mesh::meshutil_vcoord::GetMetric(G13.Local(0).val(), G23.Local(0).val(), zlev.Local(0).val(),
                                                GsqrtV.Local(0).val(), topo.Local(0).val(), zTop,
                                                FElib::mesh::meshutil_vcoord::kTerrainFollowingID, lc, lc2);
        Exchange(mesh, {&G13, &G23, &zlev, &GsqrtV});
        mesh.SetGeometricWithVCoord(0, GsqrtV.Local(0).val(), zlev.Local(0).val(), G13.Local(0).val(),
                                    G23.Local(0).val());
    }
};

template <typename Op>
void CheckConservation(const std::string& name, int ph, int pv)
{
    RandomCase rc(ph, pv);
    nh::RhotHeve s(rc.mesh);
    rc.f.CalTend(s, Op(rc.elem));

    const auto& lc = rc.mesh.LocalMesh(0);
    const auto w = rc.elem.IntWeightLgl();
    const auto J = lc.J();
    const auto g = lc.Gsqrt();
    const int outs[] = {DENS_dt, RHOT_dt, MOMX_dt, MOMY_dt};
    const char* oname[] = {"DENS", "RHOT", "MOMX", "MOMY"};
    for (int k = 0; k < 4; ++k) {
        const auto val = rc.f.out[static_cast<size_t>(outs[k])].Local(0).val();
        Real sum = 0.0, sabs = 0.0;
        for (size_t ke = 0; ke < static_cast<size_t>(lc.Ne()); ++ke) {
            for (size_t p = 0; p < val.extent(0); ++p) {
                const Real x = w(p) * J(p, ke) * g(p, ke) * val(p, ke);
                sum += x;
                sabs += std::abs(x);
            }
        }
        std::ostringstream m;
        m << name << ": integral of Gsqrt * " << oname[k] << "_dt vanishes (rel. " << std::abs(sum) / sabs << ")";
        Check(sabs > 0.0 && std::abs(sum) <= 1e-12 * sabs, m.str());
    }
}

void TestConservation()
{
    std::cout << "TestConservation\n";
    CheckConservation<ElementOperationTensorProd3D>("tensor-product p=3", 3, 3);
    CheckConservation<ElementOperationGeneral>("general p_h=3 p_v=2", 3, 2);
}

void TestOperatorsAgree()
{
    std::cout << "TestOperatorsAgree\n";
    RandomCase rc(3, 3);
    nh::RhotHeve s(rc.mesh);
    rc.f.CalTend(s, ElementOperationTensorProd3D(rc.elem));
    std::vector<std::vector<Real>> a;
    for (const auto& o : rc.f.out) {
        const auto v = o.Local(0).val();
        a.emplace_back(v.data(), v.data() + v.extent(0) * static_cast<size_t>(rc.mesh.LocalMesh(0).Ne()));
    }
    rc.f.CalTend(s, ElementOperationGeneral(rc.elem));
    for (size_t k = 0; k < a.size(); ++k) {
        const Real* b = rc.f.out[k].Local(0).val().data();
        Real d = 0.0, m = 1e-300;
        for (size_t i = 0; i < a[k].size(); ++i) {
            d = std::max(d, std::abs(a[k][i] - b[i]));
            m = std::max(m, std::abs(a[k][i]));
        }
        std::ostringstream msg;
        msg << "tensor-product and general operators agree, output " << k << " (rel. " << d / m << ")";
        Check(d <= 1e-12 * m, msg.str());
    }
}

void TestArgumentChecks()
{
    std::cout << "TestArgumentChecks\n";
    const HexahedralElement elem(2, 2, true);
    const MeshCubeDom3D mesh(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, true, elem, 1, 1, 1, 1, 0);
    const MeshCubeDom3D mesh_b(2, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, true, elem, 1, 1, 1, 1, 0);
    Fields f(mesh), fb(mesh_b);
    nh::RhotHeve s(mesh);
    const ElementOperationTensorProd3D op(elem);
    const auto& I = [&](int i) -> const nh::LocalMeshField3D& { return f.I(i); };

    CheckThrows(
        [&] {
            s.CalTend(f.out[0].Local(0), f.out[1].Local(0), f.out[2].Local(0), f.out[3].Local(0), fb.out[4].Local(0),
                      I(DDENS), I(MOMX), I(MOMY), I(MOMZ), I(DRHOT), I(DPRES), I(DENS_hyd), I(PRES_hyd),
                      I(THERM_hyd), f.coriolis.Local(0), I(Rtot), I(CPtot), I(DPhydDx), I(DPhydDy), I(DENS_tp),
                      I(MOMX_tp), I(MOMY_tp), I(MOMZ_tp), I(RHOT_tp), I(RHOH_p), op);
        },
        "CalTend: a field on another local mesh throws");
    CheckThrows(
        [&] {
            s.CalTend(f.out[0].Local(0), f.out[1].Local(0), f.out[2].Local(0), f.out[3].Local(0), f.out[4].Local(0),
                      I(DDENS), I(MOMX), I(MOMY), I(MOMZ), I(DRHOT), I(DPRES), I(DENS_hyd), I(PRES_hyd),
                      I(THERM_hyd), fb.coriolis.Local(0), I(Rtot), I(CPtot), I(DPhydDx), I(DPhydDy), I(DENS_tp),
                      I(MOMX_tp), I(MOMY_tp), I(MOMZ_tp), I(RHOT_tp), I(RHOH_p), op);
        },
        "CalTend: CORIOLIS on another 2D local mesh throws");
    const HexahedralElement elem3(3, 3, true);
    const ElementOperationTensorProd3D op3(elem3);
    CheckThrows(
        [&] {
            s.CalTend(f.out[0].Local(0), f.out[1].Local(0), f.out[2].Local(0), f.out[3].Local(0), f.out[4].Local(0),
                      I(DDENS), I(MOMX), I(MOMY), I(MOMZ), I(DRHOT), I(DPRES), I(DENS_hyd), I(PRES_hyd),
                      I(THERM_hyd), f.coriolis.Local(0), I(Rtot), I(CPtot), I(DPhydDx), I(DPhydDy), I(DENS_tp),
                      I(MOMX_tp), I(MOMY_tp), I(MOMZ_tp), I(RHOT_tp), I(RHOH_p), op3);
        },
        "CalTend: an operator of another element throws");
    FElib::utility::DualArray<Real> d(static_cast<size_t>(elem.NfpTot()) * 4 * static_cast<size_t>(mesh.LocalMesh(0).Ne()));
    CheckThrows(
        [&] {
            nh::GetEbndFlux(d.DeviceView<3>(static_cast<size_t>(elem.NfpTot()), size_t{4},
                                            static_cast<size_t>(mesh.LocalMesh(0).Ne())),
                            I(DDENS), I(MOMX), I(MOMY), I(MOMZ), I(DRHOT), I(DPRES), I(DENS_hyd), I(PRES_hyd),
                            I(THERM_hyd));
        },
        "GetEbndFlux: del_flux of another shape throws");
}

}  // namespace

int main(int argc, char** argv)
{
    return RunMPITestMain("test_nonhydro3d_rhot_heve_cpp", argc, argv, [] {
        TestFaceNormal();
        TestConstantState();
        TestConservation();
        TestOperatorsAgree();
        TestArgumentChecks();
    });
}
