// Test of the coupler of the C++ version of the model (src/coupler): the values given to the ocean and the
// atmosphere, their means over several puts, components with different time steps, and the error for different meshes.
// One MPI process.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "../model_test_util.hpp"
#include "coupler/coupler.hpp"
#include "cpp_test_harness.hpp"
#include "felib/common.hpp"
#include "ocean/ocean_component.hpp"

using namespace FElib;
using namespace FElib::common;
using namespace FElib::test;
using namespace ScaleDG;
using namespace ScaleDG::test;
using data::MeshField2D;
using data::MeshField3D;
using V = OceanVars;
using std::size_t;

namespace {

//! The horizontal mesh is that of the ocean below; the vertical ones are different.
MeshParamsRM AtmParamsRM()
{
    MeshParamsRM p;
    p.NeX = 2;
    p.NeY = 3;
    p.NeZ = 3;
    p.PolyOrder_h = 3;
    p.PolyOrder_v = 4;
    return p;
}
MeshParamsGM AtmParamsGM()
{
    MeshParamsGM p;
    p.NeGX = p.NeGY = 2;
    p.NeZ = 3;
    p.PolyOrder_h = 3;
    p.PolyOrder_v = 4;
    return p;
}
const std::string kOcnRM = "&PARAM_OCEAN_MESH dom_zmin=-30D0, dom_zmax=0D0, NeX=2, NeY=3, NeZ=1, PolyOrder_h=3, "
                           "PolyOrder_v=2 /\n";
const std::string kOcnGM = "&PARAM_OCEAN_MESH dom_zmin=-30D0, dom_zmax=0D0, NeGX=2, NeGY=2, NeZ=1, PolyOrder_h=3, "
                           "PolyOrder_v=2 /\n";

//! The two components of the test: fields on the mesh of the atmosphere, and the variables of the ocean.
struct Model {
    element::HexahedralElement elem;
    std::unique_ptr<mesh::MeshBase3D> atm_mesh;
    MeshField3D DDENS, MOMX, MOMY, MOMZ, DENS_hyd, PRES, Rtot, QV;
    MeshField2D SW_dn, LW_dn;
    std::vector<MeshField2D> sfc;  // of the atmosphere, in the order of Coupler::SfcState
    std::string conf;
    file::FileRestartMeshField restart;
    OceanMesh ocn_mesh;
    OceanVars ocn;
    Coupler cpl;

    Model(const ProcContext& proc, bool global)
        : elem(3, 4, false),
          atm_mesh(global ? static_cast<mesh::MeshBase3D*>(
                                new mesh::MeshCubedSphereDom3D(MakeMesh(AtmParamsGM(), elem, proc)))
                          : new mesh::MeshCubeDom3D(MakeMesh(AtmParamsRM(), elem, proc))),
          DDENS("DDENS", "", *atm_mesh), MOMX("MOMX", "", *atm_mesh), MOMY("MOMY", "", *atm_mesh),
          MOMZ("MOMZ", "", *atm_mesh), DENS_hyd("DENS_hyd", "", *atm_mesh), PRES("PRES", "", *atm_mesh),
          Rtot("Rtot", "", *atm_mesh), QV("QV", "", *atm_mesh), SW_dn("SW_dn", "", atm_mesh->Mesh2D()),
          LW_dn("LW_dn", "", atm_mesh->Mesh2D()),
          conf(Conf(global ? kOcnGM : kOcnRM)),
          restart(file::RestartFileInfo{}, proc.myrank),
          ocn_mesh(proc, conf, global ? "GLOBAL" : "REGIONAL"),
          ocn(ocn_mesh, conf, restart),
          cpl(*atm_mesh, ocn_mesh.Mesh())
    {
        for (int i = 0; i < 8; ++i) sfc.emplace_back("sfc", "", atm_mesh->Mesh2D());
    }

    Coupler::AtmState Atm() const
    {
        return {DDENS, MOMX, MOMY, MOMZ, DENS_hyd, PRES, Rtot, QV, SW_dn, LW_dn};
    }
    Coupler::SfcState Sfc() { return {sfc[0], sfc[1], sfc[2], sfc[3], sfc[4], sfc[5], sfc[6], sfc[7]}; }

    //! The state of the atmosphere at the time t.
    void SetAtm(double t)
    {
        const auto f = [t](double mean, double amp, int id) {
            return [=](int n, size_t p, size_t ke) { return mean + amp * (Noise(n + id, p, ke) + 0.1 * t); };
        };
        SetField(DDENS, f(0.0, 0.01, 0));
        SetField(DENS_hyd, f(1.2, 0.05, 1));
        SetField(MOMX, f(5.0, 2.0, 2));
        SetField(MOMY, f(-3.0, 1.0, 3));
        SetField(MOMZ, f(0.0, 0.5, 4));
        SetField(PRES, f(1.0e5, 1.0e3, 5));
        SetField(Rtot, f(288.0, 1.0, 6));
        SetField(QV, f(0.01, 0.002, 7));
        SetField(SW_dn, f(340.0, 20.0, 8));
        SetField(LW_dn, f(390.0, 10.0, 9));
    }
    //! The state of the ocean at the time t: variable i of Coupler::SfcState.
    static double OcnState(double t, int i, int n, size_t p, size_t ke)
    {
        return 100.0 * i + Noise(n + i, p, ke) + t * (i + 1);
    }
    void SetOcn(double t)
    {
        auto& f = ocn.SfcFluxes();
        MeshField2D* const state[] = {&ocn.Aux2DVars()[V::SFC_TEMP], &ocn.Aux2DVars()[V::SFC_ALB_VIS_dir],
                                      &f[V::SFLX_MW], &f[V::SFLX_MU], &f[V::SFLX_MV],
                                      &f[V::SFLX_SH], &f[V::SFLX_LH], &f[V::SFLX_QV]};
        for (int i = 0; i < 8; ++i) {
            SetField(*state[i], [&](int n, size_t p, size_t ke) { return OcnState(t, i, n, p, ke); });
        }
    }

    //! What the ocean must get from the present state of the atmosphere, from the definitions (on the host).
    double ExpectedAtm(int i, int n, size_t h, size_t ke) const
    {
        const auto v = [&](const MeshField3D& f, size_t k) {
            return f.Local(n).val()(static_cast<size_t>(elem.Hslice()(h, k)), ke);
        };
        const double dens = v(DENS_hyd, 0) + v(DDENS, 0);
        switch (i) {
            case V::ATM_SFC_DENS: return dens;
            case V::ATM_SFC_PRES: return v(PRES, 0);
            case V::ATM_TEMP: return v(PRES, 0) / (v(Rtot, 0) * dens);
            case V::ATM_U: return v(MOMX, 0) / dens;
            case V::ATM_V: return v(MOMY, 0) / dens;
            case V::ATM_W: return v(MOMZ, 1) / dens;
            case V::ATM_QV: return v(QV, 0);
            case V::ATM_SW_dn: return SW_dn.Local(n).val()(h, ke);
            case V::ATM_LW_dn: return LW_dn.Local(n).val()(h, ke);
            default: {  // ATM_ZLEV: uniform elements of 10 km / 3, LGL nodes of p = 4
                return 10.0e3 / 3.0 * 0.5 * (1.0 - std::sqrt(3.0 / 7.0));
            }
        }
    }
    //! The expected values of all the variables: [i][n][h + ke * Nfp].
    std::vector<std::vector<std::vector<double>>> AllExpectedAtm() const
    {
        std::vector<std::vector<std::vector<double>>> l(V::kAtmNum);
        for (int i = 0; i < V::kAtmNum; ++i) {
            for (int n = 0; n < atm_mesh->LocalMeshNum(); ++n) {
                l[static_cast<size_t>(i)].emplace_back();
                for (size_t ke = 0; ke < static_cast<size_t>(atm_mesh->LocalMesh(n).Ne2D()); ++ke) {
                    for (size_t h = 0; h < Nh(); ++h) {
                        l[static_cast<size_t>(i)].back().push_back(ExpectedAtm(i, n, h, ke));
                    }
                }
            }
        }
        return l;
    }
    size_t Nh() const { return static_cast<size_t>(elem.Nfp_v()); }

    //! The maximum relative error of AtmVars of the ocean, compared with the mean of the states.
    double AtmError(const std::vector<std::vector<std::vector<std::vector<double>>>>& states)
    {
        double err = 0.0;
        for (int i = 0; i < V::kAtmNum; ++i) {
            double scale = 0.0;
            const double e = MaxError(ocn.AtmVars()[i], [&](int n, size_t h, size_t ke) {
                double sum = 0.0;
                for (const auto& s : states) sum += s[static_cast<size_t>(i)][static_cast<size_t>(n)][h + ke * Nh()];
                const double mean = sum / static_cast<double>(states.size());
                scale = std::max(scale, std::abs(mean));
                return mean;
            });
            const double r = e / scale;
            err = r <= err ? err : r;  // NaN is an error
        }
        return err;
    }
    //! The maximum relative error of the state of the surface, compared with that of the ocean at the time t.
    double SfcError(double t)
    {
        double err = 0.0;
        for (int i = 0; i < 8; ++i) {
            const double e = MaxError(sfc[static_cast<size_t>(i)], [&](int n, size_t p, size_t ke) {
                return OcnState(t, i, n, p, ke);
            }) / (100.0 * i + 1.0);
            err = e <= err ? err : e;
        }
        return err;
    }
};

constexpr double kTol = 1e-14;

// The rules of the exchange, one after another with the same coupler.
void TestExchange(const ProcContext& proc, bool global)
{
    const std::string mesh = global ? ", global" : ", regional";
    Model m(proc, global);

    // The state after the restart data are read, which the next state replaces.
    m.SetAtm(100.0);
    m.cpl.PutAtm(m.Atm(), false);
    m.SetOcn(100.0);
    m.cpl.PutOcean(m.ocn, false);

    m.SetAtm(0.0);
    const auto s0 = m.AllExpectedAtm();
    m.cpl.PutAtm(m.Atm(), true);
    m.cpl.GetAtm(m.ocn);
    CheckError(m.AtmError({s0}), kTol, "atmosphere -> ocean, one state" + mesh);
    m.SetOcn(0.0);
    m.cpl.PutOcean(m.ocn, true);
    m.cpl.GetSfc(m.Sfc());
    CheckError(m.SfcError(0.0), kTol, "ocean -> atmosphere, one state" + mesh);

    // The means of three states.
    std::vector<std::vector<std::vector<std::vector<double>>>> states;
    for (const double t : {1.0, 2.0, 6.0}) {
        m.SetAtm(t);
        states.push_back(m.AllExpectedAtm());
        m.cpl.PutAtm(m.Atm(), true);
        m.SetOcn(t);
        m.cpl.PutOcean(m.ocn, true);
    }
    m.cpl.GetAtm(m.ocn);
    CheckError(m.AtmError(states), kTol, "atmosphere -> ocean, the mean of three states" + mesh);
    m.cpl.GetSfc(m.Sfc());
    CheckError(m.SfcError(3.0), kTol, "ocean -> atmosphere, the mean of three states" + mesh);

    // The last state again without a new one.
    for (int i = 0; i < V::kAtmNum; ++i) SetField(m.ocn.AtmVars()[i], [](int, size_t, size_t) { return -1.0; });
    for (auto& f : m.sfc) SetField(f, [](int, size_t, size_t) { return -1.0; });
    m.cpl.GetAtm(m.ocn);
    m.cpl.GetSfc(m.Sfc());
    CheckError(std::max(m.AtmError(states), m.SfcError(3.0)), kTol, "no new state" + mesh);
}

// The order of the calls of the model (put by the atmosphere, get and put by the ocean, get by the atmosphere) with the
// time steps dt_a and dt_o of the two components, in units of the main loop.
void TestTimeSteps(const ProcContext& proc, int dt_a, int dt_o)
{
    Model m(proc, false);
    // The states in the present means. The first state put after a get starts a new mean.
    std::vector<std::vector<std::vector<std::vector<double>>>> atm_states;
    std::vector<double> ocn_times;
    bool atm_got = false, ocn_got = false;
    double err_a = 0.0, err_o = 0.0;
    for (int step = 0; step <= 12; ++step) {
        const bool do_a = step % dt_a == 0, do_o = step % dt_o == 0;
        if (do_a) {
            if (atm_got) atm_states.clear();
            atm_got = false;
            m.SetAtm(step);
            atm_states.push_back(m.AllExpectedAtm());
            m.cpl.PutAtm(m.Atm(), true);
        }
        if (do_o) {
            m.cpl.GetAtm(m.ocn);
            atm_got = true;
            err_a = std::max(err_a, m.AtmError(atm_states));
            if (ocn_got) ocn_times.clear();
            ocn_got = false;
            m.SetOcn(step);
            ocn_times.push_back(step);
            m.cpl.PutOcean(m.ocn, true);
        }
        if (do_a) {
            m.cpl.GetSfc(m.Sfc());
            ocn_got = true;
            double sum = 0.0;
            for (const double t : ocn_times) sum += t;
            err_o = std::max(err_o, m.SfcError(sum / static_cast<double>(ocn_times.size())));
        }
    }
    const std::string what = " (time steps " + std::to_string(dt_a) + " and " + std::to_string(dt_o) + ")";
    CheckError(err_a, kTol, "atmosphere -> ocean" + what);
    CheckError(err_o, kTol, "ocean -> atmosphere" + what);
}

void TestMeshCheck(const ProcContext& proc)
{
    const element::HexahedralElement elem(3, 4, false), elem2(2, 4, false);
    const MeshParamsRM p = AtmParamsRM();
    const mesh::MeshCubeDom3D atm(MakeMesh(p, elem, proc));
    const auto check = [&](const std::string& groups, const std::string& type, const std::string& what) {
        const OceanMesh ocn(proc, Conf(groups), type);
        CheckThrows([&] { Coupler c(atm, ocn.Mesh()); }, what);
    };
    check("&PARAM_OCEAN_MESH NeX=2, NeY=2, PolyOrder_h=3 /\n", "REGIONAL", "another number of elements");
    check("&PARAM_OCEAN_MESH NeX=2, NeY=3, PolyOrder_h=2 /\n", "REGIONAL", "another polynomial order");
    check("&PARAM_OCEAN_MESH NeX=2, NeY=3, PolyOrder_h=3, dom_xmax=110D3 /\n", "REGIONAL", "another domain");
    check(kOcnGM, "GLOBAL", "a global ocean with a regional atmosphere");
}

}  // namespace

int main()
{
    std::ofstream("test_coupler.conf") << "\n";
    const ProcContext proc = ScaleSetup("test_coupler_cpp", "test_coupler.conf");
    ConstSyncFromFortran();
    const int ret = RunScaleMain("test_coupler_cpp", [&] {
        return RunTestMain("test_coupler_cpp", [&] {
            TestExchange(proc, false);
            TestExchange(proc, true);
            TestTimeSteps(proc, 1, 1);
            TestTimeSteps(proc, 1, 3);
            TestTimeSteps(proc, 3, 1);
            TestTimeSteps(proc, 2, 3);
            TestMeshCheck(proc);
        });
    });
    ScaleFinalize();
    return ret;
}
