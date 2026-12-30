// Test of the ocean component of the C++ version of the model (src/ocean): the slab ocean heated by a given heating
// (with several time steps of the process), its temperature in the radiative equilibrium, the heat flux at the surface,
// the restart data and the errors for the unsupported settings. One MPI process.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>

#include "cpp_test_harness.hpp"
#include "ocean/ocean_component.hpp"

using namespace FElib;
using namespace FElib::common;
using namespace FElib::test;
using namespace ScaleDG;
using V = OceanVars;
using std::size_t;

namespace {

constexpr double kDt = 120.0;  // the time step of the main loop [s]

const std::string kMeshRM = "&PARAM_OCEAN_MESH dom_zmin=-30D0, dom_zmax=0D0, NeX=2, NeY=3, NeZ=2, PolyOrder_h=3, "
                            "PolyOrder_v=2, FZ=-30D0,-10D0,0D0 /\n";
const std::string kMeshGM = "&PARAM_OCEAN_MESH dom_zmin=-30D0, dom_zmax=0D0, NeGX=2, NeGY=2, NeZ=2, Nprc=1, "
                            "NLocalMeshPerPrc=6, PolyOrder_h=3, PolyOrder_v=2 /\n";

//! Writes a configuration file and returns its name.
std::string Conf(const std::string& groups)
{
    static int num = 0;
    const std::string name = "ocean_" + std::to_string(num++) + ".conf";
    std::ofstream(name) << groups;
    return name;
}

struct Fixture {
    ProcContext proc;
    atmosphere::HydrometeorTable hydro;
};

//! An ocean with the main restart file that it needs.
struct Ocean {
    file::FileRestartMeshField restart;
    OceanComponent ocn;
    Ocean(const Fixture& fx, const std::string& conf, const file::RestartFileInfo& info = {})
        : restart(info, fx.proc.myrank),
          ocn(fx.proc, conf, ReadOceanParams(conf), fx.hydro, restart, OceanComponent::Mode::Integration)
    {
    }
    ~Ocean() { file::FileHistoryMeshField::Finalize(); }  // the SCALE library has a maximum number of dimensions
};

//! f(n, p, ke) at the nodes of the interior elements.
template <typename FieldT, typename F>
void SetField(FieldT& field, F&& f)
{
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto v = field.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(field.Local(n).Mesh().Ne()); ++ke) {
            for (size_t p = 0; p < v.extent(0); ++p) v(p, ke) = f(n, p, ke);
        }
    }
    field.UpdateDevice();
}

//! The maximum of |field - f(n, p, ke)|.
template <typename FieldT, typename F>
double MaxError(FieldT& field, F&& f)
{
    field.UpdateHost();
    double m = 0.0;
    for (int n = 0; n < field.LocalMeshNum(); ++n) {
        const auto v = field.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(field.Local(n).Mesh().Ne()); ++ke) {
            for (size_t p = 0; p < v.extent(0); ++p) {
                const double e = std::abs(v(p, ke) - f(n, p, ke));
                m = e <= m ? m : e;  // NaN is an error
            }
        }
    }
    return m;
}

//! Checks err < tol, and writes err if it is not.
void CheckError(double err, double tol, const std::string& what)
{
    std::ostringstream os;
    if (!(err < tol)) os << " (error " << err << ", tolerance " << tol << ")";
    Check(err < tol, what + os.str());
}

double Noise(int n, size_t p, size_t ke)
{
    return std::sin(1.3 * n + 0.7 * static_cast<double>(p) + 2.9 * static_cast<double>(ke));
}

// THERM = THERM(0) + RHOH t / (CV_WATER DWATR), for the steps of the process longer and shorter than the main loop.
void TestConstantHeating(const Fixture& fx, const std::string& mesh, const std::string& mesh_type)
{
    const auto t0 = [](int n, size_t p, size_t ke) { return 300.0 + Noise(n, p, ke); };
    const auto heat = [](int n, size_t p, size_t ke) { return 50.0 * Noise(n + 1, p + 2, ke); };
    for (const double dt : {240.0, 120.0, 40.0}) {
        for (const bool slab : {true, false}) {
            const std::string eqs = slab ? "SLAB" : "FIXED_INIT_TEMP";
            Ocean o(fx, Conf("&PARAM_OCEAN ACTIVATE_FLAG=.true., OCEAN_MESH_TYPE='" + mesh_type + "' /\n" + mesh +
                             "&PARAM_OCEAN_DYN EQS_TYPE='" + eqs + "', TIME_DT=" + std::to_string(dt) + " /\n"));
            auto& vars = o.ocn.Vars();
            auto& therm = vars.PrgVars()[V::THERM];
            SetField(therm, t0);
            SetField(vars.RHOH(), heat);
            constexpr int kSteps = 10;
            for (int i = 0; i < kSteps; ++i) {
                o.ocn.TimeManager().CheckState();
                if (o.ocn.TimeManager().DoStep()) o.ocn.Update();
            }
            const double c = slab ? kSteps * kDt / (fx.hydro.CV_WATER * Const().DWATR) : 0.0;
            const auto exact = [&](int n, size_t p, size_t ke) { return t0(n, p, ke) + c * heat(n, p, ke); };
            const std::string what = mesh_type + ", " + eqs + ", dt = " + std::to_string(static_cast<int>(dt)) + " s";
            CheckError(MaxError(therm, exact), 1e-11, "constant heating: " + what);

            const auto& lc = o.ocn.Mesh().Mesh().LocalMesh(0);
            const size_t ke_top = static_cast<size_t>(lc.Ne() - lc.Ne2D());
            const size_t p_top = static_cast<size_t>(o.ocn.Mesh().Elem().Np() - o.ocn.Mesh().Elem().Nfp_v());
            const auto exact_top = [&](int n, size_t p, size_t ke) { return exact(n, p_top + p, ke_top + ke); };
            CheckError(MaxError(vars.Aux2DVars()[V::SFC_TEMP], exact_top), 1e-11, "surface temperature: " + what);
        }
    }
}

// The surface fluxes and the heating calculated from the state of the air.
void TestSurfaceHeatFlux(const Fixture& fx)
{
    surface::SfSimpleParams bulk;
    bulk.Ch = 3.0e-3;
    bulk.Ce = 2.0e-3;
    for (const bool simple : {true, false}) {
        Ocean o(fx, Conf("&PARAM_OCEAN ACTIVATE_FLAG=.true. /\n" + kMeshRM +
                         "&PARAM_ATMOS_PHY_SFC SFCFLX_TYPE='" + (simple ? "SIMPLE" : "CONST") +
                         "' /\n&PARAM_ATMOS_PHY_SF_SIMPLE ATMOS_PHY_SF_Const_Ch=3D-3, ATMOS_PHY_SF_Const_Ce=2D-3 /\n"));
        const surface::SfSimpleFlux scheme(simple ? bulk : surface::SfSimpleParams{}, fx.hydro,
                                           atmosphere::Saturation(fx.hydro.Type(), {}));
        auto& vars = o.ocn.Vars();
        auto& atm = vars.AtmVars();
        const auto state = [](int n, size_t p, size_t ke) {
            const double r = Noise(n, p, ke);
            return surface::SfNodeState{8.0 + r, -5.0 * r, 295.0 + 3.0 * r, 1.15 + 0.01 * r, 300.0 - 2.0 * r,
                                        0.01 + 0.002 * r, 1.0e5 + 100.0 * r, 0.3 * r};
        };
        using S = surface::SfNodeState;
        const auto set = [&](int i, Real S::*m) {
            SetField(atm[i], [&](int n, size_t p, size_t ke) { return state(n, p, ke).*m; });
        };
        set(V::ATM_U, &S::U);
        set(V::ATM_V, &S::V);
        set(V::ATM_W, &S::W);
        set(V::ATM_TEMP, &S::TEMP);
        set(V::ATM_QV, &S::QV);
        set(V::ATM_SFC_DENS, &S::DENS);
        set(V::ATM_SFC_PRES, &S::SFC_PRES);
        SetField(vars.Aux2DVars()[V::SFC_TEMP],
                 [&](int n, size_t p, size_t ke) { return state(n, p, ke).SFC_TEMP; });
        const auto sw = [](int n, size_t p, size_t ke) { return 340.0 + 20.0 * Noise(n, p + 1, ke); };
        const auto lw = [](int n, size_t p, size_t ke) { return 390.0 + 10.0 * Noise(n, p + 3, ke); };
        const auto alb = [](int n, size_t p, size_t ke) { return 0.2 + 0.1 * Noise(n, p + 5, ke); };
        SetField(atm[V::ATM_SW_dn], sw);
        SetField(atm[V::ATM_LW_dn], lw);
        SetField(vars.Aux2DVars()[V::SFC_ALB_VIS_dir], alb);
        o.ocn.CalcTendency();

        const std::string what = simple ? "PARAM_ATMOS_PHY_SF_SIMPLE" : "default coefficients";
        const auto mw = [&](int n, size_t p, size_t ke) { return scheme(state(n, p, ke)).MW; };
        CheckError(MaxError(vars.SfcFluxes()[V::SFLX_MW], mw), 1e-15, "flux of the vertical momentum: " + what);
        const auto& elem = o.ocn.Mesh().Elem();
        const size_t nh = static_cast<size_t>(elem.Nfp_v());
        const size_t ne2d = static_cast<size_t>(o.ocn.Mesh().Mesh().LocalMesh(0).Ne2D());
        double scale = 0.0;  // the sum of the magnitudes of the heat fluxes
        const double err = MaxError(vars.RHOH(), [&](int n, size_t p, size_t ke) {
            const size_t h = p % nh, k2 = ke % ne2d;
            const auto s = state(n, h, k2);
            const auto f = scheme(s);
            const double down = sw(n, h, k2) * (1.0 - alb(n, h, k2)) + lw(n, h, k2);
            const double lw_up = Const().STB * std::pow(s.SFC_TEMP, 4), net = down - lw_up - f.SH - f.LH;
            scale = std::max(scale, down + lw_up + std::abs(f.SH) + std::abs(f.LH));
            return net / 30.0;  // the depth
        });
        CheckError(err, 1e-13 * scale / 30.0, "heating by the surface heat flux: " + what);
    }
}

// With the radiation only, the temperature approaches STB T^4 = (1 - albedo) SW + LW.
void TestEquilibrium(const Fixture& fx)
{
    Ocean o(fx, Conf("&PARAM_OCEAN ACTIVATE_FLAG=.true. /\n"
                     "&PARAM_OCEAN_MESH dom_zmin=-0.05D0, dom_zmax=0D0, NeX=1, NeY=1, NeZ=1, PolyOrder_h=1, "
                     "PolyOrder_v=1 /\n&PARAM_OCEAN_DYN TIME_DT=1200D0 /\n"));
    auto& vars = o.ocn.Vars();
    const auto constant = [](double c) { return [c](int, size_t, size_t) { return c; }; };
    SetField(vars.PrgVars()[V::THERM], constant(270.0));
    SetField(vars.Aux2DVars()[V::SFC_TEMP], constant(270.0));
    SetField(vars.Aux2DVars()[V::SFC_ALB_VIS_dir], constant(0.3));
    SetField(vars.AtmVars()[V::ATM_SFC_PRES], constant(1.0e5));  // the density is 0: no turbulent fluxes
    SetField(vars.AtmVars()[V::ATM_SW_dn], constant(340.0));
    SetField(vars.AtmVars()[V::ATM_LW_dn], constant(200.0));
    double t = 270.0;  // the Euler scheme
    double err = 0.0;
    const double c = 1200.0 / (fx.hydro.CV_WATER * Const().DWATR * 0.05);
    for (int i = 0; i < 2000; ++i) {
        o.ocn.CalcTendency();
        for (int j = 0; j < 10; ++j) {
            o.ocn.TimeManager().CheckState();
            if (o.ocn.TimeManager().DoStep()) o.ocn.Update();
        }
        t += c * (340.0 * 0.7 + 200.0 - Const().STB * t * t * t * t);
        if (i == 20) err = MaxError(vars.PrgVars()[V::THERM], constant(t));
    }
    CheckError(err, 1e-11, "cooling by the radiation: the Euler scheme");
    const double t_eq = std::pow((340.0 * 0.7 + 200.0) / Const().STB, 0.25);
    CheckError(MaxError(vars.PrgVars()[V::THERM], constant(t_eq)), 1e-10, "temperature in the radiative equilibrium");
}

void TestRestart(const Fixture& fx, const std::string& mesh, const std::string& mesh_type)
{
    const std::string conf = Conf("&PARAM_OCEAN ACTIVATE_FLAG=.true., OCEAN_MESH_TYPE='" + mesh_type + "' /\n" + mesh);
    file::RestartFileInfo info;
    info.in_basename = info.out_basename = "ocean_restart_" + mesh_type;
    info.out_postfix_timelabel = false;
    info.out_dtype = "REAL8";
    const auto fill = [](auto& set, int offset) {
        for (int i = 0; i < set.Num(); ++i) {
            SetField(set[i], [&](int n, size_t p, size_t ke) { return 10.0 * (i + offset) + Noise(n + i, p, ke); });
        }
    };
    Ocean out(fx, conf, info), in(fx, conf, info);
    fill(out.ocn.Vars().PrgVars(), 1);
    fill(out.ocn.Vars().Aux2DVars(), 1 + V::kPrgNum);
    out.ocn.WriteRestartPrep();
    out.ocn.WriteRestart();
    out.ocn.WriteRestartPost();
    in.ocn.ReadRestart();
    const auto max_diff = [](auto& a, auto& b) {
        double err = 0.0;
        for (int i = 0; i < a.Num(); ++i) {
            err = std::max(err, MaxError(a[i], [&](int n, size_t p, size_t ke) { return b[i].Local(n).val()(p, ke); }));
        }
        return err;
    };
    const double err = std::max(max_diff(in.ocn.Vars().PrgVars(), out.ocn.Vars().PrgVars()),
                                max_diff(in.ocn.Vars().Aux2DVars(), out.ocn.Vars().Aux2DVars()));
    CheckError(err, 1e-300, "restart data: " + mesh_type);  // exactly the same
}

void TestErrors(const Fixture& fx)
{
    const std::string active = "&PARAM_OCEAN ACTIVATE_FLAG=.true. /\n";
    const auto make = [&](const std::string& groups) {
        const std::string conf = Conf(groups);
        return [&fx, conf] { Ocean o(fx, conf); };
    };
    CheckThrows(make("&PARAM_OCEAN ACTIVATE_FLAG=.true., OCEAN_MESH_TYPE='AAA' /\n" + kMeshRM), "OCEAN_MESH_TYPE");
    CheckThrows(make(active + kMeshRM + "&PARAM_OCEAN_DYN EQS_TYPE='AAA' /\n"), "EQS_TYPE");
    CheckThrows(make(active + "&PARAM_OCEAN_MESH TOPO_IN_BASENAME='topo' /\n"), "topography");
    CheckThrows(make(active + "&PARAM_OCEAN_MESH NprcX=2 /\n"), "number of processes");
    CheckThrows(make(active + kMeshRM + "&PARAM_OCEAN_VARS_RESTART IN_BASENAME='a' /\n"), "PARAM_OCEAN_VARS_RESTART");
    Check(!ReadOceanParams(Conf("&PARAM_OCEAN_MESH /\n")).ACTIVATE_FLAG, "no ocean by default");
}

}  // namespace

int main()
{
    std::ofstream("test_ocean.conf") << "&PARAM_TIME TIME_STARTDATE=1,1,1,0,0,0, TIME_DURATION=12000D0, "
                                        "TIME_DT=120D0 /\n";
    Fixture fx{};
    fx.proc = ScaleSetup("test_ocean_cpp", "test_ocean.conf");
    ConstSyncFromFortran();
    const int ret = RunScaleMain("test_ocean_cpp", [&] {
        CalendarSetup();
        TimeManagerInit(true);
        file::FileMonitorMeshField::Setup(kDt);
        fx.hydro = AtmosMoistSetup();
        return RunTestMain("test_ocean_cpp", [&] {
            TestConstantHeating(fx, kMeshRM, "REGIONAL");
            TestConstantHeating(fx, kMeshGM, "GLOBAL");
            TestSurfaceHeatFlux(fx);
            TestEquilibrium(fx);
            TestRestart(fx, kMeshRM, "REGIONAL");
            TestRestart(fx, kMeshGM, "GLOBAL");
            TestErrors(fx);
        });
    });
    ScaleFinalize();
    return ret;
}
