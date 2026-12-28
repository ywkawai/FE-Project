/*
 * @par Description
 * Unit test of the moist thermodynamics (FElib/src_cpp/atmosphere), without the SCALE library:
 *  - the saturation vapor pressure at TEM00, the Clausius-Clapeyron relation with the latent heat, and the
 *    mixture of liquid and ice;
 *  - the saturation specific humidity evaluated in a kernel on the device;
 *  - the specific heats: exactly those of the dry air with passive tracers, and the values with vapor.
 * The values are compared with the SCALE library in FElib/test_cpp/compare/moist_thermodyn.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

#include "atmosphere/scale_atmos_hydrometeor.hpp"
#include "atmosphere/scale_atmos_saturation.hpp"
#include "atmosphere/scale_atmos_thermodyn.hpp"
#include "common/scale_const.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_hexahedral.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "utility/parallel_for.hpp"

using namespace FElib::test;
namespace at = FElib::atmosphere;
using FElib::common::Const;
using FElib::data::MeshField3D;
using std::size_t;

namespace {

bool Near(double a, double b, double tol) { return std::abs(a - b) <= tol * std::abs(b); }

void TestSaturation()
{
    for (const auto type : {at::ThermodynType::kExact, at::ThermodynType::kSimple}) {
        const std::string name = type == at::ThermodynType::kExact ? "EXACT: " : "SIMPLE: ";
        const at::Saturation sat(type);
        const double t0 = Const().TEM00;
        Check(Near(sat.PsatLiq(t0), Const().PSAT0, 1e-14) && Near(sat.PsatIce(t0), Const().PSAT0, 1e-14),
              name + "psat at TEM00 is PSAT0");
        const double t = 295.0, dt = 1e-3;
        const double dlnp = (std::log(sat.PsatLiq(t + dt)) - std::log(sat.PsatLiq(t - dt))) / (2.0 * dt);
        const double lhv = type == at::ThermodynType::kExact ? at::ExactHydrometeorTable().CalcLHV(t) : Const().LHV0;
        Check(Near(dlnp, lhv / (Const().Rvap * t * t), 1e-7), name + "d ln(psat) / dT = LHV / (Rvap T^2)");
    }
    const at::Saturation sat(at::ThermodynType::kExact);
    Check(sat.PsatAll(290.0) == sat.PsatLiq(290.0) && sat.PsatAll(220.0) == sat.PsatIce(220.0) &&
              Near(sat.PsatAll(253.15), 0.5 * (sat.PsatLiq(253.15) + sat.PsatIce(253.15)), 1e-14),
          "the mixture of liquid and ice");
    const double q = sat.Pres2QsatAll(290.0, 9e4);
    Check(Near(sat.Pres2QsatAll(290.0, 9e4, 1.0 - q), q, 1e-13), "qsat with qdry = 1 - qsat is qsat");
    CheckThrows([] { at::Saturation(at::ThermodynType::kExact, {240.0, 240.0}); }, "ULIMIT_TEMP = LLIMIT_TEMP");
}

void TestFields()
{
    const FElib::element::HexahedralElement elem(2, 3, true);
    const FElib::mesh::MeshCubeDom3D mesh(4, 2, 2, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, true, true, false, elem, 2, 2, 1, 1,
                                          0);
    MeshField3D q("QV", "kg/kg", mesh), p("PTracer", "1", mesh);
    MeshField3D qd("Qdry", "1", mesh), r("Rtot", "1", mesh), cv("CVtot", "1", mesh), cp("CPtot", "1", mesh);
    const at::Saturation sat(at::ThermodynType::kExact);
    for (int n = 0; n < q.LocalMeshNum(); ++n) {
        const auto qv = q.Local(n).DeviceData().val;
        const auto pv = p.Local(n).DeviceData().val;
        const size_t ne = static_cast<size_t>(mesh.LocalMesh(n).Ne());
        FElib::utility::ParallelFor(qv.extent(0), ne, [=](size_t i, size_t ke) {
            qv(i, ke) = sat.Pres2QsatAll(230.0 + static_cast<double>(i + ke), 1e5);
            pv(i, ke) = 5.0;
        });
    }
    FElib::utility::Fence();
    q.UpdateHost();

    const auto c = Const();
    //! max of the relative errors of the four outputs for the mass ratio of the vapor (0 if not moist)
    const auto error = [&](bool moist) {
        double e = 0.0;
        for (MeshField3D* f : {&qd, &r, &cv, &cp}) f->UpdateHost();
        for (int n = 0; n < q.LocalMeshNum(); ++n) {
            const auto qv = q.Local(n).val();
            for (size_t ke = 0; ke < static_cast<size_t>(mesh.LocalMesh(n).Ne()); ++ke) {
                for (size_t i = 0; i < qv.extent(0); ++i) {
                    const double a = moist ? sat.Pres2QsatAll(230.0 + static_cast<double>(i + ke), 1e5) : 0.0;
                    const double ref[4] = {1.0 - a, c.Rdry + a * (c.Rvap - c.Rdry), c.CVdry + a * (c.CVvap - c.CVdry),
                                           c.CPdry + a * (c.CPvap - c.CPdry)};
                    const double v[4] = {qd.Local(n).val()(i, ke), r.Local(n).val()(i, ke), cv.Local(n).val()(i, ke),
                                         cp.Local(n).val()(i, ke)};
                    for (int k = 0; k < 4; ++k) {
                        const double d = std::abs(v[k] - ref[k]) / ref[k];
                        if (!(d <= e)) e = d;
                    }
                }
            }
        }
        return e;
    };
    const at::TracerThermo vapor{true, c.Rvap, c.CVvap, c.CPvap};
    at::CalcSpecificHeat(qd, r, cv, cp, {&p, &q}, {{}, vapor});
    Check(error(true) <= 1e-14, "CalcSpecificHeat with vapor");
    at::CalcSpecificHeat(qd, r, cv, cp, {&p}, {{}});
    Check(error(false) == 0.0, "CalcSpecificHeat with a passive tracer: exactly the dry air");
    CheckThrows([&] { at::CalcSpecificHeat(qd, r, cv, cp, {&p, &q}, {vapor}); }, "different numbers of q and thermo");
}

}  // namespace

int main()
{
    return RunTestMain("test_moist_thermodyn_cpp", [] {
        TestSaturation();
        TestFields();
    });
}
