/*
 * @par Description
 * The user part of the test case equatorial_wave_global (mod_user.F90 of
 * model/atm_nonhydro3d/test/case/equatorial_wave_global): the equatorial wave (the response to a
 * heat source at the equator; Test Case 4) of
 * Tomita and Satoh (2004, Fluid Dyn. Res., 34, 357-400).
 *
 * The initial state is an atmosphere at rest with a constant Brunt-Vaisala frequency. With
 * USER_do of PARAM_USER, the time integration has the tendencies by the heat source
 *   CVdry Q0 cos(pi (pi - lon) / (2 DLon))^2 cos(pi lat / (2 DLat))^2 sin(nv pi z / height)
 * (|pi - lon| < DLon, |lat| < DLat; projected on the elements), the Rayleigh damping of the
 * momentum, and the Newtonian cooling (10 days), and the history item Qheat is available.
 *
 * Differences from the Fortran version:
 *  - Fortran sets the initial state again after it reads the restart data, so that a run cannot be
 *    continued from the state at a later time. Here it can.
 *  - Without USER_do, there is no tendency (Fortran: the damping and the cooling remain).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include <cmath>
#include <optional>
#include <vector>

#include "fluid_dyn_solver/scale_atm_dyn_dgm_hydrostatic.hpp"
#include "preprocess/mkinit_util.hpp"
#include "user/user_base.hpp"
#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using data::MeshField3D;
using file::FileHistoryMeshField;
using std::size_t;

namespace {

//! PARAM_EXP of equatorial_wave_global (the defaults are those of Fortran).
struct ExpParams {
    double THETA0 = 300.0;             //!< [K]
    double Q0 = 5.0 / 86400.0;         //!< the maximum heating rate [K/s]
    double DLon = 0.0, DLat = 0.0;     //!< the half widths of the heat source [rad]; 30 and 10 degrees by default
    int nv = 1;                        //!< its vertical mode
    double BruntVaisalaFreq = 1.0e-2;  //!< [s-1]
};

ExpParams ReadExpParams(const std::string& conf)
{
    ExpParams p;
    p.DLon = 30.0 / 180.0 * common::Const().PI;
    p.DLat = 10.0 / 180.0 * common::Const().PI;
#define NML(v) {#v, p.v}
    ReadNamelist(conf, "PARAM_EXP",
                 {NML(THETA0), NML(Q0), NML(DLon), NML(DLat), NML(nv), NML(BruntVaisalaFreq)},
                 "EQUATORIAL_WAVE_setup");
#undef NML
    return p;
}

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)), prm_(ReadExpParams(conf)) {}

    void MkInit(const std::string&, AtmosComponent& atmos) override
    {
        atmos.MeshGM();  // only for the global mesh
        fluid_dyn_solver::hydrostatic::CalcBasicStateConstBVFreq(
            atmos.Vars().AuxVars()[AtmosVars::DENS_hyd], atmos.Vars().AuxVars()[AtmosVars::PRES_hyd],
            prm_.BruntVaisalaFreq, prm_.THETA0, common::Const().PRE00);
    }
    void RegisterOutput(AtmosComponent& atmos) override;
    void CalcTendency(AtmosComponent& atmos) override;

private:
    ExpParams prm_;
    std::optional<MeshField3D> qheat_;  // [J/kg/s]
};

void User::RegisterOutput(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    constexpr int kIntrpPolyOrder = 8;
    const auto& mprm = atmos.MeshGM().Params();
    const auto& mesh = atmos.Mesh().Mesh();
    qheat_.emplace("Qheat", "J/kg.s-1", mesh);
    qheat_->SetHistID(FileHistoryMeshField::Reg("Qheat", "heating source", "J/kg.s-1", "XYZ"));

    const auto& c = common::Const();
    const ExpParams e = prm_;
    const double pi = c.PI, zt = mprm.dom_zmax - mprm.dom_zmin, qmax = (c.CPdry - c.Rdry) * e.Q0;
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const std::vector<double> q = mkinit_util::GalerkinProjectionGlobal(
            atmos.Mesh().Elem(), mesh.LocalMesh(n), kIntrpPolyOrder, kIntrpPolyOrder,
            [=](double lon, double lat, double z) {
                const double dlon = pi - lon;
                const double cx = std::cos(0.5 * pi * dlon / e.DLon), cy = std::cos(0.5 * pi * lat / e.DLat);
                const double v = qmax * (cx * cx) * (cy * cy) * std::sin(e.nv * pi * z / zt);
                return (std::abs(dlon) < e.DLon && std::abs(lat) < e.DLat) ? v : 0.0;
            });
        const auto v = qheat_->Local(n).val();
        for (size_t i = 0; i < q.size(); ++i) v.data()[i] = q[i];  // the interior
    }
    qheat_->UpdateDevice();
}

void User::CalcTendency(AtmosComponent& atmos)
{
    if (!UserDo()) return;
    const int id = qheat_->HistID();
    if (id > 0 && FileHistoryMeshField::Query(id)) atmos.Hist().Put(id, *qheat_);

    const double rtau = 1.0 / (10.0 * 86400.0);  // (10 days)^-1
    const double Rdry = common::Const().Rdry;
    auto& prg = atmos.Vars().PrgVars();
    auto& aux = atmos.Vars().AuxVars();
    auto& tp = atmos.Vars().PhyTends();
    const auto& mesh = atmos.Mesh().Mesh();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        const auto ddens = prg[AtmosVars::DDENS].Local(n).DeviceData().val;
        const auto momx = prg[AtmosVars::MOMX].Local(n).DeviceData().val;
        const auto momy = prg[AtmosVars::MOMY].Local(n).DeviceData().val;
        const auto momz = prg[AtmosVars::MOMZ].Local(n).DeviceData().val;
        const auto densh = aux[AtmosVars::DENS_hyd].Local(n).DeviceData().val;
        const auto presh = aux[AtmosVars::PRES_hyd].Local(n).DeviceData().val;
        const auto pres = aux[AtmosVars::PRES].Local(n).DeviceData().val;
        const auto cptot = aux[AtmosVars::CPtot].Local(n).DeviceData().val;
        const auto q = qheat_->Local(n).DeviceData().val;
        const auto momx_tp = tp[AtmosVars::MOMX_tp].Local(n).DeviceData().val;
        const auto momy_tp = tp[AtmosVars::MOMY_tp].Local(n).DeviceData().val;
        const auto momz_tp = tp[AtmosVars::MOMZ_tp].Local(n).DeviceData().val;
        const auto rhoh_p = tp[AtmosVars::RHOH_p].Local(n).DeviceData().val;
        utility::ParallelFor(q.extent(0), static_cast<size_t>(mesh.LocalMesh(n).Ne()), [=](size_t p, size_t ke) {
            const double dens = densh(p, ke) + ddens(p, ke);
            momx_tp(p, ke) -= rtau * momx(p, ke);
            momy_tp(p, ke) -= rtau * momy(p, ke);
            momz_tp(p, ke) -= rtau * momz(p, ke);
            rhoh_p(p, ke) += dens * (q(p, ke) - rtau * cptot(p, ke) *
                                                    (pres(p, ke) / dens - presh(p, ke) / densh(p, ke)) / Rdry);
        });
    }
    utility::Fence();
}

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
