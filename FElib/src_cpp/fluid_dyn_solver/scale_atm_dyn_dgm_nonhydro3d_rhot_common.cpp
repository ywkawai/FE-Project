#include "scale_atm_dyn_dgm_nonhydro3d_rhot_common.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "mesh/scale_localmesh_2d.hpp"

namespace FElib {
namespace fluid_dyn_solver {
namespace nonhydro3d {

using data::LocalMeshFieldType;

TendInputViews GetTendInputViews(const TendInput& input)
{
    const auto lmesh = input.prg.DDENS.Mesh().DeviceData();
    const std::size_t Np = lmesh.Gsqrt.extent(0);
    TendInputViews v;
    v.DDENS = input.prg.DDENS.DeviceVal();
    v.MOMX = input.prg.MOMX.DeviceVal();
    v.MOMY = input.prg.MOMY.DeviceVal();
    v.MOMZ = input.prg.MOMZ.DeviceVal();
    v.DRHOT = input.prg.DRHOT.DeviceVal();
    v.DENS_hyd = input.hyd.DENS_hyd.DeviceVal();
    v.PRES_hyd = input.hyd.PRES_hyd.DeviceVal();
    v.THERM_hyd = input.hyd.THERM_hyd.DeviceVal();
    v.DPRES = input.DPRES.DeviceVal();
    v.DPhydDx = input.DPhydDx.DeviceVal();
    v.DPhydDy = input.DPhydDy.DeviceVal();
    v.Rtot = input.Rtot.DeviceVal();
    v.CPtot = input.CPtot.DeviceVal();
    v.DENS_tp = input.phytend.DENS_tp.DeviceVal();
    v.MOMX_tp = input.phytend.MOMX_tp.DeviceVal();
    v.MOMY_tp = input.phytend.MOMY_tp.DeviceVal();
    v.MOMZ_tp = input.phytend.MOMZ_tp.DeviceVal();
    v.RHOT_tp = input.phytend.RHOT_tp.DeviceVal();
    v.RHOH_p = input.phytend.RHOH_p.DeviceVal();
    v.Gsqrt = lmesh.Gsqrt;
    v.G13 = ConstView2D(&lmesh.GI3(0, 0, 0), Np, lmesh.NeA);
    v.G23 = ConstView2D(&lmesh.GI3(0, 0, 1), Np, lmesh.NeA);
    v.GsqrtH = lmesh.GsqrtH;
    v.CORIOLIS = input.CORIOLIS.DeviceVal();
    v.EMap3Dto2D = lmesh.EMap3Dto2D;
    return v;
}

NumFluxInput GetNumFluxInput(const PrgFields& prg, const HydroFields& hyd, const LocalMeshField3D& DPRES)
{
    const auto lmesh = prg.DDENS.Mesh().DeviceData();
    NumFluxInput a;
    a.DDENS = prg.DDENS.DeviceVal().data();
    a.MOMX = prg.MOMX.DeviceVal().data();
    a.MOMY = prg.MOMY.DeviceVal().data();
    a.MOMZ = prg.MOMZ.DeviceVal().data();
    a.DRHOT = prg.DRHOT.DeviceVal().data();
    a.DPRES = DPRES.DeviceVal().data();
    a.DENS_hyd = hyd.DENS_hyd.DeviceVal().data();
    a.PRES_hyd = hyd.PRES_hyd.DeviceVal().data();
    a.THERM_hyd = hyd.THERM_hyd.DeviceVal().data();
    a.Gsqrt = lmesh.Gsqrt.data();
    a.G13 = &lmesh.GI3(0, 0, 0);
    a.G23 = &lmesh.GI3(0, 0, 1);
    return a;
}

element::DivMetric GetDivMetric(const mesh::LocalMesh3DData<utility::DeviceSpace>& lmesh)
{
    const std::size_t Np = lmesh.Gsqrt.extent(0), Ne = lmesh.Ne;
    return {ConstView2D(&lmesh.Escale(0, 0, 0, 0), Np, Ne), ConstView2D(&lmesh.Escale(0, 0, 1, 1), Np, Ne),
            ConstView2D(&lmesh.Escale(0, 0, 2, 2), Np, Ne), ConstView2D(lmesh.Gsqrt.data(), Np, Ne)};
}

// ---------------------------------------------------------------------------

void CheckFaceNormal(const mesh::LocalMesh3D& lmesh)
{
    constexpr Real kRelTol = 1.0e-10;
    const auto& elem = lmesh.RefElem3D();
    const int NfpTot = elem.NfpTot();
    const int Nfp_hface = elem.Nfp_h() * elem.Nfaces_h();
    const auto n = lmesh.normal_fn();  // (NfpTot, Ne, 3)
    Real err = 0.0, nmax = 0.0;
    for (int ke = 0; ke < lmesh.Ne(); ++ke) {
        for (int fp = 0; fp < NfpTot; ++fp) {
            for (int d = 0; d < 3; ++d) {
                const Real a = std::abs(n(fp, ke, d));
                nmax = std::max(nmax, a);
                const bool zero = (fp < Nfp_hface) ? (d == 2) : (d < 2);
                if (zero) err = std::max(err, a);
            }
        }
    }
    if (err > kRelTol * nmax) {
        std::ostringstream s;
        s << "nonhydro3d::CheckFaceNormal: the normal vector at face nodes has a component that should be zero"
          << " (err=" << err << ", lcdomID=" << lmesh.LcdomID() << ")";
        throw std::runtime_error(s.str());
    }
}

void CheckFaceNormal(const mesh::MeshBase3D& mesh)
{
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) CheckFaceNormal(mesh.LocalMesh(n));
}

// ---------------------------------------------------------------------------

void CheckFields(const std::string& caller, std::initializer_list<const LocalMeshField3D*> fields)
{
    const mesh::LocalMesh3D* lmesh = &(*fields.begin())->Mesh();
    for (const LocalMeshField3D* f : fields) {
        if (&f->Mesh() != lmesh) throw std::invalid_argument(caller + ": the fields are on different local meshes");
        if (f->DataType() != LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument(caller + ": the fields must be of type kNodesVal");
        }
    }
}

void CheckTendViews(const std::string& caller, const TendViews& dt, std::size_t Np, std::size_t Ne)
{
    for (const auto* v : {&dt.DENS_dt, &dt.MOMX_dt, &dt.MOMY_dt, &dt.MOMZ_dt, &dt.RHOT_dt}) {
        if (v->extent(0) != Np || v->extent(1) < Ne || v->data() == nullptr) {
            throw std::invalid_argument(caller + ": a tendency array is not (Np, n >= Ne)");
        }
    }
}

void CheckTendArgs(const std::string& caller, const TendViews& dt, const TendInput& input, std::size_t Np,
                   std::size_t NfpTot)
{
    const auto& [DDENS, MOMX, MOMY, MOMZ, DRHOT] = input.prg;
    const auto& [DENS_hyd, PRES_hyd, THERM_hyd] = input.hyd;
    const auto& [DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p] = input.phytend;
    CheckFields(caller, {&DDENS, &MOMX, &MOMY, &MOMZ, &DRHOT, &DENS_hyd, &PRES_hyd, &THERM_hyd, &input.DPRES,
                         &input.DPhydDx, &input.DPhydDy, &input.Rtot, &input.CPtot, &DENS_tp, &MOMX_tp, &MOMY_tp,
                         &MOMZ_tp, &RHOT_tp, &RHOH_p});

    const auto lmesh = DDENS.Mesh().DeviceData();
    const std::size_t Np_mesh = DDENS.Mesh().RefElem3D().Np();
    const std::size_t NfpTot_mesh = DDENS.Mesh().RefElem3D().NfpTot();
    if (Np != Np_mesh || NfpTot != NfpTot_mesh) {
        throw std::invalid_argument(caller + ": the element operator does not match the element");
    }
    CheckTendViews(caller, dt, Np, lmesh.Ne);

    const mesh::LocalMesh2D* lmesh2D = DDENS.Mesh().LcMesh2D();
    if (lmesh2D == nullptr || &input.CORIOLIS.Mesh() != lmesh2D ||
        input.CORIOLIS.DataType() != LocalMeshFieldType::kNodesVal) {
        throw std::invalid_argument(caller + ": CORIOLIS must be a kNodesVal field on LcMesh2D()");
    }
}

}  // namespace nonhydro3d
}  // namespace fluid_dyn_solver
}  // namespace FElib
