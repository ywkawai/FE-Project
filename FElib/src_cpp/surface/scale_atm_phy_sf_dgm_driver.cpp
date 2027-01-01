#include "scale_atm_phy_sf_dgm_driver.hpp"

#include <cmath>
#include <stdexcept>

#include "mesh/scale_localmesh_3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "surface/scale_atm_phy_sf_kernel.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace surface {

using kernel::FieldView;
using std::size_t;

namespace {

void Invalid(const std::string& msg) { throw std::invalid_argument("AtmPhySfDGMDriver: " + msg); }

//! The number of the face nodes before those of the bottom face in an element.
size_t BottomFaceOffset(const element::ElementBase3D& elem) { return size_t(elem.Nfp_h()) * elem.Nfaces_h(); }

//! The state of the atmosphere and the surface in a local mesh, used in the kernels.
struct InputViews {
    FieldView DDENS, MOMX, MOMY, DENS_hyd, PRES, Rtot, CVtot, CPtot, QV, SFC_TEMP;
    bool is_dry;  // QV is not used

    InputViews(const SfInput& in, const MeshField2D& SFC_TEMP_, int n)
        : DDENS(in.DDENS.Local(n).DeviceVal()),
          MOMX(in.MOMX.Local(n).DeviceVal()),
          MOMY(in.MOMY.Local(n).DeviceVal()),
          DENS_hyd(in.DENS_hyd.Local(n).DeviceVal()),
          PRES(in.PRES.Local(n).DeviceVal()),
          Rtot(in.Rtot.Local(n).DeviceVal()),
          CVtot(in.CVtot.Local(n).DeviceVal()),
          CPtot(in.CPtot.Local(n).DeviceVal()),
          SFC_TEMP(SFC_TEMP_.Local(n).DeviceVal()),
          is_dry(in.QV == nullptr)
    {
        if (!is_dry) QV = in.QV->Local(n).DeviceVal();
    }

    inline Real DENS(size_t p, size_t ke) const { return DENS_hyd(p, ke) + DDENS(p, ke); }
    inline Real TEMP(size_t p, size_t ke) const { return PRES(p, ke) / (Rtot(p, ke) * DENS(p, ke)); }

    //! hsliceZ0, hsliceZ1: the lowest and the second nodes above the horizontal node p2D.
    inline SfNodeState NodeState(size_t p2D, size_t hsliceZ0, size_t hsliceZ1, size_t ke) const
    {
        const Real DENS1 = DENS(hsliceZ1, ke);
        SfNodeState s;
        s.ATM_U = MOMX(hsliceZ1, ke) / DENS1;
        s.ATM_V = MOMY(hsliceZ1, ke) / DENS1;
        s.ATM_TEMP = TEMP(hsliceZ0, ke);
        s.ATM_QV = is_dry ? 0.0 : QV(hsliceZ0, ke);
        s.SFC_DENS = DENS(hsliceZ0, ke);
        s.SFC_PRES = PRES(hsliceZ0, ke);
        s.SFC_TEMP = SFC_TEMP(p2D, ke);
        return s;
    }
};

//! The tendency due to a flux through the bottom face of the elements at the surface, used in the kernels.
struct BottomFaceLift {
    utility::View<const int, 1, utility::DeviceSpace> IndexH2Dto3D;
    utility::View<const Real, 2, utility::DeviceSpace> Fscale, Gsqrt, GsqrtH, gam;
    utility::View<const Real, 3, utility::DeviceSpace> normal_fn;
    const Real* Lift;
    size_t fp_btm;

    BottomFaceLift(const element::ElementBase3D& elem, const mesh::LocalMesh3D& lmesh, const Real* Lift_)
        : IndexH2Dto3D(elem.DeviceData().IndexH2Dto3D), Lift(Lift_), fp_btm(BottomFaceOffset(elem))
    {
        const auto m = lmesh.DeviceData();
        Fscale = m.Fscale;
        Gsqrt = m.Gsqrt;
        GsqrtH = m.GsqrtH;
        gam = m.gam;
        normal_fn = m.normal_fn;
    }

    //! Lift(Fscale nz) / GsqrtV at the node p: the tendency is - this times the flux at the node p2D below it.
    inline Real Coef(size_t p, size_t p2D, size_t ke) const
    {
        const size_t fp = fp_btm + p2D;
        const Real RGsqrtV = 1.0 / (Gsqrt(p, ke) / (GsqrtH(p2D, ke) * (gam(p, ke) * gam(p, ke))));
        return Lift[p] * Fscale(fp, ke) * normal_fn(fp, ke, 2) * RGsqrtV;
    }
};

}  // namespace

AtmPhySfDGMDriver::AtmPhySfDGMDriver(const mesh::MeshBase3D& mesh, const DriverSfParams& params)
    : mesh_(&mesh),
      is_cubed_sphere_(false),
      RPlanet_(0.0),
      params_(params),
      saturation_(params.hydro.Type(), params.saturation),
      Lift_(mesh.RefElem3D().Np())
{
    if (const auto* gm = dynamic_cast<const mesh::MeshCubedSphereDom3D*>(&mesh)) {
        is_cubed_sphere_ = true;
        RPlanet_ = gm->RPlanet();
    }
    if (params.sfcflx_type == "CONST") {
        SfConstFlux(params.constant, params.hydro, 0.0);  // checks the parameters
    } else if (params.sfcflx_type != "SIMPLE") {
        Invalid("SFCFLX_TYPE is not supported: " + params.sfcflx_type);
    }

    const auto& elem = mesh.RefElem3D();
    for (int p = 0; p < elem.Np(); ++p) {
        Lift_.HostData()[p] = elem.Lift()(p, BottomFaceOffset(elem) + elem.IndexH2Dto3D()(p));
    }
    Lift_.UpdateDevice();
}

void AtmPhySfDGMDriver::CheckFields(const std::vector<const MeshField3D*>& fields) const
{
    for (const auto* f : fields) {
        if (&f->Mesh() != mesh_) Invalid("a field is not on the mesh");
    }
}

void AtmPhySfDGMDriver::CheckFields2D(const std::vector<const MeshField2D*>& fields) const
{
    for (const auto* f : fields) {
        if (&f->Mesh() != &mesh_->Mesh2D()) Invalid("a 2D field is not on the mesh");
    }
}

void AtmPhySfDGMDriver::CheckFluxes(const SfFluxes& flux) const
{
    CheckFields2D({&flux.MU, &flux.MV, &flux.SH, &flux.LH, &flux.QV});
}

void AtmPhySfDGMDriver::CheckInput(const SfInput& in, const MeshField2D& SFC_TEMP) const
{
    CheckFields({&in.DDENS, &in.MOMX, &in.MOMY, &in.DENS_hyd, &in.PRES, &in.Rtot, &in.CVtot, &in.CPtot});
    if (in.QV != nullptr) CheckFields({in.QV});
    CheckFields2D({&SFC_TEMP});
}

void AtmPhySfDGMDriver::CalcFlux(const SfFluxes& flux, const MeshField2D& SFC_TEMP, const SfInput& in,
                                 Real nowsec) const
{
    CheckFluxes(flux);
    CheckInput(in, SFC_TEMP);
    if (params_.sfcflx_type == "CONST") {
        CalcFluxWithScheme(SfConstFlux(params_.constant, params_.hydro, nowsec), flux, SFC_TEMP, in);
    } else {
        CalcFluxWithScheme(SfSimpleFlux(params_.simple, params_.hydro, saturation_), flux, SFC_TEMP, in);
    }
}

template <typename Scheme>
void AtmPhySfDGMDriver::CalcFluxWithScheme(const Scheme& scheme, const SfFluxes& flux, const MeshField2D& SFC_TEMP,
                                           const SfInput& in) const
{
    const auto& elem = mesh_->RefElem3D();
    const auto Hslice = elem.DeviceData().Hslice;
    const bool is_cubed_sphere = is_cubed_sphere_;
    const Real RPlanet = RPlanet_;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const InputViews atm(in, SFC_TEMP, n);
        const kernel::FluxViews SFLX(flux, n);
        const auto pos_en = lmesh.DeviceData().pos_en;
        const auto zlev = lmesh.DeviceData().zlev;
        // ke: the elements at the surface are the first Ne2D ones
        utility::ParallelFor(elem.Nfp_v(), lmesh.Ne2D(), [=](size_t p2D, size_t ke) {
            const size_t hsliceZ0 = Hslice(p2D, 0), hsliceZ1 = Hslice(p2D, 1);
            const SfNodeState s = atm.NodeState(p2D, hsliceZ0, hsliceZ1, ke);
            const SfNodeFlux f = is_cubed_sphere
                                     ? CalcSfFluxCubedSphere(scheme, s, pos_en(hsliceZ1, ke, 0),
                                                             pos_en(hsliceZ1, ke, 1), RPlanet + zlev(hsliceZ1, ke))
                                     : scheme(s);
            SFLX.Set(p2D, ke, f);
        });
    }
    utility::Fence();
}

void AtmPhySfDGMDriver::AddTendency(MeshField3D& MOMX_tp, MeshField3D& MOMY_tp, MeshField3D& RHOH_p,
                                    const SfFluxes& flux) const
{
    CheckFields({&MOMX_tp, &MOMY_tp, &RHOH_p});
    CheckFluxes(flux);
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const BottomFaceLift lift(mesh_->RefElem3D(), lmesh, Lift_.DeviceData());
        const kernel::FluxViews SFLX(flux, n);
        const FieldView MOMX_t = MOMX_tp.Local(n).DeviceVal(), MOMY_t = MOMY_tp.Local(n).DeviceVal(),
                        RHOH = RHOH_p.Local(n).DeviceVal();
        utility::ParallelFor(mesh_->RefElem3D().Np(), lmesh.Ne2D(), [=](size_t p, size_t ke) {
            const size_t p2D = lift.IndexH2Dto3D(p);
            const Real coef = lift.Coef(p, p2D, ke);
            MOMX_t(p, ke) -= coef * SFLX.MU(p2D, ke);
            MOMY_t(p, ke) -= coef * SFLX.MV(p2D, ke);
            RHOH(p, ke) -= coef * SFLX.SH(p2D, ke);
        });
    }
    utility::Fence();
}

void AtmPhySfDGMDriver::AddMomzTendency(MeshField3D& MOMZ_tp, const MeshField2D& MW) const
{
    CheckFields({&MOMZ_tp});
    CheckFields2D({&MW});
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const BottomFaceLift lift(mesh_->RefElem3D(), lmesh, Lift_.DeviceData());
        const FieldView MOMZ_t = MOMZ_tp.Local(n).DeviceVal(), SFLX_MW = MW.Local(n).DeviceVal();
        utility::ParallelFor(mesh_->RefElem3D().Np(), lmesh.Ne2D(), [=](size_t p, size_t ke) {
            const size_t p2D = lift.IndexH2Dto3D(p);
            MOMZ_t(p, ke) -= lift.Coef(p, p2D, ke) * SFLX_MW(p2D, ke);
        });
    }
    utility::Fence();
}

void AtmPhySfDGMDriver::AddVaporTendency(MeshField3D& DENS_tp, MeshField3D& RHOQV_tp, MeshField3D& RHOH_p,
                                         const SfFluxes& flux, const MeshField2D& SFC_TEMP, const SfInput& in) const
{
    CheckFields({&DENS_tp, &RHOQV_tp, &RHOH_p});
    CheckFluxes(flux);
    CheckInput(in, SFC_TEMP);
    const Real CP_VAPOR = params_.hydro.CP_VAPOR, CV_VAPOR = params_.hydro.CV_VAPOR;
    const Real RPRE00 = 1.0 / common::Const().PRE00;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
        const auto& lmesh = mesh_->LocalMesh(n);
        const BottomFaceLift lift(mesh_->RefElem3D(), lmesh, Lift_.DeviceData());
        const InputViews atm(in, SFC_TEMP, n);
        const FieldView DENS_t = DENS_tp.Local(n).DeviceVal(), RHOQV_t = RHOQV_tp.Local(n).DeviceVal(),
                        RHOH = RHOH_p.Local(n).DeviceVal(), SFLX_QV = flux.QV.Local(n).DeviceVal();
        utility::ParallelFor(mesh_->RefElem3D().Np(), lmesh.Ne2D(), [=](size_t p, size_t ke) {
            const size_t p2D = lift.IndexH2Dto3D(p);
            const Real DENS_t_SF = -lift.Coef(p, p2D, ke) * SFLX_QV(p2D, ke);
            DENS_t(p, ke) += DENS_t_SF;
            RHOQV_t(p, ke) += DENS_t_SF;

            const Real CPtot = atm.CPtot(p, ke), CVtot = atm.CVtot(p, ke);
            const Real CP_t_x_dens = (CP_VAPOR - CPtot) * DENS_t_SF;  // DENS d(CP)/dt
            const Real CV_t_x_dens = (CV_VAPOR - CVtot) * DENS_t_SF;  // DENS d(CV)/dt
            const Real RHOE_t = CV_VAPOR * atm.SFC_TEMP(p2D, ke) * DENS_t_SF;
            RHOH(p, ke) += RHOE_t - (CP_t_x_dens + std::log(atm.PRES(p, ke) * RPRE00) *
                                                       (CVtot / CPtot * CP_t_x_dens - CV_t_x_dens)) *
                                        atm.TEMP(p, ke);
        });
    }
    utility::Fence();
}

}  // namespace surface
}  // namespace FElib
