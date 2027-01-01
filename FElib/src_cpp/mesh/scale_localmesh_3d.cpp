#include "scale_localmesh_3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "scale_meshutil_3d.hpp"
#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {

namespace {

//! @throws std::invalid_argument if the local domain is empty or lcmesh2D does not match it.
void CheckDomain(const CubeLocalDomain3D& dom, const element::ElementBase3D& refElem, const LocalMesh2D* lcmesh2D)
{
    if (dom.NeX < 1 || dom.NeY < 1 || dom.FZ.size() < 2) {
        throw std::invalid_argument("LocalMesh3D: NeX, NeY and NeZ (= FZ.size() - 1) must be >= 1");
    }
    if (!(dom.xmin < dom.xmax) || !(dom.ymin < dom.ymax)) {
        throw std::invalid_argument("LocalMesh3D: the extent must satisfy xmin < xmax and ymin < ymax");
    }
    for (std::size_t k = 1; k < dom.FZ.size(); ++k) {
        if (!(dom.FZ[k - 1] < dom.FZ[k])) throw std::invalid_argument("LocalMesh3D: FZ must be strictly increasing");
    }
    if (lcmesh2D != nullptr &&
        (lcmesh2D->NeX() != dom.NeX || lcmesh2D->NeY() != dom.NeY || lcmesh2D->RefElem().Np() != refElem.Nfp_v())) {
        throw std::invalid_argument("LocalMesh3D: lcmesh2D must have NeX x NeY elements with Np = Nfp_v");
    }
}

//! Volume node of each face node (NfpTot): the lateral faces, then the bottom and top.
std::vector<int> MakeFmask(const element::ElementBase3D& elem)
{
    const auto Fmask_h = elem.Fmask_h(), Fmask_v = elem.Fmask_v();
    std::vector<int> fmask(Fmask_h.data(), Fmask_h.data() + Fmask_h.size());
    fmask.insert(fmask.end(), Fmask_v.data(), Fmask_v.data() + Fmask_v.size());
    return fmask;
}

//! Node positions pos_en(:, ke, :) of element ke, a box with the vertices vx, vy, vz (8), and the
//! derivatives dxdr(p, a, i) = d x_a / d xi_i (Fortran MeshCubeDom3D_coord_conv).
void CoordConv(HostView<Real, 3> pos_en, HostView<Real, 3> dxdr, int ke, const Real (&vx)[8], const Real (&vy)[8],
               const Real (&vz)[8], const element::ElementBase3D& elem)
{
    const int Np = elem.Np();
    const auto x1 = elem.x1(), x2 = elem.x2(), x3 = elem.x3();
    std::fill_n(dxdr.data(), dxdr.size(), 0.0);
    for (int p = 0; p < Np; ++p) {
        pos_en(p, ke, 0) = vx[0] + 0.5 * (x1(p) + 1.0) * (vx[1] - vx[0]);
        pos_en(p, ke, 1) = vy[0] + 0.5 * (x2(p) + 1.0) * (vy[2] - vy[0]);
        pos_en(p, ke, 2) = vz[0] + 0.5 * (x3(p) + 1.0) * (vz[4] - vz[0]);
        dxdr(p, 0, 0) = 0.5 * (vx[1] - vx[0]);
        dxdr(p, 1, 1) = 0.5 * (vy[2] - vy[0]);
        dxdr(p, 2, 2) = 0.5 * (vz[4] - vz[0]);
    }
}

//! Jacobian J and Escale(:, ke, i, j) = d xi_i / d x_j of element ke from dxdr.
void CalcVolumeMetrics(HostView<Real, 2> J, HostView<Real, 4> Escale, HostView<const Real, 3> dxdr, int ke)
{
    const int Np = J.extent(0);
    for (int p = 0; p < Np; ++p) {
        // xY = d x / d xi_2 etc., as in Fortran
        const Real xX = dxdr(p, 0, 0), xY = dxdr(p, 0, 1), xZ = dxdr(p, 0, 2);
        const Real yX = dxdr(p, 1, 0), yY = dxdr(p, 1, 1), yZ = dxdr(p, 1, 2);
        const Real zX = dxdr(p, 2, 0), zY = dxdr(p, 2, 1), zZ = dxdr(p, 2, 2);
        const Real J_ = xX * (yY * zZ - zY * yZ) - yX * (xY * zZ - zY * xZ) + zX * (xY * yZ - yY * xZ);
        J(p, ke) = J_;
        Escale(p, ke, 0, 0) = (yY * zZ - zY * yZ) / J_;
        Escale(p, ke, 0, 1) = -(xY * zZ - zY * xZ) / J_;
        Escale(p, ke, 0, 2) = (xY * yZ - yY * xZ) / J_;
        Escale(p, ke, 1, 0) = -(yX * zZ - zX * yZ) / J_;
        Escale(p, ke, 1, 1) = (xX * zZ - zX * xZ) / J_;
        Escale(p, ke, 1, 2) = -(xX * yZ - yX * xZ) / J_;
        Escale(p, ke, 2, 0) = (yX * zY - zX * yY) / J_;
        Escale(p, ke, 2, 1) = -(xX * zY - zX * xY) / J_;
        Escale(p, ke, 2, 2) = (xX * yY - yX * xY) / J_;
    }
}

//! Outward normal vectors of element ke, not normalized yet (Fortran MeshCubeDom3D_calc_normal):
//! the normal of face f is sign[f] * grad(xi_i) with i = row[f].
void CalcNormal(HostView<Real, 3> normal_fn, HostView<const Real, 4> Escale, int ke, const std::vector<int>& fmask,
                const element::ElementBase3D& elem)
{
    const int row[6] = {1, 0, 1, 0, 2, 2};
    const Real sign[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
    for (int d = 0; d < 3; ++d) {
        int fp = 0;
        for (int f = 0; f < 6; ++f) {
            const int Nfp = f < 4 ? elem.Nfp_h() : elem.Nfp_v();
            for (int i = 0; i < Nfp; ++i, ++fp) normal_fn(fp, ke, d) = sign[f] * Escale(fmask[fp], ke, row[f], d);
        }
    }
}

}  // namespace

LocalMesh3D::LocalMesh3D(int lcdomID, const element::ElementBase3D& refElem, int myrank, const CubeLocalDomain3D& dom,
                         const LocalMesh2D* lcmesh2D)
    : LocalMeshBase(lcdomID, refElem, 3, myrank), refElem3D_(&refElem), lcmesh2D_(lcmesh2D)
{
    CheckDomain(dom, refElem, lcmesh2D);

    tileID_ = dom.tileID;
    panelID_ = dom.panelID;
    NeX_ = dom.NeX;
    NeY_ = dom.NeY;
    NeZ_ = static_cast<int>(dom.FZ.size()) - 1;
    Ne_ = NeX_ * NeY_ * NeZ_;
    Nv_ = (NeX_ + 1) * (NeY_ + 1) * (NeZ_ + 1);
    NeA_ = Ne_ + 2 * (NeX_ + NeY_) * NeZ_ + 2 * NeX_ * NeY_;
    xmin_ = dom.xmin;
    xmax_ = dom.xmax;
    ymin_ = dom.ymin;
    ymax_ = dom.ymax;
    zmin_ = dom.FZ.front();
    zmax_ = dom.FZ.back();

    AllocateBase();
    AllocateArrays();
    meshutil3d::GenCubeDomain(pos_ev_.HostView<2>(nv(), 3), EToV_.HostView<2>(ne(), 8), NeX_, xmin_, xmax_, NeY_,
                              ymin_, ymax_, NeZ_, zmin_, zmax_,
                              HostView<const Real, 1>(dom.FZ.data(), dom.FZ.size()));
    SetGeometricInfo();
    SetDefaultMetrics();
    SetMaps();

    SyncToDeviceBase();
    for (auto* a : {&GI3_, &GsqrtH_, &zlev_, &gam_, &G_ij_, &GIJ_, &lon2D_, &lat2D_}) a->UpdateDevice();
    EMap3Dto2D_.UpdateDevice();
}

void LocalMesh3D::AllocateArrays()
{
    using utility::DualArray;
    GI3_ = DualArray<Real>(np() * neA() * 2);
    GsqrtH_ = DualArray<Real>(nfp_v() * ne2D());
    zlev_ = DualArray<Real>(np() * ne());
    gam_ = DualArray<Real>(np() * neA());
    G_ij_ = DualArray<Real>(nfp_v() * ne2D() * 4);
    GIJ_ = DualArray<Real>(nfp_v() * ne2D() * 4);
    lon2D_ = DualArray<Real>(nfp_v() * ne2D());
    lat2D_ = DualArray<Real>(nfp_v() * ne2D());
    EMap3Dto2D_ = DualArray<int>(ne());
}

void LocalMesh3D::SetGeometricInfo()
{
    const element::ElementBase3D& elem = *refElem3D_;
    const int Np = elem.Np(), NfpTot = elem.NfpTot();
    const auto EToV = this->EToV();
    const auto pos_ev = this->pos_ev();
    const auto pos_en = pos_en_.HostView<3>(Np, Ne_, 3);
    const auto J = J_.HostView<2>(Np, Ne_);
    const auto Escale = Escale_.HostView<4>(Np, Ne_, 3, 3);
    const auto normal_fn = normal_fn_.HostView<3>(NfpTot, Ne_, 3);
    const auto sJ = sJ_.HostView<2>(NfpTot, Ne_);
    const auto Fscale = Fscale_.HostView<2>(NfpTot, Ne_);
    const auto zlev = zlev_.HostView<2>(Np, Ne_);
    const std::vector<int> fmask = MakeFmask(elem);

    FELIB_OMP(omp parallel)
    {
        Real vx[8], vy[8], vz[8];
        std::vector<Real> dxdr_buf(Np * 9);
        const HostView<Real, 3> dxdr(dxdr_buf.data(), Np, 3, 3);
        FELIB_OMP(omp for)
        for (int ke = 0; ke < Ne_; ++ke) {
            for (int v = 0; v < 8; ++v) {
                vx[v] = pos_ev(EToV(ke, v), 0);
                vy[v] = pos_ev(EToV(ke, v), 1);
                vz[v] = pos_ev(EToV(ke, v), 2);
            }
            CoordConv(pos_en, dxdr, ke, vx, vy, vz, elem);
            CalcVolumeMetrics(J, Escale, dxdr, ke);
            for (int p = 0; p < Np; ++p) zlev(p, ke) = pos_en(p, ke, 2);

            CalcNormal(normal_fn, Escale, ke, fmask, elem);
            for (int fp = 0; fp < NfpTot; ++fp) {
                const Real nx = normal_fn(fp, ke, 0), ny = normal_fn(fp, ke, 1), nz = normal_fn(fp, ke, 2);
                const Real s = std::sqrt(nx * nx + ny * ny + nz * nz);
                for (int d = 0; d < 3; ++d) normal_fn(fp, ke, d) /= s;
                sJ(fp, ke) = s * J(fmask[fp], ke);
                Fscale(fp, ke) = sJ(fp, ke) / J(fmask[fp], ke);
            }
        }
    }
}

void LocalMesh3D::SetDefaultMetrics()
{
    // Gsqrt = 1 is set by AllocateBase, and GI3, lon2D and lat2D are zero from the allocation.
    std::fill_n(GsqrtH_.HostData(), GsqrtH_.size(), 1.0);

    const int Np = refElem3D_->Np(), Nfp_v = refElem3D_->Nfp_v(), Ne2D = this->Ne2D();
    const auto gam = gam_.HostView<2>(Np, NeA_);
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < NeA_; ++ke) {
        for (int p = 0; p < Np; ++p) gam(p, ke) = 1.0;
    }

    const auto G_ij = G_ij_.HostView<4>(Nfp_v, Ne2D, 2, 2), GIJ = GIJ_.HostView<4>(Nfp_v, Ne2D, 2, 2);
    for (int i = 0; i < 2; ++i) {  // the other components are zero
        for (int ke2D = 0; ke2D < Ne2D; ++ke2D) {
            for (int p = 0; p < Nfp_v; ++p) G_ij(p, ke2D, i, i) = GIJ(p, ke2D, i, i) = 1.0;
        }
    }
}

void LocalMesh3D::SetMaps()
{
    const element::ElementBase3D& elem = *refElem3D_;
    meshutil3d::GenConnectivity(EToE_.HostView<2>(ne(), nfaces()), EToF_.HostView<2>(ne(), nfaces()), EToV());

    const auto VMapP = VMapP_.HostView<2>(nfpTot(), ne());
    meshutil3d::BuildInteriorMap(VMapM_.HostView<2>(nfpTot(), ne()), VMapP, MapM_.HostView<2>(nfpTot(), ne()),
                                 MapP_.HostView<2>(nfpTot(), ne()), pos_en(), EToE(), EToF(), elem.Fmask_h(),
                                 elem.Fmask_v());
    SetVMapB(meshutil3d::GenPatchBoundaryMap(VMapP, pos_en(), xmin_, xmax_, ymin_, ymax_, zmin_, zmax_,
                                             elem.Fmask_h(), elem.Fmask_v()));

    for (int ke = 0; ke < Ne_; ++ke) EMap3Dto2D_.HostData()[ke] = ke % Ne2D();
}

namespace {
//! Vertical maps of the face nodes of element ke (Fortran GetVmapZ1D and GetVmapZ3D): VMapP is the
//! matching node of the elements ke_below and ke_above (-1: there is none), else VMapM.
void SetVmapZ(HostView<int, 2> VMapM, HostView<int, 2> VMapP, int ke, int ke_below, int ke_above,
              const element::ElementBase3D& elem)
{
    const int Np = elem.Np(), Nfp_h = elem.Nfp_h(), Nfp_v = elem.Nfp_v();
    const auto Fmask_h = elem.Fmask_h(), Fmask_v = elem.Fmask_v();
    for (int f = 0; f < 4; ++f) {
        for (int p = 0; p < Nfp_h; ++p) {
            const int fp = p + f * Nfp_h;
            VMapM(fp, ke) = VMapP(fp, ke) = Fmask_h(p, f) + ke * Np;
        }
    }
    const int ke_P[2] = {ke_below, ke_above};
    for (int f = 0; f < 2; ++f) {
        for (int p = 0; p < Nfp_v; ++p) {
            const int fp = p + 4 * Nfp_h + f * Nfp_v;
            VMapM(fp, ke) = Fmask_v(p, f) + ke * Np;
            VMapP(fp, ke) = ke_P[f] >= 0 ? Fmask_v(p, 1 - f) + ke_P[f] * Np : VMapM(fp, ke);
        }
    }
}
}  // namespace

void LocalMesh3D::GetVmapZ1D(HostView<int, 2> VMapM, HostView<int, 2> VMapP) const
{
    for (const auto& map : {VMapM, VMapP}) {
        meshutil::Require(meshutil::HasShape(map, nfpTot(), NeZ_), "LocalMesh3D::GetVmapZ1D",
                          "VMapM and VMapP must be (NfpTot, NeZ)");
    }
    for (int ke_z = 0; ke_z < NeZ_; ++ke_z) {
        const int ke_below = ke_z > 0 ? ke_z - 1 : -1;
        const int ke_above = ke_z < NeZ_ - 1 ? ke_z + 1 : -1;
        SetVmapZ(VMapM, VMapP, ke_z, ke_below, ke_above, *refElem3D_);
    }
}

void LocalMesh3D::GetVmapZ3D(HostView<int, 2> VMapM, HostView<int, 2> VMapP) const
{
    for (const auto& map : {VMapM, VMapP}) {
        meshutil::Require(meshutil::HasShape(map, nfpTot(), Ne_), "LocalMesh3D::GetVmapZ3D",
                          "VMapM and VMapP must be (NfpTot, Ne)");
    }
    const int Ne2D = this->Ne2D();
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < Ne_; ++ke) {
        const int ke_z = ke / Ne2D;
        const int ke_below = ke_z > 0 ? ke - Ne2D : -1;
        const int ke_above = ke_z < NeZ_ - 1 ? ke + Ne2D : -1;
        SetVmapZ(VMapM, VMapP, ke, ke_below, ke_above, *refElem3D_);
    }
}

template <typename F>
void LocalMesh3D::SetGsqrt(F&& f)
{
    const int Np = refElem3D_->Np();
    const auto IndexH2Dto3D = refElem3D_->IndexH2Dto3D();
    const auto EMap3Dto2D = this->EMap3Dto2D();
    const auto GsqrtH = this->GsqrtH(), gam = this->gam();
    const auto Gsqrt = Gsqrt_.HostView<2>(Np, NeA_);
    const auto set = [&](int p, int ke, Real GsqrtH_p) {
        Gsqrt(p, ke) = f(p, ke) * (gam(p, ke) * gam(p, ke)) * GsqrtH_p;
    };
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < Ne_; ++ke) {
        for (int p = 0; p < Np; ++p) set(p, ke, GsqrtH(IndexH2Dto3D(p), EMap3Dto2D(ke)));
    }

    // Halo nodes: GsqrtH of the own side iM. The last nodes of the halo elements are not used.
    const auto VMapB = this->VMapB();
    const int NB = VMapB.extent(0), Nhalo = (NeA_ - Ne_) * Np;
    for (int b = 0; b < Nhalo; ++b) {
        const int iM = b < NB ? VMapB(b) : -1;
        set(b % Np, Ne_ + b / Np, iM >= 0 ? GsqrtH(IndexH2Dto3D(iM % Np), EMap3Dto2D(iM / Np)) : 1.0);
    }
}

void LocalMesh3D::SetHorizontalMetrics()
{
    if (lcmesh2D_ == nullptr) throw std::logic_error("LocalMesh3D::SetHorizontalMetrics: there is no 2D local mesh");
    const std::size_t len = nfp_v() * ne2D();
    // The interior elements of the 2D arrays, of the same shapes
    const auto copy = [](const Real* from, std::size_t n, utility::DualArray<Real>& to) {
        std::copy(from, from + n, to.HostData());
        to.UpdateDevice();
    };
    copy(lcmesh2D_->Gsqrt().data(), len, GsqrtH_);
    copy(lcmesh2D_->G_ij().data(), 4 * len, G_ij_);
    copy(lcmesh2D_->GIJ().data(), 4 * len, GIJ_);
    copy(lcmesh2D_->lon().data(), len, lon2D_);
    copy(lcmesh2D_->lat().data(), len, lat2D_);
    SetGsqrt([](int, int) { return 1.0; });
    Gsqrt_.UpdateDevice();
}

void LocalMesh3D::SetVCoordMetrics(HostView<const Real, 2> GsqrtV, HostView<const Real, 2> zlev_in,
                                   HostView<const Real, 2> G13, HostView<const Real, 2> G23)
{
    const int Np = refElem3D_->Np();
    for (const auto& v : {GsqrtV, zlev_in, G13, G23}) {
        meshutil::Require(meshutil::HasShape(v, Np, NeA_), "LocalMesh3D::SetVCoordMetrics",
                          "the arrays must be (Np, NeA)");
    }
    const auto zlev = zlev_.HostView<2>(Np, Ne_);
    const auto GI3 = GI3_.HostView<3>(Np, NeA_, 2);
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < Ne_; ++ke) {
        for (int p = 0; p < Np; ++p) zlev(p, ke) = zlev_in(p, ke);
    }
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < NeA_; ++ke) {
        for (int p = 0; p < Np; ++p) {
            GI3(p, ke, 0) = G13(p, ke);
            GI3(p, ke, 1) = G23(p, ke);
        }
    }
    SetGsqrt([&](int p, int ke) { return GsqrtV(p, ke); });
    zlev_.UpdateDevice();
    Gsqrt_.UpdateDevice();
    GI3_.UpdateDevice();
}

LocalMesh3DData<utility::DeviceSpace> LocalMesh3D::DeviceData() const
{
    LocalMesh3DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.NeX = NeX_;
    d.NeY = NeY_;
    d.NeZ = NeZ_;
    d.Ne2D = Ne2D();
    d.Ne2DA = Ne2DA();
    d.xmin = xmin_;
    d.xmax = xmax_;
    d.ymin = ymin_;
    d.ymax = ymax_;
    d.zmin = zmin_;
    d.zmax = zmax_;
    d.GI3 = GI3_.DeviceView<3>(np(), neA(), 2);
    d.GsqrtH = GsqrtH_.DeviceView<2>(nfp_v(), ne2D());
    d.zlev = zlev_.DeviceView<2>(np(), ne());
    d.gam = gam_.DeviceView<2>(np(), neA());
    d.G_ij = G_ij_.DeviceView<4>(nfp_v(), ne2D(), 2, 2);
    d.GIJ = GIJ_.DeviceView<4>(nfp_v(), ne2D(), 2, 2);
    d.lon2D = lon2D_.DeviceView<2>(nfp_v(), ne2D());
    d.lat2D = lat2D_.DeviceView<2>(nfp_v(), ne2D());
    d.EMap3Dto2D = EMap3Dto2D_.DeviceView<1>(ne());
    return d;
}

}  // namespace mesh
}  // namespace FElib
