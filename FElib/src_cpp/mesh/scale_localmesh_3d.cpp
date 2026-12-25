#include "scale_localmesh_3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "scale_meshutil_3d.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {

LocalMesh3D::LocalMesh3D(int lcdomID, const element::ElementBase3D& refElem, int myrank, const CubeLocalDomain3D& dom,
                         const LocalMesh2D* lcmesh2D)
    : LocalMeshBase(lcdomID, refElem, 3, myrank), refElem3D_(&refElem), lcmesh2D_(lcmesh2D)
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

    const std::size_t ne = this->ne();
    meshutil3d::GenCubeDomain(pos_ev_.HostView<2>(nv(), std::size_t(3)), EToV_.HostView<2>(ne, std::size_t(8)), NeX_,
                              xmin_, xmax_, NeY_, ymin_, ymax_, NeZ_, zmin_, zmax_,
                              HostView<const Real, 1>(dom.FZ.data(), dom.FZ.size()));

    // Fortran MeshCubeDom3D_coord_conv / MeshCubeDom3D_calc_normal.
    const auto x1 = refElem.x1(), x2 = refElem.x2(), x3 = refElem.x3();
    const auto pos_en = pos_en_.HostView<3>(np(), ne, std::size_t(3));
    SetGeometricInfo(
        [&](const Real* vx, const Real* vy, const Real* vz, std::size_t ke, HostView<Real, 3> dxdr) {
            for (std::size_t p = 0; p < np(); ++p) {
                pos_en(p, ke, 0) = vx[0] + 0.5 * (x1(p) + 1.0) * (vx[1] - vx[0]);
                pos_en(p, ke, 1) = vy[0] + 0.5 * (x2(p) + 1.0) * (vy[2] - vy[0]);
                pos_en(p, ke, 2) = vz[0] + 0.5 * (x3(p) + 1.0) * (vz[4] - vz[0]);
                for (std::size_t a = 0; a < 3; ++a) {
                    for (std::size_t i = 0; i < 3; ++i) dxdr(p, a, i) = 0.0;
                }
                dxdr(p, 0, 0) = 0.5 * (vx[1] - vx[0]);
                dxdr(p, 1, 1) = 0.5 * (vy[2] - vy[0]);
                dxdr(p, 2, 2) = 0.5 * (vz[4] - vz[0]);
            }
        },
        [&](HostView<const Real, 3> Escale_f, HostView<Real, 2> normal) {
            const std::size_t nfp_h = static_cast<std::size_t>(refElem.Nfp_h()), nfp_v = this->nfp_v();
            // Face f uses the row i of Escale (d xi_i / d x_d) with the sign s.
            const std::size_t row[6] = {1, 0, 1, 0, 2, 2};
            const Real sign[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
            for (std::size_t d = 0; d < 3; ++d) {
                for (std::size_t f = 0; f < 6; ++f) {
                    const std::size_t nfp = f < 4 ? nfp_h : nfp_v;
                    const std::size_t s = f < 4 ? f * nfp_h : 4 * nfp_h + (f - 4) * nfp_v;
                    for (std::size_t i = 0; i < nfp; ++i) normal(s + i, d) = sign[f] * Escale_f(s + i, row[f], d);
                }
            }
        });

    const auto EToE = EToE_.HostView<2>(ne, nfaces());
    const auto EToF = EToF_.HostView<2>(ne, nfaces());
    meshutil3d::GenConnectivity(EToE, EToF, this->EToV());

    const auto VMapP = VMapP_.HostView<2>(nfpTot(), ne);
    meshutil3d::BuildInteriorMap(VMapM_.HostView<2>(nfpTot(), ne), VMapP, MapM_.HostView<2>(nfpTot(), ne),
                                 MapP_.HostView<2>(nfpTot(), ne), this->pos_en(), this->EToE(), this->EToF(),
                                 refElem.Fmask_h(), refElem.Fmask_v());

    const std::vector<int> vmapB = meshutil3d::GenPatchBoundaryMap(VMapP, this->pos_en(), xmin_, xmax_, ymin_, ymax_,
                                                                   zmin_, zmax_, refElem.Fmask_h(), refElem.Fmask_v());
    VMapB_ = DualArray<int>(vmapB.size());
    for (std::size_t i = 0; i < vmapB.size(); ++i) VMapB_.HostData()[i] = vmapB[i];

    const auto emap = EMap3Dto2D_.HostView<1>(ne);
    for (std::size_t ke = 0; ke < ne; ++ke) emap(ke) = static_cast<int>(ke % ne2D());

    SyncToDeviceBase();
    for (DualArray<Real>* a : {&GI3_, &GsqrtH_, &zlev_, &gam_, &G_ij_, &GIJ_, &lon2D_, &lat2D_}) a->UpdateDevice();
    EMap3Dto2D_.UpdateDevice();
}

template <typename CoordConv, typename CalcNormal>
void LocalMesh3D::SetGeometricInfo(CoordConv&& coord_conv, CalcNormal&& calc_normal)
{
    const element::ElementBase3D& elem = *refElem3D_;
    const std::size_t np = this->np(), ne = this->ne(), neA = this->neA(), nfpTot = this->nfpTot();
    const std::size_t nfp_h = static_cast<std::size_t>(elem.Nfp_h()), nfp_v = this->nfp_v();
    const std::size_t nvElem = this->nvElem();
    const auto fm_h = elem.Fmask_h(), fm_v = elem.Fmask_v();
    const auto EToV = this->EToV();
    const auto pos_ev = this->pos_ev();
    const auto pos_en = this->pos_en();

    const auto J = J_.HostView<2>(np, ne);
    const auto Escale = Escale_.HostView<4>(np, ne, std::size_t(3), std::size_t(3));
    const auto normal_fn = normal_fn_.HostView<3>(nfpTot, ne, std::size_t(3));
    const auto sJ = sJ_.HostView<2>(nfpTot, ne);
    const auto Fscale = Fscale_.HostView<2>(nfpTot, ne);
    const auto zlev = zlev_.HostView<2>(np, ne);

    // fmask(fp): volume node of face node fp (the lateral faces, then the bottom and top).
    std::vector<std::size_t> fmask(nfpTot);
    for (std::size_t f = 0; f < 4; ++f) {
        for (std::size_t i = 0; i < nfp_h; ++i) fmask[i + f * nfp_h] = static_cast<std::size_t>(fm_h(i, f));
    }
    for (std::size_t f = 0; f < 2; ++f) {
        for (std::size_t i = 0; i < nfp_v; ++i) fmask[4 * nfp_h + i + f * nfp_v] = static_cast<std::size_t>(fm_v(i, f));
    }

    FELIB_OMP(omp parallel)
    {
        std::vector<Real> vx(nvElem), vy(nvElem), vz(nvElem), dxdr_buf(np * 9);
        std::vector<Real> Escale_f_buf(nfpTot * 9), normal_buf(nfpTot * 3);
        const HostView<Real, 3> dxdr(dxdr_buf.data(), np, 3, 3);
        const HostView<Real, 3> Escale_f(Escale_f_buf.data(), nfpTot, 3, 3);
        const HostView<Real, 2> normal(normal_buf.data(), nfpTot, 3);
        FELIB_OMP(omp for)
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t v = 0; v < nvElem; ++v) {
                const std::size_t n = static_cast<std::size_t>(EToV(ke, v));
                vx[v] = pos_ev(n, 0);
                vy[v] = pos_ev(n, 1);
                vz[v] = pos_ev(n, 2);
            }
            coord_conv(vx.data(), vy.data(), vz.data(), ke, dxdr);

            for (std::size_t p = 0; p < np; ++p) {
                // xY = d x / d xi_2 etc., as in Fortran.
                const Real xX = dxdr(p, 0, 0), xY = dxdr(p, 0, 1), xZ = dxdr(p, 0, 2);
                const Real yX = dxdr(p, 1, 0), yY = dxdr(p, 1, 1), yZ = dxdr(p, 1, 2);
                const Real zX = dxdr(p, 2, 0), zY = dxdr(p, 2, 1), zZ = dxdr(p, 2, 2);
                const Real j = xX * (yY * zZ - zY * yZ) - yX * (xY * zZ - zY * xZ) + zX * (xY * yZ - yY * xZ);
                J(p, ke) = j;
                Escale(p, ke, 0, 0) = (yY * zZ - zY * yZ) / j;
                Escale(p, ke, 0, 1) = -(xY * zZ - zY * xZ) / j;
                Escale(p, ke, 0, 2) = (xY * yZ - yY * xZ) / j;
                Escale(p, ke, 1, 0) = -(yX * zZ - zX * yZ) / j;
                Escale(p, ke, 1, 1) = (xX * zZ - zX * xZ) / j;
                Escale(p, ke, 1, 2) = -(xX * yZ - yX * xZ) / j;
                Escale(p, ke, 2, 0) = (yX * zY - zX * yY) / j;
                Escale(p, ke, 2, 1) = -(xX * zY - zX * xY) / j;
                Escale(p, ke, 2, 2) = (xX * yY - yX * xY) / j;
                zlev(p, ke) = pos_en(p, ke, 2);
            }

            for (std::size_t j = 0; j < 3; ++j) {
                for (std::size_t i = 0; i < 3; ++i) {
                    for (std::size_t fp = 0; fp < nfpTot; ++fp) Escale_f(fp, i, j) = Escale(fmask[fp], ke, i, j);
                }
            }
            calc_normal(HostView<const Real, 3>(Escale_f), normal);

            for (std::size_t fp = 0; fp < nfpTot; ++fp) {
                const Real s = std::sqrt(normal(fp, 0) * normal(fp, 0) + normal(fp, 1) * normal(fp, 1) +
                                         normal(fp, 2) * normal(fp, 2));
                for (std::size_t d = 0; d < 3; ++d) normal_fn(fp, ke, d) = normal(fp, d) / s;
                sJ(fp, ke) = s * J(fmask[fp], ke);
                Fscale(fp, ke) = sJ(fp, ke) / J(fmask[fp], ke);
            }
        }
    }

    // Gsqrt = 1 (all NeA elements) is set by AllocateBase; GI3 = 0 (zero-filled);
    // GsqrtH = gam = 1; G_ij = GIJ = identity.
    const std::size_t ne2D = this->ne2D();
    const auto GsqrtH = GsqrtH_.HostView<2>(nfp_v, ne2D);
    const auto gam = gam_.HostView<2>(np, neA);
    const auto G_ij = G_ij_.HostView<4>(nfp_v, ne2D, std::size_t(2), std::size_t(2));
    const auto GIJ = GIJ_.HostView<4>(nfp_v, ne2D, std::size_t(2), std::size_t(2));
    for (std::size_t ke = 0; ke < ne2D; ++ke) {
        for (std::size_t p = 0; p < nfp_v; ++p) GsqrtH(p, ke) = 1.0;
    }
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < neA; ++ke) {
        for (std::size_t p = 0; p < np; ++p) gam(p, ke) = 1.0;
    }
    for (std::size_t j = 0; j < 2; ++j) {
        for (std::size_t i = 0; i < 2; ++i) {
            const Real v = (i == j) ? 1.0 : 0.0;
            for (std::size_t ke = 0; ke < ne2D; ++ke) {
                for (std::size_t p = 0; p < nfp_v; ++p) G_ij(p, ke, i, j) = GIJ(p, ke, i, j) = v;
            }
        }
    }
}

namespace {
void RequireMapShape(HostView<int, 2> m, std::size_t n0, std::size_t n1, const char* what)
{
    if (m.extent(0) != n0 || m.extent(1) != n1) throw std::invalid_argument(what);
}
}  // namespace

void LocalMesh3D::GetVmapZ1D(HostView<int, 2> VMapM, HostView<int, 2> VMapP) const
{
    const std::size_t nez = static_cast<std::size_t>(NeZ_), nfpTot = this->nfpTot(), np = this->np();
    const char* msg = "LocalMesh3D::GetVmapZ1D: VMapM and VMapP must be (NfpTot, NeZ)";
    RequireMapShape(VMapM, nfpTot, nez, msg);
    RequireMapShape(VMapP, nfpTot, nez, msg);

    const element::ElementBase3D& elem = *refElem3D_;
    const auto fm_h = elem.Fmask_h(), fm_v = elem.Fmask_v();
    const std::size_t nfp_h = static_cast<std::size_t>(elem.Nfp_h()), nfp_v = this->nfp_v();
    const std::size_t vb = 4 * nfp_h, vt = 4 * nfp_h + nfp_v;  // first bottom / top face node
    for (std::size_t kz = 0; kz < nez; ++kz) {
        const int off = static_cast<int>(kz * np);
        for (std::size_t f = 0; f < 4; ++f) {
            for (std::size_t i = 0; i < nfp_h; ++i) VMapM(i + f * nfp_h, kz) = fm_h(i, f) + off;
        }
        for (std::size_t f = 0; f < 2; ++f) {
            for (std::size_t i = 0; i < nfp_v; ++i) VMapM(vb + i + f * nfp_v, kz) = fm_v(i, f) + off;
        }
        for (std::size_t fp = 0; fp < nfpTot; ++fp) VMapP(fp, kz) = VMapM(fp, kz);
        for (std::size_t i = 0; i < nfp_v; ++i) {
            if (kz > 0) VMapP(vb + i, kz) = fm_v(i, 1) + off - static_cast<int>(np);
            if (kz + 1 < nez) VMapP(vt + i, kz) = fm_v(i, 0) + off + static_cast<int>(np);
        }
    }
}

void LocalMesh3D::GetVmapZ3D(HostView<int, 2> VMapM, HostView<int, 2> VMapP) const
{
    const std::size_t ne = this->ne(), ne2D = this->ne2D(), nfpTot = this->nfpTot(), np = this->np();
    const char* msg = "LocalMesh3D::GetVmapZ3D: VMapM and VMapP must be (NfpTot, Ne)";
    RequireMapShape(VMapM, nfpTot, ne, msg);
    RequireMapShape(VMapP, nfpTot, ne, msg);

    const element::ElementBase3D& elem = *refElem3D_;
    const auto fm_h = elem.Fmask_h(), fm_v = elem.Fmask_v();
    const std::size_t nfp_h = static_cast<std::size_t>(elem.Nfp_h()), nfp_v = this->nfp_v();
    const std::size_t vb = 4 * nfp_h, vt = 4 * nfp_h + nfp_v;
    const int below = -static_cast<int>(ne2D * np), above = static_cast<int>(ne2D * np);
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < ne; ++ke) {
        const std::size_t kz = ke / ne2D;
        const int off = static_cast<int>(ke * np);
        for (std::size_t f = 0; f < 4; ++f) {
            for (std::size_t i = 0; i < nfp_h; ++i) VMapM(i + f * nfp_h, ke) = fm_h(i, f) + off;
        }
        for (std::size_t f = 0; f < 2; ++f) {
            for (std::size_t i = 0; i < nfp_v; ++i) VMapM(vb + i + f * nfp_v, ke) = fm_v(i, f) + off;
        }
        for (std::size_t fp = 0; fp < nfpTot; ++fp) VMapP(fp, ke) = VMapM(fp, ke);
        for (std::size_t i = 0; i < nfp_v; ++i) {
            if (kz > 0) VMapP(vb + i, ke) = fm_v(i, 1) + off + below;
            if (kz + 1 < static_cast<std::size_t>(NeZ_)) VMapP(vt + i, ke) = fm_v(i, 0) + off + above;
        }
    }
}

template <typename F>
void LocalMesh3D::SetGsqrt(F&& f)
{
    const std::size_t np = this->np(), ne = this->ne(), neA = this->neA();
    const auto h2d = refElem3D_->IndexH2Dto3D();
    const auto emap = EMap3Dto2D();
    const auto GsqrtH = this->GsqrtH(), gam = this->gam();
    const auto VMapB = this->VMapB();
    const auto Gsqrt = Gsqrt_.HostView<2>(np, neA);
    const auto gh = [&](std::size_t p, std::size_t ke) {
        return GsqrtH(static_cast<std::size_t>(h2d(p)), static_cast<std::size_t>(emap(ke)));
    };
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < neA; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            Real h = 1.0;
            if (ke < ne) {
                h = gh(p, ke);
            } else if (const std::size_t b = p + (ke - ne) * np; b < VMapB.extent(0)) {
                const std::size_t iM = static_cast<std::size_t>(VMapB(b));
                h = gh(iM % np, iM / np);
            }
            Gsqrt(p, ke) = f(p, ke) * (gam(p, ke) * gam(p, ke)) * h;
        }
    }
}

void LocalMesh3D::SetHorizontalMetrics()
{
    if (lcmesh2D_ == nullptr) throw std::logic_error("LocalMesh3D::SetHorizontalMetrics: there is no 2D local mesh");
    const std::size_t n2 = nfp_v(), ne2 = ne2D();
    // The interior elements of the 2D arrays, of the same shapes
    const auto copy = [](const Real* from, std::size_t n, utility::DualArray<Real>& to) {
        std::copy(from, from + n, to.HostData());
        to.UpdateDevice();
    };
    copy(lcmesh2D_->Gsqrt().data(), n2 * ne2, GsqrtH_);
    copy(lcmesh2D_->G_ij().data(), n2 * ne2 * 4, G_ij_);
    copy(lcmesh2D_->GIJ().data(), n2 * ne2 * 4, GIJ_);
    copy(lcmesh2D_->lon().data(), n2 * ne2, lon2D_);
    copy(lcmesh2D_->lat().data(), n2 * ne2, lat2D_);
    SetGsqrt([](std::size_t, std::size_t) { return 1.0; });
    Gsqrt_.UpdateDevice();
}

void LocalMesh3D::SetVCoordMetrics(HostView<const Real, 2> GsqrtV, HostView<const Real, 2> zlev_in,
                                   HostView<const Real, 2> G13, HostView<const Real, 2> G23)
{
    const std::size_t np = this->np(), ne = this->ne(), neA = this->neA();
    for (auto v : {GsqrtV, zlev_in, G13, G23}) {
        if (v.extent(0) != np || v.extent(1) != neA) {
            throw std::invalid_argument("LocalMesh3D::SetVCoordMetrics: the arrays must be (Np, NeA)");
        }
    }
    const auto zlev = zlev_.HostView<2>(np, ne);
    const auto GI3 = GI3_.HostView<3>(np, neA, std::size_t(2));
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) zlev(p, ke) = zlev_in(p, ke);
    }
    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < neA; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            GI3(p, ke, 0) = G13(p, ke);
            GI3(p, ke, 1) = G23(p, ke);
        }
    }
    SetGsqrt([&](std::size_t p, std::size_t ke) { return GsqrtV(p, ke); });
    zlev_.UpdateDevice();
    Gsqrt_.UpdateDevice();
    GI3_.UpdateDevice();
}

LocalMesh3DData<utility::DeviceSpace> LocalMesh3D::DeviceData() const
{
    LocalMesh3DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.NeX = static_cast<std::size_t>(NeX_);
    d.NeY = static_cast<std::size_t>(NeY_);
    d.NeZ = static_cast<std::size_t>(NeZ_);
    d.Ne2D = static_cast<std::size_t>(Ne2D());
    d.Ne2DA = static_cast<std::size_t>(Ne2DA());
    d.xmin = xmin_;
    d.xmax = xmax_;
    d.ymin = ymin_;
    d.ymax = ymax_;
    d.zmin = zmin_;
    d.zmax = zmax_;
    d.GI3 = GI3_.DeviceView<3>(np(), neA(), std::size_t(2));
    d.GsqrtH = GsqrtH_.DeviceView<2>(nfp_v(), ne2D());
    d.zlev = zlev_.DeviceView<2>(np(), ne());
    d.gam = gam_.DeviceView<2>(np(), neA());
    d.G_ij = G_ij_.DeviceView<4>(nfp_v(), ne2D(), std::size_t(2), std::size_t(2));
    d.GIJ = GIJ_.DeviceView<4>(nfp_v(), ne2D(), std::size_t(2), std::size_t(2));
    d.lon2D = lon2D_.DeviceView<2>(nfp_v(), ne2D());
    d.lat2D = lat2D_.DeviceView<2>(nfp_v(), ne2D());
    d.EMap3Dto2D = EMap3Dto2D_.DeviceView<1>(ne());
    return d;
}

}  // namespace mesh
}  // namespace FElib
