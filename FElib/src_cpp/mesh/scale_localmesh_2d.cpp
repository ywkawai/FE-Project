#include "scale_localmesh_2d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "scale_meshutil_2d.hpp"
#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {

namespace {

//! Node positions pos_en(:, ke, :) of element ke, a rectangle with the vertices vx, vy (4), and the
//! derivatives xr = dx/dxi_1, xs = dx/dxi_2, yr, ys (Fortran MeshRectDom2D_coord_conv).
void CoordConv(HostView<Real, 3> pos_en, std::vector<Real>& xr, std::vector<Real>& xs, std::vector<Real>& yr,
               std::vector<Real>& ys, int ke, const Real (&vx)[4], const Real (&vy)[4],
               const element::ElementBase2D& elem)
{
    const int Np = elem.Np();
    const auto x1 = elem.x1(), x2 = elem.x2();
    for (int p = 0; p < Np; ++p) {
        pos_en(p, ke, 0) = vx[0] + 0.5 * (x1(p) + 1.0) * (vx[1] - vx[0]);
        pos_en(p, ke, 1) = vy[0] + 0.5 * (x2(p) + 1.0) * (vy[2] - vy[0]);
        xr[p] = 0.5 * (vx[1] - vx[0]);
        xs[p] = 0.0;
        yr[p] = 0.0;
        ys[p] = 0.5 * (vy[2] - vy[0]);
    }
}

//! Outward normal vectors of element ke, not normalized yet (Fortran MeshRectDom2D_calc_normal):
//! the normal of face f is sign[f] * grad(xi_i) with i = row[f].
void CalcNormal(HostView<Real, 3> normal_fn, HostView<const Real, 4> Escale, int ke, HostView<const int, 2> Fmask)
{
    const int Nfp = Fmask.extent(0);
    const int row[4] = {1, 0, 1, 0};
    const Real sign[4] = {-1.0, 1.0, 1.0, -1.0};
    for (int d = 0; d < 2; ++d) {
        for (int f = 0; f < 4; ++f) {
            for (int i = 0; i < Nfp; ++i) {
                normal_fn(i + f * Nfp, ke, d) = sign[f] * Escale(Fmask(i, f), ke, row[f], d);
            }
        }
    }
}

}  // namespace

LocalMesh2D::LocalMesh2D(int lcdomID, const element::ElementBase2D& refElem, int myrank, const RectLocalDomain2D& dom)
    : LocalMeshBase(lcdomID, refElem, 2, myrank), refElem2D_(&refElem)
{
    if (dom.NeX < 1 || dom.NeY < 1) throw std::invalid_argument("LocalMesh2D: NeX and NeY must be >= 1");
    if (!(dom.xmin < dom.xmax) || !(dom.ymin < dom.ymax)) {
        throw std::invalid_argument("LocalMesh2D: the extent must satisfy xmin < xmax and ymin < ymax");
    }

    tileID_ = dom.tileID;
    panelID_ = dom.panelID;
    NeX_ = dom.NeX;
    NeY_ = dom.NeY;
    Ne_ = NeX_ * NeY_;
    Nv_ = (NeX_ + 1) * (NeY_ + 1);
    NeA_ = Ne_ + 2 * (NeX_ + NeY_);
    xmin_ = dom.xmin;
    xmax_ = dom.xmax;
    ymin_ = dom.ymin;
    ymax_ = dom.ymax;

    AllocateBase();
    using utility::DualArray;
    G_ij_ = DualArray<Real>(np() * ne() * 4);
    GIJ_ = DualArray<Real>(np() * ne() * 4);
    lon_ = DualArray<Real>(np() * ne());
    lat_ = DualArray<Real>(np() * ne());

    meshutil2d::GenRectDomain(pos_ev_.HostView<2>(nv(), 2), EToV_.HostView<2>(ne(), 4), NeX_, xmin_, xmax_, NeY_,
                              ymin_, ymax_);
    SetGeometricInfo();
    SetMaps();

    SyncToDeviceBase();
    for (auto* a : {&G_ij_, &GIJ_, &lon_, &lat_}) a->UpdateDevice();
}

void LocalMesh2D::SetGeometricInfo()
{
    const element::ElementBase2D& elem = *refElem2D_;
    const int Np = elem.Np(), Nfp = elem.Nfp(), NfpTot = elem.NfpTot();
    const auto Fmask = elem.Fmask();
    const auto EToV = this->EToV();
    const auto pos_ev = this->pos_ev();
    const auto pos_en = pos_en_.HostView<3>(Np, Ne_, 2);
    const auto J = J_.HostView<2>(Np, Ne_);
    const auto Escale = Escale_.HostView<4>(Np, Ne_, 2, 2);
    const auto normal_fn = normal_fn_.HostView<3>(NfpTot, Ne_, 2);
    const auto sJ = sJ_.HostView<2>(NfpTot, Ne_);
    const auto Fscale = Fscale_.HostView<2>(NfpTot, Ne_);

    FELIB_OMP(omp parallel)
    {
        Real vx[4], vy[4];
        std::vector<Real> xr(Np), xs(Np), yr(Np), ys(Np);
        FELIB_OMP(omp for)
        for (int ke = 0; ke < Ne_; ++ke) {
            for (int v = 0; v < 4; ++v) {
                vx[v] = pos_ev(EToV(ke, v), 0);
                vy[v] = pos_ev(EToV(ke, v), 1);
            }
            CoordConv(pos_en, xr, xs, yr, ys, ke, vx, vy, elem);
            for (int p = 0; p < Np; ++p) {
                J(p, ke) = -xs[p] * yr[p] + xr[p] * ys[p];
                Escale(p, ke, 0, 0) = ys[p] / J(p, ke);
                Escale(p, ke, 0, 1) = -xs[p] / J(p, ke);
                Escale(p, ke, 1, 0) = -yr[p] / J(p, ke);
                Escale(p, ke, 1, 1) = xr[p] / J(p, ke);
            }

            CalcNormal(normal_fn, Escale, ke, Fmask);
            for (int fp = 0; fp < NfpTot; ++fp) {
                const Real nx = normal_fn(fp, ke, 0), ny = normal_fn(fp, ke, 1);
                const Real s = std::sqrt(nx * nx + ny * ny);
                const Real J_fp = J(Fmask(fp % Nfp, fp / Nfp), ke);
                normal_fn(fp, ke, 0) = nx / s;
                normal_fn(fp, ke, 1) = ny / s;
                sJ(fp, ke) = s * J_fp;
                Fscale(fp, ke) = sJ(fp, ke) / J_fp;
            }
        }
    }

    // G_ij = GIJ = identity (zero from the allocation); Gsqrt = 1 is set by AllocateBase.
    const auto G_ij = G_ij_.HostView<4>(Np, Ne_, 2, 2), GIJ = GIJ_.HostView<4>(Np, Ne_, 2, 2);
    for (int i = 0; i < 2; ++i) {
        for (int ke = 0; ke < Ne_; ++ke) {
            for (int p = 0; p < Np; ++p) G_ij(p, ke, i, i) = GIJ(p, ke, i, i) = 1.0;
        }
    }
}

void LocalMesh2D::SetMaps()
{
    meshutil2d::GenConnectivity(EToE_.HostView<2>(ne(), nfaces()), EToF_.HostView<2>(ne(), nfaces()), EToV());

    const auto Fmask = refElem2D_->Fmask();
    const auto VMapP = VMapP_.HostView<2>(nfpTot(), ne());
    meshutil2d::BuildInteriorMap(VMapM_.HostView<2>(nfpTot(), ne()), VMapP, MapM_.HostView<2>(nfpTot(), ne()),
                                 MapP_.HostView<2>(nfpTot(), ne()), pos_en(), EToE(), EToF(), Fmask);
    SetVMapB(meshutil2d::GenPatchBoundaryMap(VMapP, pos_en(), xmin_, xmax_, ymin_, ymax_, Fmask));
}

void LocalMesh2D::SetHorizontalMetrics(HostView<const Real, 2> Gsqrt, HostView<const Real, 4> G_ij,
                                       HostView<const Real, 4> GIJ, HostView<const Real, 2> lon,
                                       HostView<const Real, 2> lat)
{
    const char* who = "LocalMesh2D::SetHorizontalMetrics";
    for (const auto& v : {Gsqrt, lon, lat}) {
        meshutil::Require(meshutil::HasShape(v, np(), ne()), who, "Gsqrt, lon and lat must be (Np, Ne)");
    }
    for (const auto& v : {G_ij, GIJ}) {
        meshutil::Require(meshutil::HasShape(v, np(), ne(), 2, 2), who, "G_ij and GIJ must be (Np, Ne, 2, 2)");
    }

    const std::size_t len = np() * ne();
    std::copy_n(Gsqrt.data(), len, Gsqrt_.HostData());
    std::copy_n(G_ij.data(), 4 * len, G_ij_.HostData());
    std::copy_n(GIJ.data(), 4 * len, GIJ_.HostData());
    std::copy_n(lon.data(), len, lon_.HostData());
    std::copy_n(lat.data(), len, lat_.HostData());

    // The halo nodes get the values of the own side.
    const auto VMapB = this->VMapB();
    Real* const g = Gsqrt_.HostData();
    for (std::size_t b = 0; b < VMapB.extent(0); ++b) g[len + b] = g[VMapB(b)];

    for (auto* a : {&Gsqrt_, &G_ij_, &GIJ_, &lon_, &lat_}) a->UpdateDevice();
}

LocalMesh2DData<utility::DeviceSpace> LocalMesh2D::DeviceData() const
{
    LocalMesh2DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.NeX = NeX_;
    d.NeY = NeY_;
    d.xmin = xmin_;
    d.xmax = xmax_;
    d.ymin = ymin_;
    d.ymax = ymax_;
    d.G_ij = G_ij_.DeviceView<4>(np(), ne(), 2, 2);
    d.GIJ = GIJ_.DeviceView<4>(np(), ne(), 2, 2);
    d.lon = lon_.DeviceView<2>(np(), ne());
    d.lat = lat_.DeviceView<2>(np(), ne());
    return d;
}

}  // namespace mesh
}  // namespace FElib
