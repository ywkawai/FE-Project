#include "scale_localmesh_2d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "scale_meshutil_2d.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {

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

    const std::size_t ne = this->ne();
    meshutil2d::GenRectDomain(pos_ev_.HostView<2>(nv(), std::size_t(2)), EToV_.HostView<2>(ne, std::size_t(4)),
                              NeX_, xmin_, xmax_, NeY_, ymin_, ymax_);

    // Fortran MeshRectDom2D_coord_conv / MeshRectDom2D_calc_normal.
    const auto x1 = refElem.x1(), x2 = refElem.x2();
    const auto pos_en = pos_en_.HostView<3>(np(), ne, std::size_t(2));
    SetGeometricInfo(
        [&](const Real* vx, const Real* vy, std::size_t ke, Real* xr, Real* xs, Real* yr, Real* ys) {
            for (std::size_t p = 0; p < np(); ++p) {
                pos_en(p, ke, 0) = vx[0] + 0.5 * (x1(p) + 1.0) * (vx[1] - vx[0]);
                pos_en(p, ke, 1) = vy[0] + 0.5 * (x2(p) + 1.0) * (vy[2] - vy[0]);
                xr[p] = 0.5 * (vx[1] - vx[0]);
                xs[p] = 0.0;
                yr[p] = 0.0;
                ys[p] = 0.5 * (vy[2] - vy[0]);
            }
        },
        [&](HostView<const Real, 3> Escale_f, HostView<Real, 2> normal) {
            const std::size_t nfp = static_cast<std::size_t>(refElem.Nfp());
            // Face f uses the row i of Escale (d xi_i / d x_d) with the sign s.
            const std::size_t row[4] = {1, 0, 1, 0};
            const Real sign[4] = {-1.0, 1.0, 1.0, -1.0};
            for (std::size_t d = 0; d < 2; ++d) {
                for (std::size_t f = 0; f < 4; ++f) {
                    for (std::size_t i = 0; i < nfp; ++i) {
                        const std::size_t fp = i + f * nfp;
                        normal(fp, d) = sign[f] * Escale_f(fp, row[f], d);
                    }
                }
            }
        });

    const auto EToE = EToE_.HostView<2>(ne, nfaces());
    const auto EToF = EToF_.HostView<2>(ne, nfaces());
    meshutil2d::GenConnectivity(EToE, EToF, this->EToV());

    const auto VMapP = VMapP_.HostView<2>(nfpTot(), ne);
    meshutil2d::BuildInteriorMap(VMapM_.HostView<2>(nfpTot(), ne), VMapP, MapM_.HostView<2>(nfpTot(), ne),
                                 MapP_.HostView<2>(nfpTot(), ne), this->pos_en(), this->EToE(), this->EToF(),
                                 refElem.Fmask());

    const std::vector<int> vmapB =
        meshutil2d::GenPatchBoundaryMap(VMapP, this->pos_en(), xmin_, xmax_, ymin_, ymax_, refElem.Fmask());
    VMapB_ = DualArray<int>(vmapB.size());
    for (std::size_t i = 0; i < vmapB.size(); ++i) VMapB_.HostData()[i] = vmapB[i];

    SyncToDeviceBase();
    G_ij_.UpdateDevice();
    GIJ_.UpdateDevice();
    lon_.UpdateDevice();
    lat_.UpdateDevice();
}

template <typename CoordConv, typename CalcNormal>
void LocalMesh2D::SetGeometricInfo(CoordConv&& coord_conv, CalcNormal&& calc_normal)
{
    const element::ElementBase2D& elem = *refElem2D_;
    const std::size_t np = this->np(), ne = this->ne(), nfpTot = this->nfpTot();
    const std::size_t nfp = static_cast<std::size_t>(elem.Nfp()), nfaces = this->nfaces();
    const std::size_t nvElem = this->nvElem();
    const auto fm = elem.Fmask();
    const auto EToV = this->EToV();
    const auto pos_ev = this->pos_ev();

    const auto J = J_.HostView<2>(np, ne);
    const auto Escale = Escale_.HostView<4>(np, ne, std::size_t(2), std::size_t(2));
    const auto normal_fn = normal_fn_.HostView<3>(nfpTot, ne, std::size_t(2));
    const auto sJ = sJ_.HostView<2>(nfpTot, ne);
    const auto Fscale = Fscale_.HostView<2>(nfpTot, ne);

    // fmask(fp): volume node of face node fp = i + f*Nfp.
    std::vector<std::size_t> fmask(nfpTot);
    for (std::size_t f = 0; f < nfaces; ++f) {
        for (std::size_t i = 0; i < nfp; ++i) fmask[i + f * nfp] = static_cast<std::size_t>(fm(i, f));
    }

    FELIB_OMP(omp parallel)
    {
        std::vector<Real> vx(nvElem), vy(nvElem), xr(np), xs(np), yr(np), ys(np);
        std::vector<Real> Escale_f_buf(nfpTot * 4), normal_buf(nfpTot * 2);
        const HostView<Real, 3> Escale_f(Escale_f_buf.data(), nfpTot, 2, 2);
        const HostView<Real, 2> normal(normal_buf.data(), nfpTot, 2);
        FELIB_OMP(omp for)
        for (std::size_t ke = 0; ke < ne; ++ke) {
            for (std::size_t v = 0; v < nvElem; ++v) {
                const std::size_t n = static_cast<std::size_t>(EToV(ke, v));
                vx[v] = pos_ev(n, 0);
                vy[v] = pos_ev(n, 1);
            }
            coord_conv(vx.data(), vy.data(), ke, xr.data(), xs.data(), yr.data(), ys.data());

            for (std::size_t p = 0; p < np; ++p) {
                J(p, ke) = -xs[p] * yr[p] + xr[p] * ys[p];
                Escale(p, ke, 0, 0) = ys[p] / J(p, ke);
                Escale(p, ke, 0, 1) = -xs[p] / J(p, ke);
                Escale(p, ke, 1, 0) = -yr[p] / J(p, ke);
                Escale(p, ke, 1, 1) = xr[p] / J(p, ke);
            }

            for (std::size_t j = 0; j < 2; ++j) {
                for (std::size_t i = 0; i < 2; ++i) {
                    for (std::size_t fp = 0; fp < nfpTot; ++fp) Escale_f(fp, i, j) = Escale(fmask[fp], ke, i, j);
                }
            }
            calc_normal(HostView<const Real, 3>(Escale_f), normal);

            for (std::size_t fp = 0; fp < nfpTot; ++fp) {
                const Real s = std::sqrt(normal(fp, 0) * normal(fp, 0) + normal(fp, 1) * normal(fp, 1));
                normal_fn(fp, ke, 0) = normal(fp, 0) / s;
                normal_fn(fp, ke, 1) = normal(fp, 1) / s;
                sJ(fp, ke) = s * J(fmask[fp], ke);
                Fscale(fp, ke) = sJ(fp, ke) / J(fmask[fp], ke);
            }
        }
    }

    // Gsqrt = 1 (all NeA elements) is set by AllocateBase; G_ij = GIJ = identity.
    const auto G_ij = G_ij_.HostView<4>(np, ne, std::size_t(2), std::size_t(2));
    const auto GIJ = GIJ_.HostView<4>(np, ne, std::size_t(2), std::size_t(2));
    for (std::size_t j = 0; j < 2; ++j) {
        for (std::size_t i = 0; i < 2; ++i) {
            const Real v = (i == j) ? 1.0 : 0.0;
            for (std::size_t ke = 0; ke < ne; ++ke) {
                for (std::size_t p = 0; p < np; ++p) G_ij(p, ke, i, j) = GIJ(p, ke, i, j) = v;
            }
        }
    }
}

void LocalMesh2D::SetHorizontalMetrics(HostView<const Real, 2> Gsqrt, HostView<const Real, 4> G_ij,
                                       HostView<const Real, 4> GIJ, HostView<const Real, 2> lon,
                                       HostView<const Real, 2> lat)
{
    const std::size_t np = this->np(), ne = this->ne(), len = np * ne;
    for (const auto& v : {Gsqrt, lon, lat}) {
        if (v.extent(0) != np || v.extent(1) != ne) {
            throw std::invalid_argument("LocalMesh2D::SetHorizontalMetrics: Gsqrt, lon and lat must be (Np, Ne)");
        }
    }
    for (const auto& v : {G_ij, GIJ}) {
        if (v.extent(0) != np || v.extent(1) != ne || v.extent(2) != 2 || v.extent(3) != 2) {
            throw std::invalid_argument("LocalMesh2D::SetHorizontalMetrics: G_ij and GIJ must be (Np, Ne, 2, 2)");
        }
    }
    std::copy_n(Gsqrt.data(), len, Gsqrt_.HostData());
    std::copy_n(G_ij.data(), 4 * len, G_ij_.HostData());
    std::copy_n(GIJ.data(), 4 * len, GIJ_.HostData());
    std::copy_n(lon.data(), len, lon_.HostData());
    std::copy_n(lat.data(), len, lat_.HostData());

    const auto VMapB = this->VMapB();
    Real* const g = Gsqrt_.HostData();
    for (std::size_t b = 0; b < VMapB.extent(0); ++b) g[len + b] = g[VMapB(b)];

    for (utility::DualArray<Real>* a : {&Gsqrt_, &G_ij_, &GIJ_, &lon_, &lat_}) a->UpdateDevice();
}

LocalMesh2DData<utility::DeviceSpace> LocalMesh2D::DeviceData() const
{
    LocalMesh2DData<utility::DeviceSpace> d;
    FillDeviceData(d);
    d.NeX = static_cast<std::size_t>(NeX_);
    d.NeY = static_cast<std::size_t>(NeY_);
    d.xmin = xmin_;
    d.xmax = xmax_;
    d.ymin = ymin_;
    d.ymax = ymax_;
    d.G_ij = G_ij_.DeviceView<4>(np(), ne(), std::size_t(2), std::size_t(2));
    d.GIJ = GIJ_.DeviceView<4>(np(), ne(), std::size_t(2), std::size_t(2));
    d.lon = lon_.DeviceView<2>(np(), ne());
    d.lat = lat_.DeviceView<2>(np(), ne());
    return d;
}

}  // namespace mesh
}  // namespace FElib
