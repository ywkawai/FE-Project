#include "scale_meshutil_2d.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {
namespace meshutil2d {

namespace {
void Require(bool cond, const char* who, const char* what)
{
    if (!cond) throw std::invalid_argument(std::string(who) + ": " + what);
}

//! Vertices (local indices in EToV) of each face, in the Fortran order.
constexpr int kFaceVertex[4][2] = {{0, 1}, {1, 3}, {3, 2}, {2, 0}};
}  // namespace

void GenRectDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, int Ke_x, Real xmin, Real xmax, int Ke_y,
                   Real ymin, Real ymax)
{
    const char* who = "GenRectDomain";
    Require(Ke_x >= 1 && Ke_y >= 1, who, "Ke_x and Ke_y must be >= 1");
    const std::size_t kx = static_cast<std::size_t>(Ke_x), ky = static_cast<std::size_t>(Ke_y);
    const std::size_t nvx = kx + 1, nvy = ky + 1;
    Require(pos_v.extent(0) == nvx * nvy && pos_v.extent(1) == 2, who, "pos_v must be ((Ke_x+1)*(Ke_y+1), 2)");
    Require(EToV.extent(0) == kx * ky && EToV.extent(1) == 4, who, "EToV must be (Ke_x*Ke_y, 4)");

    for (std::size_t j = 0; j < nvy; ++j) {
        for (std::size_t i = 0; i < nvx; ++i) {
            const std::size_t n = i + j * nvx;
            pos_v(n, 0) = (xmax - xmin) * static_cast<Real>(i) / static_cast<Real>(nvx - 1) + xmin;
            pos_v(n, 1) = (ymax - ymin) * static_cast<Real>(j) / static_cast<Real>(nvy - 1) + ymin;
        }
    }
    for (std::size_t j = 0; j < ky; ++j) {
        for (std::size_t i = 0; i < kx; ++i) {
            const std::size_t n = i + j * kx;
            const int v0 = static_cast<int>(i + j * nvx), nvxi = static_cast<int>(nvx);
            EToV(n, 0) = v0;
            EToV(n, 1) = v0 + 1;
            EToV(n, 2) = v0 + nvxi;
            EToV(n, 3) = v0 + 1 + nvxi;
        }
    }
}

void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV)
{
    const std::size_t ne = EToV.extent(0);
    Require(EToV.extent(1) == 4, "GenConnectivity", "EToV must be (Ne, 4)");
    Require(EToE.extent(0) == ne && EToE.extent(1) == 4, "GenConnectivity", "EToE must be (Ne, 4)");

    std::vector<int> face_vertices(ne * 4 * 2);
    for (std::size_t f = 0; f < 4; ++f) {
        for (std::size_t ke = 0; ke < ne; ++ke) {
            const std::size_t r = ke + f * ne;
            face_vertices[2 * r] = EToV(ke, static_cast<std::size_t>(kFaceVertex[f][0]));
            face_vertices[2 * r + 1] = EToV(ke, static_cast<std::size_t>(kFaceVertex[f][1]));
        }
    }
    meshutil::GenConnectivityFromFaces(std::move(face_vertices), 2, EToE, EToF);
}

void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const int, 2> EToE, HostView<const int, 2> EToF,
                      HostView<const int, 2> Fmask)
{
    const char* who = "BuildInteriorMap";
    const std::size_t np = pos_en.extent(0);
    const std::size_t ne = pos_en.extent(1);
    const std::size_t nfp = Fmask.extent(0);
    const std::size_t nfaces = Fmask.extent(1);
    const std::size_t nfpTot = nfp * nfaces;
    Require(pos_en.extent(2) == 2, who, "pos_en must be (Np, Ne, 2)");
    Require(EToE.extent(0) == ne && EToE.extent(1) == nfaces && EToF.extent(0) == ne && EToF.extent(1) == nfaces,
            who, "EToE/EToF must be (Ne, Nfaces)");
    for (auto v : {VMapM, VMapP, MapM, MapP}) {
        Require(v.extent(0) == nfpTot && v.extent(1) == ne, who, "the maps must be (NfpTot, Ne)");
    }

    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t f = 0; f < nfaces; ++f) {
            for (std::size_t p = 0; p < nfp; ++p) {
                const std::size_t fp = p + f * nfp;
                MapM(fp, ke) = MapP(fp, ke) = static_cast<int>(fp + ke * nfpTot);
                VMapM(fp, ke) = Fmask(p, f) + static_cast<int>(ke * np);
            }
        }
    }

    // Squared distance between node p of element ke and node q of element kn
    const auto dist2 = [&](std::size_t p, std::size_t ke, std::size_t q, std::size_t kn) {
        const Real dx = pos_en(p, ke, 0) - pos_en(q, kn, 0), dy = pos_en(p, ke, 1) - pos_en(q, kn, 1);
        return dx * dx + dy * dy;
    };
    FELIB_OMP(omp parallel for)
    for (std::size_t ke1 = 0; ke1 < ne; ++ke1) {
        for (std::size_t f1 = 0; f1 < nfaces; ++f1) {
            const std::size_t ke2 = static_cast<std::size_t>(EToE(ke1, f1));
            const std::size_t f2 = static_cast<std::size_t>(EToF(ke1, f1));
            const auto node2 = [&](std::size_t i) { return static_cast<std::size_t>(Fmask(i, f2)); };
            const meshutil::FaceNodeMatcher matcher(nfp,
                                                    [&](std::size_t i) { return dist2(node2(0), ke2, node2(i), ke2); });
            for (std::size_t idM = 0; idM < nfp; ++idM) {
                const std::size_t m = static_cast<std::size_t>(Fmask(idM, f1));
                const std::size_t idP = matcher.Find(idM, [&](std::size_t i) { return dist2(m, ke1, node2(i), ke2); });
                VMapP(idM + f1 * nfp, ke1) = VMapM(idP + f2 * nfp, ke2);
                MapP(idM + f1 * nfp, ke1) = static_cast<int>(idP + f2 * nfp + ke2 * nfpTot);
            }
        }
    }
}

std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     Real ymin, Real ymax, HostView<const int, 2> Fmask)
{
    const char* who = "GenPatchBoundaryMap";
    const std::size_t np = pos_en.extent(0);
    const std::size_t ne = pos_en.extent(1);
    const std::size_t nfp = Fmask.extent(0);
    const std::size_t nfaces = Fmask.extent(1);
    Require(pos_en.extent(2) == 2, who, "pos_en must be (Np, Ne, 2)");
    Require(VMapP.extent(0) == nfp * nfaces && VMapP.extent(1) == ne, who, "VMapP must be (NfpTot, Ne)");
    Require(xmax != xmin && ymax != ymin, who, "the extent must not be empty");

    constexpr Real kNodeTol = 1.0E-12;
    const Real rdomx = 1.0 / (xmax - xmin), rdomy = 1.0 / (ymax - ymin);

    // (element, face) pairs on each boundary of the local mesh, in element order.
    std::vector<std::size_t> elem_ids[4], face_ids[4];
    const auto eval = [&](int b, Real r, Real rbc, Real fac, std::size_t ke, std::size_t f) {
        if (std::abs(r - rbc) * fac < kNodeTol) {
            elem_ids[b].push_back(ke);
            face_ids[b].push_back(f);
        }
    };
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t f = 0; f < nfaces; ++f) {
            Real x = 0.0, y = 0.0;
            for (std::size_t p = 0; p < nfp; ++p) {
                const std::size_t n = static_cast<std::size_t>(Fmask(p, f));
                x += pos_en(n, ke, 0) / static_cast<Real>(nfp);
                y += pos_en(n, ke, 1) / static_cast<Real>(nfp);
            }
            eval(0, y, ymin, rdomy, ke, f);
            eval(1, x, xmax, rdomx, ke, f);
            eval(2, y, ymax, rdomy, ke, f);
            eval(3, x, xmin, rdomx, ke, f);
        }
    }

    std::vector<int> VMapB;
    for (int b = 0; b < 4; ++b) {
        for (std::size_t i = 0; i < elem_ids[b].size(); ++i) {
            const std::size_t ke = elem_ids[b][i], f = face_ids[b][i];
            for (std::size_t p = 0; p < nfp; ++p) {
                VMapP(p + f * nfp, ke) = static_cast<int>(np * ne + VMapB.size());
                VMapB.push_back(Fmask(p, f) + static_cast<int>(ke * np));
            }
        }
    }
    return VMapB;
}

std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size, int NeX, int NeY, int Nfp)
{
    const char* who = "GenPatchBoundaryMapWide";
    Require(NeX >= 1 && NeY >= 1 && Nfp >= 1, who, "NeX, NeY and Nfp must be >= 1");
    Require(halo_size >= 1 && halo_size <= Nfp, who, "halo_size must be in [1, Nfp]");
    const std::size_t nex = static_cast<std::size_t>(NeX), ney = static_cast<std::size_t>(NeY);
    const std::size_t nfp = static_cast<std::size_t>(Nfp), h = static_cast<std::size_t>(halo_size);
    Require(VMapB.extent(0) == 2 * (nex + ney) * nfp, who, "VMapB must have 2*(NeX+NeY)*Nfp entries");

    // Number of boundary faces and the shift of the node index per halo row, for each side.
    const std::size_t nface[4] = {nex, ney, nex, ney};
    const int shift[4] = {Nfp, -1, -Nfp, 1};

    std::vector<int> out(2 * (nex + ney) * nfp * h);
    std::size_t iso = 0, isso = 0;
    for (int b = 0; b < 4; ++b) {
        for (std::size_t ke = 0; ke < nface[b]; ++ke) {
            for (std::size_t ph = 0; ph < h; ++ph) {
                for (std::size_t p = 0; p < nfp; ++p) {
                    out[isso + p + ph * nfp + ke * nfp * h] = VMapB(iso + p + ke * nfp) + static_cast<int>(ph) * shift[b];
                }
            }
        }
        iso += nface[b] * nfp;
        isso += nface[b] * nfp * h;
    }
    return out;
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                    bool isPeriodicX, bool isPeriodicY, int Ne_x, int Ne_y)
{
    const char* who = "BuildGlobalMap";
    Require(Ne_x >= 1 && Ne_y >= 1, who, "Ne_x and Ne_y must be >= 1");
    const std::size_t nx = static_cast<std::size_t>(Ne_x), ny = static_cast<std::size_t>(Ne_y);
    const std::size_t ntile = nx * ny;
    Require(panelID_table.extent(0) == ntile && pi_table.extent(0) == ntile && pj_table.extent(0) == ntile, who,
            "the tables must have Ne_x*Ne_y entries");
    for (auto v : {tileID_map, tileFaceID_map, tilePanelID_map}) {
        Require(v.extent(0) == 4 && v.extent(1) == ntile, who, "the tile maps must be (4, Ne_x*Ne_y)");
    }

    // Tiles as the elements of a Ne_x x Ne_y mesh.
    std::vector<int> EToV_buf(ntile * 4), EToE_buf(ntile * 4), EToF_buf(ntile * 4);
    const HostView<int, 2> EToV(EToV_buf.data(), ntile, 4);
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t t = i + j * nx;
            panelID_table(t) = 0;
            pi_table(t) = static_cast<int>(i);
            pj_table(t) = static_cast<int>(j);
            const int v0 = static_cast<int>(i + j * (nx + 1)), nvx = static_cast<int>(nx + 1);
            EToV(t, 0) = v0;
            EToV(t, 1) = v0 + 1;
            EToV(t, 2) = v0 + nvx;
            EToV(t, 3) = v0 + 1 + nvx;
        }
    }
    const HostView<int, 2> EToE(EToE_buf.data(), ntile, 4), EToF(EToF_buf.data(), ntile, 4);
    GenConnectivity(EToE, EToF, EToV);

    for (std::size_t t = 0; t < ntile; ++t) {
        for (std::size_t f = 0; f < 4; ++f) {
            tileID_map(f, t) = EToE(t, f);
            tileFaceID_map(f, t) = EToF(t, f);
            tilePanelID_map(f, t) = panelID_table(static_cast<std::size_t>(EToE(t, f)));
        }
    }

    for (std::size_t t = 0; t < ntile; ++t) {
        const int i = pi_table(t), j = pj_table(t);
        if (isPeriodicX) {
            if (i == 0 && tileFaceID_map(3, t) == 3) {
                tileID_map(3, t) = (Ne_x - 1) + j * Ne_x;
                tileFaceID_map(3, t) = 1;
            }
            if (i == Ne_x - 1 && tileFaceID_map(1, t) == 1) {
                tileID_map(1, t) = j * Ne_x;
                tileFaceID_map(1, t) = 3;
            }
        }
        if (isPeriodicY) {
            if (j == 0 && tileFaceID_map(0, t) == 0) {
                tileID_map(0, t) = i + (Ne_y - 1) * Ne_x;
                tileFaceID_map(0, t) = 2;
            }
            if (j == Ne_y - 1 && tileFaceID_map(2, t) == 2) {
                tileID_map(2, t) = i;
                tileFaceID_map(2, t) = 0;
            }
        }
    }
}

}  // namespace meshutil2d
}  // namespace mesh
}  // namespace FElib
