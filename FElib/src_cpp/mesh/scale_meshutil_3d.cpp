#include "scale_meshutil_3d.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {
namespace meshutil3d {

namespace {
void Require(bool cond, const char* who, const char* what)
{
    if (!cond) throw std::invalid_argument(std::string(who) + ": " + what);
}

constexpr std::size_t kNfacesH = 4, kNfacesV = 2, kNfaces = 6;

//! Vertices (local indices in EToV) of each face, in the Fortran order.
constexpr int kFaceVertex[kNfaces][4] = {{0, 1, 5, 4}, {1, 3, 7, 5}, {3, 2, 6, 7},
                                         {2, 0, 4, 6}, {0, 2, 3, 1}, {4, 5, 7, 6}};

//! EToV of the hexahedron (i, j, k) of a grid with nvx x nvy vertices per level.
void SetHexVertices(HostView<int, 2> EToV, std::size_t n, std::size_t i, std::size_t j, std::size_t k,
                    std::size_t nvx, std::size_t nvy)
{
    const int v0 = static_cast<int>(i + j * nvx + k * nvx * nvy);
    const int dx = 1, dy = static_cast<int>(nvx), dz = static_cast<int>(nvx * nvy);
    EToV(n, 0) = v0;
    EToV(n, 1) = v0 + dx;
    EToV(n, 2) = v0 + dy;
    EToV(n, 3) = v0 + dx + dy;
    EToV(n, 4) = v0 + dz;
    EToV(n, 5) = v0 + dx + dz;
    EToV(n, 6) = v0 + dy + dz;
    EToV(n, 7) = v0 + dx + dy + dz;
}
}  // namespace

void GenCubeDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, int Ke_x, Real xmin, Real xmax, int Ke_y,
                   Real ymin, Real ymax, int Ke_z, Real zmin, Real zmax, HostView<const Real, 1> Fz)
{
    const char* who = "GenCubeDomain";
    Require(Ke_x >= 1 && Ke_y >= 1 && Ke_z >= 1, who, "Ke_x, Ke_y and Ke_z must be >= 1");
    const std::size_t kx = static_cast<std::size_t>(Ke_x), ky = static_cast<std::size_t>(Ke_y),
                      kz = static_cast<std::size_t>(Ke_z);
    const std::size_t nvx = kx + 1, nvy = ky + 1, nvz = kz + 1;
    Require(pos_v.extent(0) == nvx * nvy * nvz && pos_v.extent(1) == 3, who,
            "pos_v must be ((Ke_x+1)*(Ke_y+1)*(Ke_z+1), 3)");
    Require(EToV.extent(0) == kx * ky * kz && EToV.extent(1) == 8, who, "EToV must be (Ke_x*Ke_y*Ke_z, 8)");
    const bool has_fz = Fz.extent(0) > 0;
    Require(!has_fz || Fz.extent(0) == nvz, who, "Fz must be empty or have Ke_z+1 entries");

    for (std::size_t k = 0; k < nvz; ++k) {
        const Real z = has_fz ? Fz(k) : (zmax - zmin) * static_cast<Real>(k) / static_cast<Real>(nvz - 1) + zmin;
        for (std::size_t j = 0; j < nvy; ++j) {
            for (std::size_t i = 0; i < nvx; ++i) {
                const std::size_t n = i + j * nvx + k * nvx * nvy;
                pos_v(n, 0) = (xmax - xmin) * static_cast<Real>(i) / static_cast<Real>(nvx - 1) + xmin;
                pos_v(n, 1) = (ymax - ymin) * static_cast<Real>(j) / static_cast<Real>(nvy - 1) + ymin;
                pos_v(n, 2) = z;
            }
        }
    }
    for (std::size_t k = 0; k < kz; ++k) {
        for (std::size_t j = 0; j < ky; ++j) {
            for (std::size_t i = 0; i < kx; ++i) SetHexVertices(EToV, i + j * kx + k * kx * ky, i, j, k, nvx, nvy);
        }
    }
}

void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV)
{
    const std::size_t ne = EToV.extent(0);
    Require(EToV.extent(1) == 8, "GenConnectivity", "EToV must be (Ne, 8)");
    Require(EToE.extent(0) == ne && EToE.extent(1) == kNfaces, "GenConnectivity", "EToE must be (Ne, 6)");

    std::vector<int> face_vertices(ne * kNfaces * 4);
    for (std::size_t f = 0; f < kNfaces; ++f) {
        for (std::size_t ke = 0; ke < ne; ++ke) {
            const std::size_t r = ke + f * ne;
            for (std::size_t v = 0; v < 4; ++v) {
                face_vertices[4 * r + v] = EToV(ke, static_cast<std::size_t>(kFaceVertex[f][v]));
            }
        }
    }
    meshutil::GenConnectivityFromFaces(std::move(face_vertices), 4, EToE, EToF);
}

void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const int, 2> EToE, HostView<const int, 2> EToF,
                      HostView<const int, 2> Fmask_h, HostView<const int, 2> Fmask_v)
{
    const char* who = "BuildInteriorMap";
    const std::size_t np = pos_en.extent(0);
    const std::size_t ne = pos_en.extent(1);
    const std::size_t nfp_h = Fmask_h.extent(0), nfp_v = Fmask_v.extent(0);
    const std::size_t nfpTot = kNfacesH * nfp_h + kNfacesV * nfp_v;
    Require(pos_en.extent(2) == 3, who, "pos_en must be (Np, Ne, 3)");
    Require(Fmask_h.extent(1) == kNfacesH && Fmask_v.extent(1) == kNfacesV, who,
            "Fmask_h must be (Nfp_h, 4) and Fmask_v (Nfp_v, 2)");
    Require(EToE.extent(0) == ne && EToE.extent(1) == kNfaces && EToF.extent(0) == ne && EToF.extent(1) == kNfaces,
            who, "EToE/EToF must be (Ne, 6)");
    for (auto v : {VMapM, VMapP, MapM, MapP}) {
        Require(v.extent(0) == nfpTot && v.extent(1) == ne, who, "the maps must be (NfpTot, Ne)");
    }

    // Face f: its first face node, its number of nodes and its volume node of each face node.
    const auto face_start = [&](std::size_t f) { return f < kNfacesH ? f * nfp_h : kNfacesH * nfp_h + (f - kNfacesH) * nfp_v; };
    const auto face_nfp = [&](std::size_t f) { return f < kNfacesH ? nfp_h : nfp_v; };
    const auto fmask = [&](std::size_t p, std::size_t f) { return f < kNfacesH ? Fmask_h(p, f) : Fmask_v(p, f - kNfacesH); };

    FELIB_OMP(omp parallel for)
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t f = 0; f < kNfaces; ++f) {
            for (std::size_t p = 0; p < face_nfp(f); ++p) {
                const std::size_t fp = face_start(f) + p;
                MapM(fp, ke) = MapP(fp, ke) = static_cast<int>(fp + ke * nfpTot);
                VMapM(fp, ke) = fmask(p, f) + static_cast<int>(ke * np);
            }
        }
    }

    // Squared distance between node p of element ke and node q of element kn
    const auto dist2 = [&](std::size_t p, std::size_t ke, std::size_t q, std::size_t kn) {
        const Real dx = pos_en(p, ke, 0) - pos_en(q, kn, 0), dy = pos_en(p, ke, 1) - pos_en(q, kn, 1),
                   dz = pos_en(p, ke, 2) - pos_en(q, kn, 2);
        return dx * dx + dy * dy + dz * dz;
    };
    FELIB_OMP(omp parallel for)
    for (std::size_t ke1 = 0; ke1 < ne; ++ke1) {
        for (std::size_t f1 = 0; f1 < kNfaces; ++f1) {
            const std::size_t ke2 = static_cast<std::size_t>(EToE(ke1, f1));
            const std::size_t f2 = static_cast<std::size_t>(EToF(ke1, f1));
            const std::size_t nfp = face_nfp(f1), s1 = face_start(f1), s2 = face_start(f2);
            const auto node2 = [&](std::size_t i) { return static_cast<std::size_t>(fmask(i, f2)); };
            const meshutil::FaceNodeMatcher matcher(nfp,
                                                    [&](std::size_t i) { return dist2(node2(0), ke2, node2(i), ke2); });
            for (std::size_t idM = 0; idM < nfp; ++idM) {
                const std::size_t m = static_cast<std::size_t>(fmask(idM, f1));
                const std::size_t idP = matcher.Find(idM, [&](std::size_t i) { return dist2(m, ke1, node2(i), ke2); });
                VMapP(s1 + idM, ke1) = VMapM(s2 + idP, ke2);
                MapP(s1 + idM, ke1) = static_cast<int>(s2 + idP + ke2 * nfpTot);
            }
        }
    }
}

std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     Real ymin, Real ymax, Real zmin, Real zmax, HostView<const int, 2> Fmask_h,
                                     HostView<const int, 2> Fmask_v)
{
    const char* who = "GenPatchBoundaryMap";
    const std::size_t np = pos_en.extent(0);
    const std::size_t ne = pos_en.extent(1);
    const std::size_t nfp_h = Fmask_h.extent(0), nfp_v = Fmask_v.extent(0);
    Require(pos_en.extent(2) == 3, who, "pos_en must be (Np, Ne, 3)");
    Require(Fmask_h.extent(1) == kNfacesH && Fmask_v.extent(1) == kNfacesV, who,
            "Fmask_h must be (Nfp_h, 4) and Fmask_v (Nfp_v, 2)");
    Require(VMapP.extent(0) == kNfacesH * nfp_h + kNfacesV * nfp_v && VMapP.extent(1) == ne, who,
            "VMapP must be (NfpTot, Ne)");
    Require(xmax != xmin && ymax != ymin && zmax != zmin, who, "the extent must not be empty");

    constexpr Real kNodeTol = 1.0E-12;
    const Real rdomx = 1.0 / (xmax - xmin), rdomy = 1.0 / (ymax - ymin), rdomz = 1.0 / std::abs(zmax - zmin);

    // (element, face) pairs on each boundary of the local mesh, in element order.
    std::vector<std::size_t> elem_ids[kNfaces], face_ids[kNfaces];
    const auto eval = [&](std::size_t b, Real r, Real rbc, Real fac, std::size_t ke, std::size_t f) {
        if (std::abs(r - rbc) * fac < kNodeTol) {
            elem_ids[b].push_back(ke);
            face_ids[b].push_back(f);
        }
    };
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t f = 0; f < kNfacesH; ++f) {
            Real x = 0.0, y = 0.0;
            for (std::size_t p = 0; p < nfp_h; ++p) {
                const std::size_t n = static_cast<std::size_t>(Fmask_h(p, f));
                x += pos_en(n, ke, 0);
                y += pos_en(n, ke, 1);
            }
            x /= static_cast<Real>(nfp_h);
            y /= static_cast<Real>(nfp_h);
            eval(0, y, ymin, rdomy, ke, f);
            eval(1, x, xmax, rdomx, ke, f);
            eval(2, y, ymax, rdomy, ke, f);
            eval(3, x, xmin, rdomx, ke, f);
        }
        for (std::size_t f = 0; f < kNfacesV; ++f) {
            Real z = 0.0;
            for (std::size_t p = 0; p < nfp_v; ++p) z += pos_en(static_cast<std::size_t>(Fmask_v(p, f)), ke, 2);
            z /= static_cast<Real>(nfp_v);
            eval(4, z, zmin, rdomz, ke, f);
            eval(5, z, zmax, rdomz, ke, f);
        }
    }

    std::vector<int> VMapB;
    for (std::size_t b = 0; b < kNfaces; ++b) {
        const bool lateral = b < kNfacesH;
        const std::size_t nfp = lateral ? nfp_h : nfp_v;
        for (std::size_t i = 0; i < elem_ids[b].size(); ++i) {
            const std::size_t ke = elem_ids[b][i], f = face_ids[b][i];
            const std::size_t s = lateral ? f * nfp_h : kNfacesH * nfp_h + f * nfp_v;
            for (std::size_t p = 0; p < nfp; ++p) {
                VMapP(s + p, ke) = static_cast<int>(np * ne + VMapB.size());
                VMapB.push_back((lateral ? Fmask_h(p, f) : Fmask_v(p, f)) + static_cast<int>(ke * np));
            }
        }
    }
    return VMapB;
}

std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size_h, int halo_size_v, int NeX,
                                         int NeY, int NeZ, int Nfp_h, int Nfp_v, int Nnode_h1D)
{
    const char* who = "GenPatchBoundaryMapWide";
    Require(NeX >= 1 && NeY >= 1 && NeZ >= 1 && Nfp_h >= 1 && Nfp_v >= 1 && Nnode_h1D >= 1, who,
            "NeX, NeY, NeZ, Nfp_h, Nfp_v and Nnode_h1D must be >= 1");
    Require(halo_size_h >= 1 && halo_size_h <= Nnode_h1D, who, "halo_size_h must be in [1, Nnode_h1D]");
    Require(halo_size_v == 1, who, "halo_size_v must be 1");
    const std::size_t nex = static_cast<std::size_t>(NeX), ney = static_cast<std::size_t>(NeY),
                      nez = static_cast<std::size_t>(NeZ);
    const std::size_t nfp_h = static_cast<std::size_t>(Nfp_h), nfp_v = static_cast<std::size_t>(Nfp_v);
    const std::size_t h = static_cast<std::size_t>(halo_size_h);
    const std::size_t nlat = 2 * (nex + ney) * nez * nfp_h, nvert = 2 * nex * ney * nfp_v;
    Require(VMapB.extent(0) == nlat + nvert, who, "VMapB must have 2*(NeX+NeY)*NeZ*Nfp_h + 2*NeX*NeY*Nfp_v entries");

    // Number of boundary faces and the shift of the node index per halo row, for each lateral side.
    const std::size_t nface[4] = {nex * nez, ney * nez, nex * nez, ney * nez};
    const int shift[4] = {Nnode_h1D, -1, -Nnode_h1D, 1};

    std::vector<int> out(nlat * h + nvert);
    std::size_t iso = 0, isso = 0;
    for (int b = 0; b < 4; ++b) {
        for (std::size_t ke = 0; ke < nface[b]; ++ke) {
            for (std::size_t ph = 0; ph < h; ++ph) {
                for (std::size_t p = 0; p < nfp_h; ++p) {
                    out[isso + p + ph * nfp_h + ke * nfp_h * h] =
                        VMapB(iso + p + ke * nfp_h) + static_cast<int>(ph) * shift[b];
                }
            }
        }
        iso += nface[b] * nfp_h;
        isso += nface[b] * nfp_h * h;
    }
    for (std::size_t i = 0; i < nvert; ++i) out[nlat * h + i] = VMapB(nlat + i);
    return out;
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 1> pk_table, HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map,
                    HostView<int, 2> tilePanelID_map, bool isPeriodicX, bool isPeriodicY, bool isPeriodicZ, int Ne_x,
                    int Ne_y, int Ne_z)
{
    const char* who = "BuildGlobalMap";
    Require(Ne_x >= 1 && Ne_y >= 1 && Ne_z >= 1, who, "Ne_x, Ne_y and Ne_z must be >= 1");
    const std::size_t nx = static_cast<std::size_t>(Ne_x), ny = static_cast<std::size_t>(Ne_y),
                      nz = static_cast<std::size_t>(Ne_z);
    const std::size_t ntile = nx * ny * nz;
    Require(panelID_table.extent(0) == ntile && pi_table.extent(0) == ntile && pj_table.extent(0) == ntile &&
                pk_table.extent(0) == ntile,
            who, "the tables must have Ne_x*Ne_y*Ne_z entries");
    for (auto v : {tileID_map, tileFaceID_map, tilePanelID_map}) {
        Require(v.extent(0) == kNfaces && v.extent(1) == ntile, who, "the tile maps must be (6, Ne_x*Ne_y*Ne_z)");
    }

    // Tiles as the elements of a Ne_x x Ne_y x Ne_z mesh.
    std::vector<int> EToV_buf(ntile * 8), EToE_buf(ntile * kNfaces), EToF_buf(ntile * kNfaces);
    const HostView<int, 2> EToV(EToV_buf.data(), ntile, 8);
    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                const std::size_t t = i + j * nx + k * nx * ny;
                panelID_table(t) = 0;
                pi_table(t) = static_cast<int>(i);
                pj_table(t) = static_cast<int>(j);
                pk_table(t) = static_cast<int>(k);
                SetHexVertices(EToV, t, i, j, k, nx + 1, ny + 1);
            }
        }
    }
    const HostView<int, 2> EToE(EToE_buf.data(), ntile, kNfaces), EToF(EToF_buf.data(), ntile, kNfaces);
    GenConnectivity(EToE, EToF, EToV);

    for (std::size_t t = 0; t < ntile; ++t) {
        for (std::size_t f = 0; f < kNfaces; ++f) {
            tileID_map(f, t) = EToE(t, f);
            tileFaceID_map(f, t) = EToF(t, f);
            tilePanelID_map(f, t) = panelID_table(static_cast<std::size_t>(EToE(t, f)));
        }
    }

    const int nxy = Ne_x * Ne_y;
    for (std::size_t t = 0; t < ntile; ++t) {
        const int i = pi_table(t), j = pj_table(t), k = pk_table(t);
        if (isPeriodicX) {
            if (i == 0 && tileFaceID_map(3, t) == 3) {
                tileID_map(3, t) = (Ne_x - 1) + j * Ne_x + k * nxy;
                tileFaceID_map(3, t) = 1;
            }
            if (i == Ne_x - 1 && tileFaceID_map(1, t) == 1) {
                tileID_map(1, t) = j * Ne_x + k * nxy;
                tileFaceID_map(1, t) = 3;
            }
        }
        if (isPeriodicY) {
            if (j == 0 && tileFaceID_map(0, t) == 0) {
                tileID_map(0, t) = i + (Ne_y - 1) * Ne_x + k * nxy;
                tileFaceID_map(0, t) = 2;
            }
            if (j == Ne_y - 1 && tileFaceID_map(2, t) == 2) {
                tileID_map(2, t) = i + k * nxy;
                tileFaceID_map(2, t) = 0;
            }
        }
        if (isPeriodicZ) {
            if (k == 0 && tileFaceID_map(4, t) == 4) {
                tileID_map(4, t) = i + j * Ne_x + (Ne_z - 1) * nxy;
                tileFaceID_map(4, t) = 5;
            }
            if (k == Ne_z - 1 && tileFaceID_map(5, t) == 5) {
                tileID_map(5, t) = i + j * Ne_x;
                tileFaceID_map(5, t) = 4;
            }
        }
    }
}

}  // namespace meshutil3d
}  // namespace mesh
}  // namespace FElib
